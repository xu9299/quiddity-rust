"""Build two shareable STEP files from formulas, without reading any CAD input.

Run with Python and cadquery-ocp-novtk 8.0.1.1.0. Lengths are in millimetres.
The open housing has 253 analytic faces and three cubic B-spline strips.
"""
import argparse
import math
import re
from pathlib import Path

from OCP.BRep import BRep_Builder
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeWire,
)
from OCP.collections import Array1_double, Array1_int, Array2_gp_Pnt
from OCP.Geom import Geom_BSplineSurface
from OCP.gp import gp_Ax2, gp_Ax3, gp_Circ, gp_Cone, gp_Cylinder, gp_Dir, gp_Pnt
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopoDS import TopoDS_Compound, TopoDS_Shell


def cubic_knots(count):
    size = count - 2
    values = Array1_double(1, size)
    mults = Array1_int(1, size)
    for i in range(size):
        values.SetValue(i + 1, i / (size - 1))
        mults.SetValue(i + 1, 4 if i in (0, size - 1) else 1)
    return values, mults


def ribbon(width, shear, rotation=0.0, lift=0.0):
    poles = Array2_gp_Pnt(1, 19, 1, 4)
    for i in range(19):
        t = i / 18
        for j in range(4):
            s = j / 3 - 0.5
            phase = 1.7 * math.pi * (t + shear * s * math.sin(math.pi * t))
            radius = 7.0 + 0.7 * math.sin(2 * math.pi * t) + width * s
            z = 3.0 * t + 0.25 * math.cos(phase) + width * s * 0.10
            point = gp_Pnt(radius * math.cos(phase + rotation),
                           radius * math.sin(phase + rotation), z + lift)
            poles.SetValue(i + 1, j + 1, point)
    uk, um = cubic_knots(19)
    vk, vm = cubic_knots(4)
    surface = Geom_BSplineSurface(poles, uk, vk, um, vm, 3, 3)
    return BRepBuilderAPI_MakeFace(surface, 1e-7).Face()


def grid(origin, u, v, columns, rows):
    for col in range(columns):
        for row in range(rows):
            wire = BRepBuilderAPI_MakePolygon()
            for du, dv in ((0,0), (1,0), (1,1), (0,1)):
                a, b = (col + du) / columns, (row + dv) / rows
                wire.Add(gp_Pnt(*(origin[k] + a*u[k] + b*v[k] for k in range(3))))
            wire.Close()
            yield BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()


def case_panels(x0, x1, y0, y1, z0, z1, top, sides, ends, open_back=False):
    dx, dy, dz = x1-x0, y1-y0, z1-z0
    yield from grid((x0,y0,z1), (dx,0,0), (0,dy,0), *top)
    yield from grid((x0,y1,z0), (dx,0,0), (0,-dy,0), *top)
    yield from grid((x0,y0,z0), (dx,0,0), (0,0,dz), *sides)
    yield from grid((x1,y1,z0), (-dx,0,0), (0,0,dz), *sides)
    yield from grid((x1,y0,z0), (0,dy,0), (0,0,dz), *ends)
    if not open_back:
        yield from grid((x0,y1,z0), (0,-dy,0), (0,0,dz), *ends)


def round_band(origin, direction, x_direction, radius, end_radius, height, sectors, rows):
    axis = gp_Ax3(gp_Pnt(*origin), gp_Dir(*direction), gp_Dir(*x_direction))
    if radius == end_radius:
        surface, length = gp_Cylinder(axis, radius), height
    else:
        angle = math.atan2(end_radius - radius, height)
        surface, length = gp_Cone(axis, angle, radius), height / math.cos(angle)
    for i in range(sectors):
        for j in range(rows):
            yield BRepBuilderAPI_MakeFace(
                surface, math.tau*i/sectors, math.tau*(i+1)/sectors,
                length*j/rows, length*(j+1)/rows,
            ).Face()


def disk(origin, direction, radius):
    circle = gp_Circ(gp_Ax2(gp_Pnt(*origin), gp_Dir(*direction)), radius)
    wire = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(circle).Edge()).Wire()
    return BRepBuilderAPI_MakeFace(wire, True).Face()


def housing(control=False, gap=0.0001):
    # Independent patches model a casing, connector, projecting tip and two contacts.
    faces = list(case_panels(-13,13,-9,9,-8,0,(5,5),(8,3),(6,3)))
    faces.extend(case_panels(13,22,-4,4,-6,-2,(4,3),(4,2),(3,2),open_back=True))
    z, x, y = (0,0,1), (1,0,0), (0,1,0)
    faces.extend(round_band((0,0,0), z, x, 5.6,5.6,6,9,3))
    faces.extend(round_band((0,0,6), z, x, 5.6,4.8,1,1,1))
    faces.extend(round_band((0,0,7), z, x, 4.8,1.8,4,9,2))
    faces.append(disk((0,0,11), z, 1.8))
    for offset in (-2,2):
        faces.extend(round_band((22,offset,-4), x, y, 0.6,0.6,4,12,1))
        faces.append(disk((26,offset,-4), x, 0.6))
    assert len(faces) == 253
    for width, shear, rotation, lift in (
        (0.02,0.09,0,0), (0.16,0.42,0.7,3.5), (0.160004,0.42,0.7,3.5+gap),
    ):
        faces.append(ribbon(width, 0 if control else shear, rotation, lift))
    return faces


def write_step(path, faces):
    builder = BRep_Builder()
    compound = TopoDS_Compound()
    builder.MakeCompound(compound)
    for face in faces:
        shell = TopoDS_Shell()
        builder.MakeShell(shell)
        builder.Add(shell, face)
        builder.Add(compound, shell)
    STEPControl_Writer()
    for key, value in (("write.step.schema","AP242DIS"), ("write.step.unit","MM"),
                       ("write.step.product.name",path.stem)):
        assert Interface_Static.SetCVal_s(key, value)
    assert Interface_Static.SetIVal_s("write.step.assembly", 0)
    writer = STEPControl_Writer()
    assert writer.Transfer(compound, STEPControl_AsIs) == IFSelect_RetDone
    assert writer.Write(str(path)) == IFSelect_RetDone
    header, data = path.read_text("ascii").split("ENDSEC;", 1)
    filename = f"FILE_NAME('{path.name}','2000-01-01T00:00:00',(''),(''),'OCCT','Synthetic CAD fixture','');"
    header, count = re.subn(r"FILE_NAME\(.*?\);", filename, header, count=1, flags=re.S)
    assert count == 1
    with path.open("w", encoding="ascii", newline="\n") as output:
        output.write(header + "ENDSEC;" + data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--variant", choices=("sample","no-shear","separated"), default="sample")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.variant=="separated":
        write_step(args.out/"housing_gap_control_256.step", housing(gap=0.2))
    elif args.variant=="no-shear":
        write_step(args.out/"housing_shear_control_256.step", housing(control=True))
        write_step(args.out/"ribbon_control_1.step", [ribbon(0.02,0.0)])
    else:
        write_step(args.out/"sensor_shells_256.step", housing())
        write_step(args.out/"curved_ribbon_1.step", [ribbon(0.02,0.09)])
