use super::{InteriorVoid, WIDENING_RATIO};
use crate::features::Context;
use crate::features::annular_grooves::{Ring, floor_rings};
use crate::features::face_grooves::{across, other_rim};
use crate::features::regions::length_tolerance;
use crate::kernel::classify::State;
use crate::kernel::geom::{self, Surface, V3};
use std::collections::BTreeSet;

/// A lower bound on the distance to the trimmed face. Using the whole carrier
/// can decline a clear ball, but cannot admit a face through it.
fn carrier_clearance(surface: &Surface, p: V3) -> Option<f64> {
    match surface {
        Surface::Cone {
            frame,
            radius,
            semi_angle,
        } => {
            let [x, y, z] = frame.to_local(p);
            let (s, c) = semi_angle.sin_cos();
            // The two infinite generator lines in the axial section.
            Some(((radius * c + z * s).abs() - x.hypot(y) * c.abs()).abs())
        }
        Surface::Freeform { surface, .. } => {
            let (lo, hi) = surface.control_bounds();
            if !(0..3).all(|i| lo[i].is_finite() && hi[i].is_finite() && lo[i] <= hi[i]) {
                return None;
            }
            Some(geom::dist(
                p,
                std::array::from_fn(|i| p[i].clamp(lo[i], hi[i])),
            ))
        }
        Surface::Torus { major, minor, .. } if major < minor => None,
        _ => Some(geom::dist(p, surface.foot(p)?)),
    }
}

/// Match both circular trims to the actual analytic band, including its axis.
fn carries(surface: &Surface, a: &Ring, b: &Ring, axis: V3, tol: f64) -> bool {
    let (frame, radius, slope) = match surface {
        Surface::Cylinder { frame, radius } => (frame, radius, 0.0),
        Surface::Cone {
            frame,
            radius,
            semi_angle,
        } => (frame, radius, semi_angle.tan()),
        _ => return false,
    };
    geom::dot(frame.z, axis).abs() >= 1.0 - 1e-9
        && [a, b].into_iter().all(|ring| {
            let [x, y, z] = frame.to_local(ring.center);
            x.hypot(y) <= tol && (radius + z * slope - ring.radius).abs() <= tol
        })
}

/// Straight-through air on the axis of a chamber is absent from a bounded-air
/// grid component. Certify an empty ball behind both throats from the full
/// circular bands, keeping the grid's existing 3:2 widening criterion.
pub(super) fn proved(ctx: &Context<'_>, record: &InteriorVoid) -> Option<()> {
    let part = ctx.part;
    let [a, b] = record.openings.as_slice() else {
        return None;
    };
    let ([first], [second]) = (a.as_slice(), b.as_slice()) else {
        return None;
    };
    let skin: BTreeSet<_> = record.void_faces.iter().copied().collect();
    if skin.len() != 3 {
        return None;
    }
    let barrel = *skin
        .iter()
        .find(|&&f| matches!(part.faces[f].surface, Surface::Cylinder { .. }))?;
    let Surface::Cylinder { frame, radius } = part.faces[barrel].surface else {
        return None;
    };
    if part.frame_points_outward(barrel) != Some(false) {
        return None;
    }
    let barrel_face = BTreeSet::from([barrel]);
    let rings = floor_rings(part, &barrel_face, frame.z)?;
    let [left, right] = rings.as_slice() else {
        return None;
    };
    let tol = length_tolerance(&[radius]);
    if !carries(&part.faces[barrel].surface, left, right, frame.z, tol) {
        return None;
    }
    let center = geom::add(
        left.center,
        geom::scale(geom::sub(right.center, left.center), 0.5),
    );
    let mut mouths = BTreeSet::from([*first, *second]);
    let mut tapers = BTreeSet::new();
    let mut throat = 0.0_f64;
    let mut clearance = radius;
    for rim in &rings {
        let taper = across(part, rim, &barrel_face)?;
        if !skin.contains(&taper)
            || !tapers.insert(taper)
            || !matches!(part.faces[taper].surface, Surface::Cone { .. })
        {
            return None;
        }
        let mouth = other_rim(part, taper, rim, frame.z)?;
        let bore = across(part, &mouth, &skin)?;
        if !mouths.remove(&bore)
            || !matches!(part.faces[bore].surface, Surface::Cylinder { .. })
            || part.frame_points_outward(bore) != Some(false)
        {
            return None;
        }
        let exit = other_rim(part, bore, &mouth, frame.z)?;
        if !carries(&part.faces[taper].surface, rim, &mouth, frame.z, tol)
            || !carries(&part.faces[bore].surface, &mouth, &exit, frame.z, tol)
        {
            return None;
        }
        let z = |p| geom::dot(geom::sub(p, center), frame.z);
        let sign = z(rim.center).signum();
        let start = sign * z(rim.center);
        let end = sign * z(mouth.center);
        if start <= tol
            || end <= start + tol
            || rim.radius <= mouth.radius + tol
            || sign * z(exit.center) <= end + tol
        {
            return None;
        }
        // The midpoint-to-generator distance bounds the entire tapered wall.
        // The throat plane closes this end of the ball's available space.
        clearance = clearance
            .min(end)
            .min(carrier_clearance(&part.faces[taper].surface, center)?);
        throat = throat.max(mouth.radius);
    }
    if clearance <= WIDENING_RATIO * throat + tol
        || ctx.solid_classifier(record.body_index).classify(center) != State::Out
    {
        return None;
    }
    // A separate wall or island can enter through a mouth. Exclude it from
    // the whole radius so the ball also connects radially to the sampled skin.
    part.solids[record.body_index]
        .faces
        .iter()
        .all(|face| {
            skin.contains(face)
                || face == first
                || face == second
                || carrier_clearance(&part.faces[*face].surface, center)
                    .is_some_and(|d| d > radius + tol)
        })
        .then_some(())
}
