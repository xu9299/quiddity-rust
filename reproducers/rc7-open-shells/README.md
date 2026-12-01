# RC7 open-shell meshing and face correspondence

I generated both AP242 files from formulas in millimetres. `sensor_shells_256.step` has 256 separate one-face open shells, including three B-spline surfaces. `curved_ribbon_1.step` contains just the narrowest of those surfaces.

For each tag (`v0.6.0` and `v0.7.0-rc.7`), copy `mesh_timing.rs` to `crates/haecceity/examples/`. From the repository root run `cargo run --release --locked -p haecceity --example mesh_timing -- <path-to-step>`. The example reads the STEP once and times two mesh calls at 0.04612169043943646 mm and 0.3 rad.

In the RC7 Python package, `quiddity.correspond(path, path)` on the 256-face sample reports 254 carried faces, two ambiguous faces and zero new faces. With Python and `cadquery-ocp-novtk==8.0.1.1.0`, run `python make_fixture.py out --variant separated` for the 0.2 mm separation control, or use `--variant no-shear` for the meshing control.
