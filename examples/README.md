# Examples

Scripts written against the planned npm package interface (`docs/npm_package_plan.md`).

| Script | Shows |
|---|---|
| `01_predefined_classes.mjs` | The solver classes used directly: microstrip, differential GCPW, coax |
| `02_custom_geometry.mjs` | Geometry text, parameter overrides, quasi-static search and full-wave check |
| `03_sparameters.mjs` | Frequency sweeps, S-parameters, Touchstone files |
| `04_field_animation.mjs` | Frames of the electric field and the current density over frequency |
| `05_modes.mjs` | Propagating modes, mode fields, dispersion, waveguide cutoffs |
| `06_time_domain_pulse.mjs` | A pulse into matched and open ends |
| `07_time_domain_clock.mjs` | Steady-state and burst clocks on a differential pair |
| `08_pcie_stat_eye.mjs` | PCIe 32 GT/s link: equalization, statistical eye, BER bathtubs, mask |
| `09_plots.mjs` | Cross-section, mesh, field and current density plots as SVG, PNG and interactive Plotly HTML |
| `10_solver_settings.mjs` | Solver settings, the solve report (passes, mesh size, estimated error), warnings and errors, a parameter sweep and an optimization loop |

Run one from the repository, or from a project that has the package installed:

    node examples/03_sparameters.mjs

This needs Node 18 or later and, in the repository, the WASM binaries in
`src/wasm_solver/`. Output goes
to `examples/out/`. Geometry and field plots come from the render module
(`src/render.js`); `lib/png.mjs` holds the simple heat map and CSV writers the other
scripts use.
