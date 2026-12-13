# 2D Transmission Line Field Solver

![Header](https://github.com/Ttl/js_2d_fields/blob/master/docs/header.png?raw=true)

A browser-based quasi-static and full-wave 2D field solver for transmission line analysis. Computes characteristic impedance, effective permittivity, RLGC parameters, losses, and S-parameters.

Try it online: https://hforsten.com/field_solver.html

## Features

- Any single-ended or differential line can be simulated using custom geometry functionality. Some predefined line builders are included for fast configuration of typical lines such as microstrip, GCPW, and stripline.
- Calculates characteristic impedance (Quasi-static Z0, Zpi, Zpv, and Zvi are supported) and line losses. The current density inside the conductors is solved for accurate conductor loss for cases where skin depth is not small compared to the conductor thickness.
- Modes supported by the transmission line can be solved vs frequency. Transmission line parameter calculation is currently limited to quasi-TEM mode or the lowest mode for non-quasi-TEM media such as rectangular waveguide.
- Full RLGC Extraction and S-parameter export for s2p and s4p, including asymmetric lines.
- Time Domain: step, pulse, clock and bit-pattern responses with eye diagrams. Voltage- and current-mode (LVDS) drivers, AC coupling, chip pad model, receiver terminations, TX FIR (PCIe presets), CTLE and DFE. Presets for LVDS, PCIe Gen1-5, LVPECL and LVCMOS.
- Adaptive Meshing: Automatic mesh refinement for accurate field solutions. Certification estimates the accuracy of the solution.

## Quick Start

1. Build (or obtain) the WASM solver binaries (see below). They are not checked into git.
2. Serve the project: `npm run serve` (or `node serve.mjs [port] [dir]`) in the project root, then open http://localhost:8000/src/field_solver.html.

### Use from scripts

The solver is also a Node library (Node 18 or later, WASM solvers prebuilt in
the package):

```bash
npm install js-2d-fields
```

See [docs/package.md](https://github.com/Ttl/js_2d_fields/blob/master/docs/package.md) and
the scripts in [examples/](https://github.com/Ttl/js_2d_fields/tree/master/examples).

```js
import { createLine } from 'js-2d-fields';
const r = await createLine({ type: 'microstrip', w: 0.35e-3, h: 0.21e-3, t: 35e-6, er: 4.4 }).solve(1e9);
console.log(r.modes[0].Z0);
```

### Validity

- Dispersion and higher-order modes are support with full-wave solver. The results should be valid from DC to THz frequencies. Low-frequency ground plane current spreading, conductor loss when the skin depth is large, dispersion at THz frequencies are all modeled.
- Results have been checked against EM solver and actual measurement data with different geometries and transmission line types, showing close agreement with small error in typical use cases (`tests` folder). Comparison against analytical equations is used when possible (rectangular waveguide, coaxial line, parallel plate). Quasi-static and full-wave solvers are two independent implementation with different mesh and fuzzing with random geometries was used to verify that they agree at low frequencies where quasi-static approximation holds.

## Common Tasks

### Run Tests

Tests are organized into tiers and run through `tests/run.mjs`:

```bash
npm run test:fast   # ~1 min, run before every commit
npm run test:slow   # full solver validation, ~5 min
npm test            # fast + slow
npm run test:e2e    # browser tests (see below)
npm run test:fuzz   # QS-vs-fullwave fuzzer (~10 min, deterministic seed)
```

Fast tier: Tests small parts of the solver.
Slow tier: Test against reference structures.
Browser (e2e) tier, needs `playwright-core` (`npm install`).

### Build WASM Solvers

The solver numerics run as WebAssembly (WASM) modules built with Emscripten. All
of them live in `src/wasm_solver/`:

| Output                   | Source             | Used by                  |
| ------------------------ | ------------------ | ------------------------ |
| `solver.{js,wasm}`       | `solver.cpp`       | quasi-static FDM backend |
| `eigen_solver.{js,wasm}` | `eigen_solver.cpp` | full-wave backend        |
| `gmsh.{js,wasm}`         | `gmsh/` submodule  | full-wave mesh generation |
| `fft.{js,wasm}`          | `fft.cpp`          | Eye tab (time domain)    |

#### Prerequisites

**Emscripten Compiler (emcc)**

Install the Emscripten SDK:

```bash
# Clone the emsdk repository
git clone https://github.com/emscripten-core/emsdk.git
cd emsdk

# Install and activate the latest SDK
./emsdk install latest
./emsdk activate latest

# Add to PATH (add this to your .bashrc or .zshrc for permanent use)
source ./emsdk_env.sh
```

Verify installation:
```bash
emcc --version
```

**Submodules (Eigen, Spectra, gmsh)**

Third-party sources are git submodules under `src/wasm_solver/`. Initialize them:

```bash
git submodule update --init --recursive
```

#### Build Steps

```bash
cd src/wasm_solver
make all          # builds solver.{js,wasm}, eigen_solver.{js,wasm} and fft.{js,wasm}
```

Building gmsh is heavier: it additionally needs OpenCASCADE cross-compiled to
WASM. See `src/wasm_solver/README.md` for the OCCT prerequisite, then:

```bash
OCCT_WASM=/path/to/occt-wasm-install make gmsh   # builds gmsh.{js,wasm}
```
