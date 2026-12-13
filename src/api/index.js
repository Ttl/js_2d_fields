// Entry point of the package: lines, sweeps, fields, modes and time-domain links for
// scripts, and the solver classes underneath.
export { createLine, sweepParameter, linspace, logspace } from './line.js';
export { linkPreset, LINK_PRESETS } from './link.js';
export { mapParallel } from './parallel.js';
export { InvalidGeometryError } from './errors.js';
export { LINE_DEFAULTS, LINE_TYPES } from './defaults.js';

// Low level: the solver classes and the functions around them. Less stable than the
// calls above.
export { MicrostripSolver } from '../microstrip.js';
export { GroundedCPWSolver2D } from '../gcpw.js';
export { BroadsideStriplineSolver } from '../broadside_stripline.js';
export { CoaxSolver } from '../coax.js';
export { RectWaveguideSolver } from '../rect_waveguide.js';
export { CustomGeometrySolver } from '../custom_geometry.js';
export { buildSolverFromParams } from '../solver_factory.js';
export { InterpolatingSweep } from '../interpolating_sweep.js';
export { computeSParamsSingleEnded, computeSParamsDiffAuto } from '../sparameters.js';
export { generateS2P, generateS4P } from '../snp_export.js';
export { simulateLink } from '../eye/transient.js';
export { Complex } from '../complex.js';
