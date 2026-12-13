// Type declarations of the package entry point. The solver classes of the low-level
// layer are declared loosely: they are the application's own classes.

export type LineType = 'microstrip' | 'diff_microstrip' | 'stripline' | 'diff_stripline' | 'gcpw' | 'diff_gcpw'
    | 'broadside_stripline' | 'coax' | 'rect_waveguide' | 'custom';

/** Line parameters, SI units (m, S/m). Unset keys take the values of LINE_DEFAULTS. */
export interface LineParams {
    type?: LineType;
    /** 'quasistatic' (default) or 'fullwave'. Coax and waveguide are always full-wave. */
    backend?: 'quasistatic' | 'fullwave';
    /** Custom line type: the geometry text and values that replace its parameters. */
    geometry?: string;
    overrides?: Record<string, number>;
    /** Ground plane thickness (35 um). */
    gnd_thickness?: number;
    w?: number; h?: number; t?: number; er?: number; tand?: number; sigma?: number; rq?: number;
    trace_spacing?: number;
    gap?: number; via_gap?: number; gnd_width?: number;
    stripline_top_h?: number; er_top?: number; tand_top?: number;
    use_sm?: boolean; sm_t_sub?: number; sm_t_trace?: number; sm_t_side?: number; sm_er?: number; sm_tand?: number;
    use_top_diel?: boolean; top_diel_h?: number; top_diel_er?: number; top_diel_tand?: number;
    use_gnd_cut?: boolean; gnd_cut_w?: number; gnd_cut_h?: number;
    use_enclosure?: boolean; use_side_gnd?: boolean; use_top_gnd?: boolean; enclosure_width?: number; enclosure_height?: number;
    use_plating?: boolean; plating_sigma?: number; plating_t?: number; plating_rq?: number; plating_rq_iface?: number;
    plating_top?: boolean; plating_sides?: boolean; plating_bottom?: boolean; plating_thick_corners?: boolean;
    bs_w?: number; bs_t?: number; bs_x_offset?: number; bs_sigma?: number;
    bs_h_bottom?: number; bs_er_bottom?: number; bs_tand_bottom?: number;
    bs_h_middle?: number; bs_er_middle?: number; bs_tand_middle?: number;
    bs_h_top?: number; bs_er_top?: number; bs_tand_top?: number;
    coax_d?: number; coax_D?: number; coax_er?: number; coax_tand?: number; coax_sigma?: number;
    coax_plating_inner?: boolean; coax_plating_outer?: boolean;
    wg_a?: number; wg_b?: number; wg_r?: number; wg_er?: number; wg_tand?: number; wg_sigma?: number;
    wg_ridge?: boolean; wg_ridge_top?: boolean; wg_ridge_bottom?: boolean; wg_ridge_w?: number; wg_ridge_gap?: number;
    wg_ridge_r_tip?: number; wg_ridge_r_base?: number;
}

export interface LogEntry { level: 'info' | 'warning'; message: string; warning?: Warning; }

export interface SolverSettings {
    /** Energy error at which adaptive refinement stops (0.01). */
    tolerance?: number;
    /** Most adaptive passes (10). */
    maxIterations?: number;
    /** Mesh budget: grid nodes or triangles (20000). */
    maxNodes?: number;
    /** false skips the error estimate (true). */
    certify?: boolean;
    /** Passes in a row that must meet the tolerance (2). */
    minConvergedPasses?: number;
    /** Djordjevic-Sarkar dielectric dispersion (true). */
    causal?: boolean;
    /** Full-wave impedance definition ('pi'). */
    z0Definition?: 'pi' | 'pv' | 'static';
    /** 'warnings' (default: each distinct warning once on stderr), 'silent', 'all', or a function. */
    log?: 'warnings' | 'silent' | 'all' | ((entry: LogEntry) => void);
    onProgress?: (info: Record<string, unknown> & { stage: 'mesh' | 'sweep' }) => void;
    signal?: AbortSignal;
    /** Passed to the solver as they are, under the solver's own option names. Not validated. */
    advanced?: {
        /** Constructor options of the solver class: nx, ny, symmetry, boundaries, ... */
        solver?: Record<string, unknown>;
        /** Options of solve_adaptive: param_tol, refine_frac, certify_max_nodes, ... */
        adaptive?: Record<string, unknown>;
        /** Options of the full-wave backend: lossMethod, dispTol, mqsMaxTris, ... */
        fullwave?: Record<string, unknown>;
    };
}

export interface Warning { type: string; reason?: string; mode?: string | number; message: string; [key: string]: unknown; }

export declare class Complex {
    constructor(re: number, im?: number);
    re: number; im: number;
    abs(): number; arg(): number;
    add(o: Complex | number): Complex; sub(o: Complex | number): Complex; mul(o: Complex | number): Complex; div(o: Complex | number): Complex;
}

export interface RLGC { R: number; L: number; G: number; C: number; }

export interface ModeResult {
    mode: string;
    Z0: number; Zc: Complex; eps_eff: number;
    RLGC: RLGC;
    /** dB/m */
    alpha_c: number; alpha_d: number; alpha_total: number;
    L_internal?: number; L_external?: number; C0?: number;
    [key: string]: unknown;
}

export interface SolveInfo {
    backend: 'quasistatic' | 'fullwave';
    passes: number | null; maxPasses: number;
    /** The stopping criteria were met, not a limit. */
    converged: boolean;
    stop: 'converged' | 'budget' | 'iterations' | 'user' | 'memory' | null;
    energyError: number | null; paramError: number | null;
    mesh: { nodes: number | null; nx?: number; ny?: number; triangles?: number | null };
    halfDomain: boolean;
    /** Estimated remaining error of the static solution (Z0, eps_eff), not of R, G or L_internal. */
    certificate: { error: number; pass: boolean; tolerance: number; levels?: number; safety?: number } | null;
    meshQuality: Record<string, number> | null;
    seconds: number;
}

export interface Result {
    modes: ModeResult[];
    Z_diff?: number; Z_common?: number;
    RLGC_matrix?: unknown;
    warnings: Warning[];
    info: SolveInfo;
    [key: string]: unknown;
}

export interface SParameters {
    freqs: number[];
    S11?: Complex[]; S21?: Complex[]; S12?: Complex[]; S22?: Complex[];
    /** Pairs: the 4x4 single-ended matrix per frequency and the mixed-mode terms. */
    S?: Complex[][][];
    mixed?: Record<'SDD11' | 'SDD21' | 'SCC11' | 'SCC21' | 'SDC11' | 'SDC21' | 'SCD11' | 'SCD21', Complex[]>;
}

export interface Sweep {
    freqs: number[];
    results: Result[];
    rows: { freq: number; result: Result }[];
    /** Exact solves behind the rows. */
    solves: number;
    info: SolveInfo;
    warnings: Warning[];
    /** One quantity of a mode over frequency: 'Z0', 'RLGC.R', ... */
    column(path: string, mode?: number): number[];
    /** The result at the nearest frequency. */
    at(freq: number): Result;
    sparameters(o: { length: number; zRef?: number }): SParameters;
    /** Touchstone text: .s2p, or .s4p for a pair. */
    touchstone(o: { length: number; zRef?: number }): string;
}

export type SweepOptions = ({ fMin: number; fMax: number; points: number; scale?: 'lin' | 'log' } | { frequencies: number[] }) & {
    dc?: boolean;
    /** Interpolation tolerance (0.005). */
    tolerance?: number;
    /** false solves every point (true). */
    interpolate?: boolean;
};

export interface Geometry { conductors: unknown[]; dielectrics: unknown[]; walls: unknown; boundaries: string[] | null; }
export interface TriMesh { nodes: Float64Array | number[]; tris: Uint32Array | Int32Array | number[]; nTris: number; }

export interface FieldMode {
    name: string;
    /** Full-wave: triangles (6 coordinates each) and |E| at their corners (3 each). */
    E: { tris: Float64Array; mag: Float64Array } | null;
    /** Rectilinear samples: potential and field components as [row][column]. */
    grid: { x: Float64Array; y: Float64Array; V: ArrayLike<number>[]; Ex: ArrayLike<number>[]; Ey: ArrayLike<number>[];
        ExIm?: ArrayLike<number>[] | null; EyIm?: ArrayLike<number>[] | null };
    /** Current density blocks: { x, y, J } grids or { tris, Jv } triangles. */
    J: unknown[];
    /** Surface current density along the conductor faces, as parallel arrays. */
    K: { x0: Float64Array; y0: Float64Array; x1: Float64Array; y1: Float64Array; K: Float64Array } | null;
    currentMesh: TriMesh | null;
}

export interface Fields {
    freq: number;
    kind: 'static' | 'fullwave';
    result: Result;
    info: SolveInfo;
    geometry: Geometry;
    mesh: TriMesh | null;
    modes: FieldMode[];
}

export interface PropagatingMode {
    idx: number;
    status: 'propagating' | 'continuum' | 'spurious';
    eps_eff: number;
    parity?: string;
    alpha_c: number; alpha_d: number; alpha_total: number;
    [key: string]: unknown;
}

export interface Modes {
    freq: number;
    modes: PropagatingMode[];
    nTris: number;
    geometry: Geometry;
    domain: { x_min: number; x_max: number; y_min: number; y_max: number } | null;
    warnings: Warning[];
    /** The field of a mode: |E| at the corners of the mesh triangles. */
    field(idx: number): { mesh: { tris: Float64Array; E: Float64Array } } | null;
    [key: string]: unknown;
}

export interface ModeSweep {
    freqs: number[];
    /** A track is one mode over frequency, null where it does not propagate. */
    tracks: { parity?: string; status: string; eps: (number | null)[]; alpha_c: (number | null)[]; alpha_d: (number | null)[] }[];
    [key: string]: unknown;
}

export interface Termination {
    type: 'r' | 'open' | 'vtt' | 'rc' | 'thev' | 'diff';
    rt?: number; vtt?: number; ct?: number; rup?: number; rdn?: number; vsup?: number; rdiff?: number;
    loc?: 'die' | 'board';
}
export interface PackageModel { form: 'rl' | 'line'; cpin: number; r: number; l?: number; z0?: number; delay?: number; lossC?: number; lossD?: number; }

export interface LinkConfig {
    /** Line length (m). */
    length: number;
    driver?: { type?: 'voltage' | 'current'; rs?: number; rout?: number; vcm?: number };
    termination?: Termination;
    padTx?: number; padRx?: number;
    pkgTx?: PackageModel | null; pkgRx?: PackageModel | null;
    tx?: { ac: boolean; c?: number }; rx?: { ac: boolean; c?: number };
    /** Lowest top frequency of the line model (Hz); the stimulus may need more. */
    fMax?: number;
    /** Interpolation tolerance of the line model (0.005). */
    tolerance?: number;
}

export interface EdgeOptions {
    vLow?: number; vHigh?: number; tr?: number; tf?: number;
    edgeDef?: '10-90' | '20-80'; shape?: string;
    delay?: number; skew?: number; samplesPerEdge?: number; span?: number;
}
export interface Jitter { rj?: number; djdd?: number; pwRj?: number; pwDj?: number; }
export interface PatternOptions extends EdgeOptions {
    bitRate: number;
    pattern?: string; bits?: string; nbits?: number;
    jitter?: Jitter;
    txEq?: { auto: true; reducedSwing?: boolean } | { preset: string } | { preshoot?: number; deemphasis?: number };
    rxEq?: { dfeTaps: number; dfeLimits?: (number | { rel: number })[]; ctle?: Record<string, unknown> };
    statEye?: { ber: number; offsets: number[]; mask?: { eh?: number | null; ew?: number | null } } | null;
}

export interface Metric {
    label: string;
    /** SI number, an array for a metric of several quantities, null when it is only text. */
    value: number | number[] | null;
    unit: string | string[] | null;
    text: string;
    note: string | null;
}

export interface LinkResult {
    kind: string;
    t: Float64Array;
    traces: Record<string, Float64Array>;
    metrics: Metric[];
    /** The metric whose label equals or starts with `label`. */
    metric(label: string): Metric | null;
    warnings?: unknown[];
    statEye?: Record<string, any> | null;
    eyeHist?: Record<string, any> | null;
    [key: string]: unknown;
}

export interface Link {
    length: number;
    readonly channel: { fMax: number; solves: number; warnings: Warning[]; table: unknown } | null;
    pulse(o: EdgeOptions & { width: number }): Promise<LinkResult>;
    step(o: EdgeOptions): Promise<LinkResult>;
    clock(o: EdgeOptions & { freq: number; duty?: number; mode?: 'steady' | 'burst'; cycles?: number; jitter?: Jitter }): Promise<LinkResult>;
    pattern(o: PatternOptions): Promise<LinkResult>;
}

export interface Line {
    warnings: Warning[];
    info: SolveInfo | null;
    params: Record<string, unknown>;
    /** The solver class instance of the last mesh solve. */
    readonly solver: any;
    solve(freq: number): Promise<Result>;
    sweep(o: SweepOptions): Promise<Sweep>;
    fields(freq: number, o?: { currents?: boolean }): Promise<Fields>;
    modes(freq: number, o?: { count?: number; density?: number; shrinkDomain?: boolean; all?: boolean }): Promise<Modes>;
    modeSweep(freqs: number[], o?: { count?: number; density?: number; shrinkDomain?: boolean }): Promise<ModeSweep>;
    geometry(): Geometry;
    link(config: LinkConfig): Link;
}

export declare function createLine(params?: LineParams, settings?: SolverSettings): Line;

export interface SweepRow { value: number; result?: Result; error?: Error; }
export declare function sweepParameter(params: LineParams, key: string, values: number[],
    o: { freq: number; settings?: SolverSettings; certifyAll?: boolean; onPoint?: (row: SweepRow, index: number) => void }): Promise<SweepRow[]>;

export type ParallelResult<T> = { value: T; error?: undefined }
    | { value?: undefined; error: { name?: string; message: string; stack?: string; messages?: string[] } };
export declare function mapParallel<I, T = unknown>(items: I[], module: string | URL,
    o?: { exportName?: string; context?: unknown; jobs?: number; onResult?: (result: ParallelResult<T>, index: number) => void }): Promise<ParallelResult<T>[]>;

export interface LinkPreset {
    name: string;
    differential: boolean;
    /** Spread into line.link(). */
    network: Omit<LinkConfig, 'length'>;
    /** The link method the stimulus options below belong to. */
    stimulus: 'pulse' | 'step' | 'clock' | 'pattern';
    pulse?: any; step?: any; clock?: any; pattern?: any;
}
export declare function linkPreset(name: string): LinkPreset;
export declare const LINK_PRESETS: string[];

export declare class InvalidGeometryError extends Error { messages: string[]; }
export declare const LINE_DEFAULTS: Record<string, unknown>;
export declare const LINE_TYPES: LineType[];
export declare function linspace(a: number, b: number, n: number): number[];
export declare function logspace(a: number, b: number, n: number): number[];

// Low level
export declare class MicrostripSolver { constructor(options: Record<string, unknown>); [key: string]: any; }
export declare class GroundedCPWSolver2D extends MicrostripSolver {}
export declare class BroadsideStriplineSolver { constructor(options: Record<string, unknown>); [key: string]: any; }
export declare class CoaxSolver { constructor(options: Record<string, unknown>); [key: string]: any; }
export declare class RectWaveguideSolver { constructor(options: Record<string, unknown>); [key: string]: any; }
export declare class CustomGeometrySolver { constructor(options: Record<string, unknown>); [key: string]: any; }
export declare class InterpolatingSweep { constructor(solver: any, cached: any, options?: { tolerance?: number }); [key: string]: any; }
export declare function buildSolverFromParams(params: Record<string, unknown>, onError?: ((message: string) => void) | null): any;
export declare function computeSParamsSingleEnded(freq: number, rlgc: RLGC, length: number, zRef?: number): { S11: Complex; S21: Complex; S12: Complex; S22: Complex };
export declare function computeSParamsDiffAuto(freq: number, odd: RLGC, even: RLGC, matrix: unknown, length: number, zRef?: number): Record<string, any>;
export declare function generateS2P(rows: { freq: number; result: any }[], length: number, zRef: number, params?: unknown): string;
export declare function generateS4P(rows: { freq: number; result: any }[], length: number, zRef: number, params?: unknown): string;
export declare function simulateLink(table: unknown, config: Record<string, unknown>, fft: unknown): Record<string, any>;
