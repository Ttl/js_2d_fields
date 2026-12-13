// Type declarations of js-2d-fields/render.
import type { Fields, Geometry, LinkResult, Modes, TriMesh } from '../index.js';

export type Window = { x0: number; x1: number; y0: number; y1: number };
export type View = 'signal' | 'all' | Window;
export interface FigureOptions {
    /** Width in px (900). */
    width?: number;
    title?: string;
    theme?: 'light' | 'dark';
    units?: 'um' | 'mm';
    axes?: boolean;
    maxHeight?: number;
    view?: View;
    /** Named axes for a plot that is not a cross-section; scale: data to tick value. */
    xAxis?: { label?: string; scale?: number };
    yAxis?: { label?: string; scale?: number };
    /** Plot height / width, instead of an equal axis scale. */
    aspect?: number;
}
export interface ScaleOptions {
    scale?: 'db' | 'linear';
    /** Top of the scale. Default: the 99.5 % quantile in the view. */
    max?: number;
    /** dB range (40). */
    range?: number;
    min?: number;
    colormap?: 'inferno' | 'viridis' | 'turbo' | 'eye';
}
export type RGBA = [number, number, number] | [number, number, number, number];

export declare class Figure {
    constructor(view: Window, options?: FigureOptions);
    view: Window;
    title: string;
    /** Top of the color scale of the last field drawn. */
    scaleMax?: number;
    image(draw: (raster: any) => void): this;
    polygon(loops: number[][], o?: { fill?: RGBA | null; stroke?: RGBA | null; width?: number }): this;
    line(points: number[], o?: { stroke?: RGBA; width?: number; segments?: boolean; dash?: string }): this;
    text(x: number, y: number, text: string, o?: { fill?: RGBA; anchor?: 'start' | 'middle' | 'end'; size?: number; dx?: number; dy?: number }): this;
    mesh(nodes: ArrayLike<number>, tris?: ArrayLike<number> | null, o?: { stroke?: RGBA; mirror?: boolean }): this;
    svg(o?: { imageScale?: number }): string;
    /** PNG file bytes (Node): the SVG rendered by resvg with the bundled DejaVu Sans. */
    png(o?: { scale?: number }): Uint8Array;
    /** The figure as a Plotly figure, plain JSON. */
    plotly(o?: { imageScale?: number }): { data: any[]; layout: any; config: any };
    /** A standalone page that shows the figure with Plotly. */
    html(o?: { plotlySrc?: string; imageScale?: number }): string;
    /** Writes .svg, .png, .html or .json by the extension (Node). */
    save(file: string, o?: { scale?: number; imageScale?: number; plotlySrc?: string }): string;
}

export declare function plotGeometry(geometry: Geometry, o?: FigureOptions): Figure;
export declare function plotMesh(geometry: Geometry, mesh: TriMesh, o?: FigureOptions): Figure;
export declare function plotField(fields: Fields, o?: FigureOptions & ScaleOptions & { mode?: number; quantity?: 'E' | 'V'; mesh?: boolean; meshColor?: RGBA }): Figure;
export declare function plotCurrent(fields: Fields, o?: FigureOptions & ScaleOptions & { mode?: number; quantity?: 'J' | 'K'; mesh?: boolean; meshColor?: RGBA; lineWidth?: number }): Figure;
export declare function plotMode(modes: Modes, idx: number, o?: FigureOptions & ScaleOptions): Figure;
type EyeOptions = Omit<FigureOptions, 'view' | 'units'> & { decades?: number; colormap?: ScaleOptions['colormap'] };
/** Eye diagram of the simulated bits of a pattern run. */
export declare function plotEye(result: LinkResult, o?: EyeOptions): Figure;
/** Statistical eye of a pattern run (or its statEye object) with BER contours. */
export declare function plotStatEye(result: LinkResult | Record<string, any>, o?: EyeOptions & { contours?: boolean }): Figure;
/** Line pieces [x0, y0, x1, y1, ...] where z[row][column] on the grid x, y crosses level. */
export declare function contourSegments(x: ArrayLike<number>, y: ArrayLike<number>, z: ArrayLike<number | null>[], level: number): number[];
export declare function geometryBounds(geometry: Geometry): Window;
export declare function signalView(geometry: Geometry): Window;
export declare function colorAt(map: string, u: number): [number, number, number];
export declare function encodePng(pixels: Uint8Array, width: number, height: number, channels?: 3 | 4, o?: { stored?: boolean }): Uint8Array;
