// Line quantities from the per-unit-length R, L, G, C that both backends and the
// interpolating sweep report.
import { Complex } from './complex.js';
import { buildPhysicalRLGC } from './sparameters.js';

const C0 = 299792458;

// DC row of the line: the f -> 0 limit of Zc and of the phase eps_eff = (beta/k0)^2
// reported at f > 0, so the DC point joins the sweep.
//
// With a shunt conductance (a conducting dielectric) gamma = sqrt((R+jwL)(G+jwC)) tends to
// sqrt(RG) (1 + jw (L/R + C/G) / 2), so
//   Zc -> sqrt(R/G)
//   (beta/k0)^2 -> (c^2/4) (L/Zc + C Zc)^2
// The last is at least c^2 L C, equal on a distortionless line (R/L = G/C).
// Without G both run off to infinity as f -> 0: Zc is reported infinite and eps_eff takes
// the lossless value c^2 L C, which the phase value approaches while wL >> R.
// Returns { Zc, eps_eff }, Zc in ohm (Infinity without G).
export function dcLineLimit(R, L, G, C) {
    if (G > 0 && R > 0) {
        const Zc = Math.sqrt(R / G);
        const v = 0.5 * C0 * (L / Zc + C * Zc);
        return { Zc, eps_eff: v * v };
    }
    return { Zc: Infinity, eps_eff: C0 * C0 * L * C };
}

// Attenuation in Np/m, { alpha_c, alpha_d }: together the exact Re(gamma). alpha_d is the
// attenuation of the same line with ideal conductors (no R, the external L only), alpha_c
// what the conductors add to it. alpha_d is then independent of the metal and its finish,
// G Z0 / 2 on a low-loss line, and exact on an R-G line (a conducting substrate below its
// relaxation frequency), where G Z0 / 2 would overstate the loss several times. alpha_c
// is not negative: Re(gamma) grows with R and L. At DC the attenuation sqrt(RG) needs
// the conductor resistance and is all alpha_c.
export function lineAttenuation(R, L, G, C, omega, L_ext = L) {
    if (!(omega > 0)) return { alpha_c: G > 0 && R > 0 ? Math.sqrt(R * G) : 0, alpha_d: 0 };
    const Y = new Complex(G, omega * C);
    const alpha = new Complex(R, omega * L).mul(Y).sqrt().re;
    const alphaD = new Complex(0, omega * L_ext).mul(Y).sqrt().re;
    if (!(alpha > 0)) return { alpha_c: 0, alpha_d: 0 };
    const alpha_d = Math.min(Math.max(alphaD, 0), alpha);
    return { alpha_c: alpha - alpha_d, alpha_d };
}

// Impedance definitions of a full-wave mode. A mode they cannot be evaluated for is
// 'static': the vacuum inductance, Z0 falling as 1 / sqrt(eps_eff).
export const Z0_DEFINITIONS = { pi: 'power-current', pv: 'power-voltage', vi: 'voltage-current' };
export const Z0_DEFAULT = 'pi';

// Bring a solve result to the impedance definition `def` ('static' or a key of
// Z0_DEFINITIONS), in place. A full-wave mode carries z0_factors, its impedance in each
// definition over the static one, and z0_definition, the one its values are in. Z and Y
// of the line scale by the factor and its inverse, the propagation constant and the
// attenuation stay. A mode without the factor of `def` goes to 'static', and modes
// without factors (quasi-static solves, asymmetric pairs) are left alone.
// Returns false when a mode with factors lacks the one of `def`.
export function applyZ0Definition(result, def) {
    if (!result || !Array.isArray(result.modes)) return true;
    let ok = true, changed = false;
    for (const m of result.modes) {
        const zf = m.z0_factors, cur = m.z0_definition || 'static';
        if (!zf) continue;
        let to = def;
        if (to !== 'static' && !(zf[to] > 0)) { to = 'static'; ok = false; }
        if (to === cur) continue;
        const k = (to === 'static' ? 1 : zf[to]) / (cur === 'static' ? 1 : zf[cur]);
        m.Z0 *= k; m.C /= k; m.L_internal *= k; m.L_external *= k;
        const q = m.RLGC;
        q.R *= k; q.L *= k; q.G /= k; q.C /= k;
        if (m.Zc) m.Zc = new Complex(m.Zc.re * k, m.Zc.im * k);
        m.z0_definition = to;
        changed = true;
    }
    const odd = result.modes.find(m => m.mode === 'odd'), even = result.modes.find(m => m.mode === 'even');
    if (changed && odd && even) {
        result.Z_diff = 2 * odd.Z0;
        result.Z_common = even.Z0 / 2;
        if (result.RLGC_matrix) result.RLGC_matrix = buildPhysicalRLGC(odd.RLGC, even.RLGC, result.physMatrix || null);
    }
    return ok;
}
