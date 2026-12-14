//! Levenberg–Marquardt inversion of the two-layer model.
//!
//! Fits 6 parameters (melanin, blood volume, SO₂, bilirubin, scattering,
//! near/far epidermal path ratio) to 12 log-reflectances (6 LEDs × 2
//! distances) plus three weak priors that only stop poorly determined
//! parameters from wandering. Fixed-size arrays only: no heap, runs on the MCU.
//!
//! Algorithm C (diffusion model): forward-difference Jacobian, three LM runs
//! from light / medium / dark melanin starts, stop when the cost gain is
//! below 1e-7 relative. Algorithm D (MC lookup table): analytic Jacobian from
//! the table's interpolation weights ([`crate::lut::Lut::ln_r_grad`]), one LM
//! run from the start with the lowest initial cost, and an extra stop once
//! every parameter step is below `STEP_TOL`. D's solver changes were measured
//! on 1000 noisy fits (`examples/fit_bench.rs`; numbers in docs/verification.md).

use crate::hw::{N_CH, N_DET, N_LED, RHO_MM};
use crate::m;
use crate::lut::Lut;
use crate::optics::{model_reflectance_band, model_reflectance_band_lut, reference_reflectance, Band, ModelParams, T_EPI_ASSUMED_MM};

/// Forward model the fit inverts.
#[derive(Clone, Copy, Debug)]
pub enum Model<'a> {
    /// Algorithm C: two-layer diffusion model, 6 parameters incl. the near/far path ratio.
    Diffusion,
    /// Algorithm D: Monte Carlo lookup table. The 6th parameter is the
    /// epidermal thickness instead of the path ratio (oblique epidermal paths
    /// are already in the MC photons; how they depend on thickness is in the table).
    Lut(&'a Lut<'a>),
}

/// Algorithm D's 6th parameter is ln(t_epi / T_EPI_D_CENTRE).
pub const T_EPI_D_CENTRE: f32 = 0.07;
/// Its "prior" (σ = 100 in ln t) is effectively none; the table's 0.04–0.10 mm
/// range bounds the parameter. The data constrain thickness only weakly: on
/// noiseless round trips (tests/mc_lut.rs) a prior of σ = 0.3 or even σ = 1
/// outweighed them, pinned the fit at 0.070 mm and left up to 2.5 µmol/L of
/// bilirubin error; without it the error was ≤ 1.4 µmol/L.
const PRIOR_LN_TEPI_SIGMA: f32 = 100.0;

pub const NP: usize = 6;
const N_PRIOR: usize = 3;
pub const NR: usize = N_CH + N_PRIOR;

const PRIOR_LN_FBLOOD: f32 = -3.912; // ln(0.02)
const PRIOR_LOGIT_SO2: f32 = 1.386; // logit(0.8)
const PRIOR_SIGMA: f32 = 10.0;
/// Path-ratio prior: centred on 1 (no difference, ln = 0), deliberately NOT on
/// the range the emulator draws from.
const PRIOR_LN_PATH_SIGMA: f32 = 0.5;

const MAX_ITERS: u32 = 60;
/// Algorithm D's step-size convergence test (largest change of any fit parameter).
const STEP_TOL: f32 = 1e-4;

/// Bilirubin is fitted in units of 50 µmol/L to keep the parameters similarly scaled.
const BILI_SCALE: f32 = 50.0;

#[derive(Clone, Copy, Debug)]
pub struct FitResult {
    pub params: ModelParams,
    /// Root-mean-square log-reflectance residual over the measured channels.
    pub rms: f32,
    pub iters: u32,
    /// Model evaluations (residual vectors) over all starts, Jacobians excluded.
    pub evals: u32,
    pub ok: bool,
}

fn clamp(v: f32, lo: f32, hi: f32) -> f32 {
    if v < lo {
        lo
    } else if v > hi {
        hi
    } else {
        v
    }
}

fn sigmoid(x: f32) -> f32 {
    1.0 / (1.0 + m::exp(-x))
}

fn clamp_x(model: Model, x: &mut [f32; NP]) {
    x[0] = clamp(x[0], -11.5, -2.3); // m_mel 1e-5 .. 0.1 mm
    x[1] = clamp(x[1], -6.9, -1.6); // f_blood 0.001 .. 0.2
    x[2] = clamp(x[2], -4.0, 4.0); // SO2 0.018 .. 0.982
    x[3] = clamp(x[3], -1.0, 20.0); // bilirubin -50 .. 1000 µM (negative allowed: no bias at 0)
    x[4] = clamp(x[4], -0.7, 2.7); // a_scat 0.5 .. 15 mm^-1
    x[5] = match model {
        Model::Diffusion => clamp(x[5], -0.4, 0.9), // near/far path ratio 0.67 .. 2.5
        // epidermal thickness within the table: t.start .. t.start + (n-1)·step
        Model::Lut(l) => clamp(x[5], m::ln(l.t.start / T_EPI_D_CENTRE), m::ln(l.t.node(l.t.n - 1) / T_EPI_D_CENTRE)),
    };
}

pub fn x_to_params(model: Model, x: &[f32; NP]) -> ModelParams {
    let (near_path, t_epi_mm) = match model {
        Model::Diffusion => (m::exp(x[5]), T_EPI_ASSUMED_MM),
        Model::Lut(_) => (1.0, T_EPI_D_CENTRE * m::exp(x[5])),
    };
    ModelParams {
        m_mel_mm: m::exp(x[0]),
        f_blood: m::exp(x[1]),
        s_o2: sigmoid(x[2]),
        c_bili_um: x[3] * BILI_SCALE,
        a_scat: m::exp(x[4]),
        near_path,
        t_epi_mm,
    }
}

pub fn residuals(model: Model, x: &[f32; NP], bands: &[Band; N_LED], ln_meas: &[f32; N_CH], valid: &[bool; N_CH], r: &mut [f32; NR]) {
    let p = x_to_params(model, x);
    for led in 0..N_LED {
        let k0 = led * N_DET;
        let lut_r = match model {
            Model::Lut(lut) if (0..N_DET).any(|d| valid[k0 + d]) => model_reflectance_band_lut(&p, &bands[led], lut),
            _ => [0.0; N_DET],
        };
        for det in 0..N_DET {
            let k = k0 + det;
            r[k] = if valid[k] {
                let model = match model {
                    Model::Diffusion => model_reflectance_band(&p, &bands[led], RHO_MM[det], if det == 0 { p.near_path } else { 1.0 }),
                    Model::Lut(_) => lut_r[det],
                };
                ln_meas[k] - m::ln(if model > 1e-30 { model } else { 1e-30 })
            } else {
                0.0
            };
        }
    }
    r[N_CH] = (x[1] - PRIOR_LN_FBLOOD) / PRIOR_SIGMA;
    r[N_CH + 1] = (x[2] - PRIOR_LOGIT_SO2) / PRIOR_SIGMA;
    r[N_CH + 2] = x[5] / match model {
        Model::Diffusion => PRIOR_LN_PATH_SIGMA,
        Model::Lut(_) => PRIOR_LN_TEPI_SIGMA,
    };
}

/// Analytic Jacobian of the residuals for algorithm D (∂r/∂x, r = ln R_meas − ln R_model).
///
/// Per quadrature line the table gives ln R and its derivatives with respect
/// to its inputs (t_epi, ln μs′, epidermal OD, dermal and fat μa); the chain
/// rule through the chromophore mixing and the parameterisation of `x` gives
/// the 6 columns. Replaces 6 extra model evaluations per LM iteration.
fn jacobian_lut(lut: &Lut, x: &[f32; NP], bands: &[Band; N_LED], valid: &[bool; N_CH], jac: &mut [[f32; NP]; NR]) {
    let p = x_to_params(Model::Lut(lut), x);
    let ln_a = m::ln(p.a_scat);
    let ds_o2 = p.s_o2 * (1.0 - p.s_o2); // d sO2 / d logit
    let tiny = 1e-6;
    for led in 0..N_LED {
        let k0 = led * N_DET;
        if !(0..N_DET).any(|d| valid[k0 + d]) {
            continue;
        }
        let mut r = [0.0f32; N_DET];
        let mut dr = [[0.0f32; NP]; N_DET];
        for l in &bands[led].lines[..bands[led].n] {
            let od_epi = p.m_mel_mm * l.mel + p.t_epi_mm * l.base;
            let blood = p.s_o2 * l.hbo2 + (1.0 - p.s_o2) * l.hb;
            let bili = l.bili * p.c_bili_um;
            let mua_d = p.f_blood * blood + (1.0 - p.f_blood) * l.base + bili;
            let mua_f = crate::lut::FAT_MUA_MM + crate::lut::FAT_BLOOD * blood + bili;
            let pg = lut.point_grad(p.t_epi_mm, ln_a + l.ln_scat, od_epi, mua_d, mua_f);
            let od_c = if od_epi > 0.0 { od_epi } else { 0.0 } + lut.e_off;
            let d_blood = ds_o2 * (l.hbo2 - l.hb);
            for det in 0..N_DET {
                let g = lut.ln_r_grad(det, &pg);
                let d_od = g[3] / od_c;
                let d_mua_d = g[4] / if mua_d > tiny { mua_d } else { tiny };
                let d_mua_f = g[5] / if mua_f > tiny { mua_f } else { tiny };
                let dl = [
                    d_od * p.m_mel_mm * l.mel,
                    d_mua_d * p.f_blood * (blood - l.base),
                    (d_mua_d * p.f_blood + d_mua_f * crate::lut::FAT_BLOOD) * d_blood,
                    (d_mua_d + d_mua_f) * l.bili * BILI_SCALE,
                    g[2],
                    (g[1] + d_od * l.base) * p.t_epi_mm,
                ];
                let e = l.w * m::exp(g[0]);
                r[det] += e;
                for j in 0..NP {
                    dr[det][j] += e * dl[j];
                }
            }
        }
        for det in 0..N_DET {
            let k = k0 + det;
            for j in 0..NP {
                jac[k][j] = if valid[k] && r[det] > 1e-30 { -dr[det][j] / r[det] } else { 0.0 };
            }
        }
    }
    jac[N_CH][1] = 1.0 / PRIOR_SIGMA;
    jac[N_CH + 1][2] = 1.0 / PRIOR_SIGMA;
    jac[N_CH + 2][5] = 1.0 / PRIOR_LN_TEPI_SIGMA;
}

/// Jacobian of the residuals: analytic for D, forward differences for C.
pub fn jacobian(model: Model, x: &[f32; NP], bands: &[Band; N_LED], ln_meas: &[f32; N_CH], valid: &[bool; N_CH], r: &[f32; NR]) -> [[f32; NP]; NR] {
    let mut jac = [[0.0f32; NP]; NR];
    match model {
        Model::Lut(lut) => jacobian_lut(lut, x, bands, valid, &mut jac),
        Model::Diffusion => jacobian_fd(model, x, bands, ln_meas, valid, r, &mut jac),
    }
    jac
}

/// Forward-difference Jacobian (algorithm C; also the reference for D's analytic one in tests).
pub fn jacobian_fd(model: Model, x: &[f32; NP], bands: &[Band; N_LED], ln_meas: &[f32; N_CH], valid: &[bool; N_CH], r: &[f32; NR], jac: &mut [[f32; NP]; NR]) {
    for j in 0..NP {
        let h = 2e-3;
        let mut xh = *x;
        xh[j] += h;
        let mut rh = [0.0f32; NR];
        residuals(model, &xh, bands, ln_meas, valid, &mut rh);
        for i in 0..NR {
            jac[i][j] = (rh[i] - r[i]) / h;
        }
    }
}

fn cost(r: &[f32; NR]) -> f32 {
    r.iter().map(|v| v * v).sum()
}

/// Solve the NP×NP system `a · x = b` by Gaussian elimination with partial pivoting.
fn solve(mut a: [[f32; NP]; NP], mut b: [f32; NP]) -> Option<[f32; NP]> {
    for col in 0..NP {
        let mut piv = col;
        for row in col + 1..NP {
            if a[row][col].abs() > a[piv][col].abs() {
                piv = row;
            }
        }
        if a[piv][col].abs() < 1e-20 {
            return None;
        }
        a.swap(col, piv);
        b.swap(col, piv);
        for row in col + 1..NP {
            let f = a[row][col] / a[col][col];
            for c in col..NP {
                a[row][c] -= f * a[col][c];
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = [0.0f32; NP];
    for row in (0..NP).rev() {
        let mut s = b[row];
        for c in row + 1..NP {
            s -= a[row][c] * x[c];
        }
        x[row] = s / a[row][row];
    }
    Some(x)
}

fn lm(model: Model, x0: [f32; NP], bands: &[Band; N_LED], ln_meas: &[f32; N_CH], valid: &[bool; N_CH]) -> ([f32; NP], f32, u32, u32) {
    let mut x = x0;
    clamp_x(model, &mut x);
    let mut r = [0.0f32; NR];
    residuals(model, &x, bands, ln_meas, valid, &mut r);
    let mut evals = 1;
    let mut c = cost(&r);
    let mut lambda = 1e-2f32;
    let mut iters = 0;

    while iters < MAX_ITERS {
        iters += 1;
        let jac = jacobian(model, &x, bands, ln_meas, valid, &r);
        let mut jtj = [[0.0f32; NP]; NP];
        let mut jtr = [0.0f32; NP];
        for i in 0..NR {
            for a in 0..NP {
                jtr[a] += jac[i][a] * r[i];
                for b in 0..NP {
                    jtj[a][b] += jac[i][a] * jac[i][b];
                }
            }
        }

        let mut improved = false;
        while lambda < 1e7 {
            let mut a = jtj;
            for d in 0..NP {
                let diag = if jtj[d][d] > 1e-9 { jtj[d][d] } else { 1e-9 };
                a[d][d] += lambda * diag;
            }
            let neg: [f32; NP] = core::array::from_fn(|k| -jtr[k]);
            let Some(step) = solve(a, neg) else {
                lambda *= 4.0;
                continue;
            };
            let mut xn = x;
            for k in 0..NP {
                xn[k] += step[k];
            }
            clamp_x(model, &mut xn);
            let mut rn = [0.0f32; NR];
            residuals(model, &xn, bands, ln_meas, valid, &mut rn);
            evals += 1;
            let cn = cost(&rn);
            if cn < c {
                let gain = c - cn;
                // D: also stop once the accepted step is negligible (fit units; 1e-4 in
                // the bilirubin parameter is 0.005 µmol/L). C keeps its original rule.
                let tiny_step = matches!(model, Model::Lut(_)) && (0..NP).all(|k| (xn[k] - x[k]).abs() < STEP_TOL);
                x = xn;
                r = rn;
                c = cn;
                lambda = if lambda / 3.0 > 1e-7 { lambda / 3.0 } else { 1e-7 };
                improved = true;
                if gain < 1e-7 * (c + 1e-12) || tiny_step {
                    return (x, c, iters, evals);
                }
                break;
            }
            lambda *= 4.0;
        }
        if !improved {
            break;
        }
    }
    (x, c, iters, evals)
}

/// Algorithm C: fit the diffusion model to calibrated reflectances
/// `r_meas[led * N_DET + det]` (mm⁻²). Non-positive entries are treated as missing channels.
pub fn fit_spectrum(r_meas: &[f32; N_CH]) -> FitResult {
    fit_spectrum_with(Model::Diffusion, r_meas)
}

/// Algorithm D: fit the Monte Carlo lookup-table model. `r_meas` is the same
/// calibrated reflectance the firmware computes for C, i.e. referenced to the
/// diffusion model of the white cap; it is re-referenced here to the cap's MC
/// reflectance stored in the table (the cap's optical properties are ASSUMED known).
pub fn fit_spectrum_lut(r_meas: &[f32; N_CH], lut: &Lut) -> FitResult {
    let r: [f32; N_CH] = core::array::from_fn(|k| {
        let det = k % N_DET;
        r_meas[k] * (lut.reference[det] / reference_reflectance(RHO_MM[det]))
    });
    fit_spectrum_with(Model::Lut(lut), &r)
}

pub fn fit_spectrum_with(model: Model, r_meas: &[f32; N_CH]) -> FitResult {
    let mut ln_meas = [0.0f32; N_CH];
    let mut valid = [false; N_CH];
    let mut n_valid = 0;
    let bands = Band::all();
    for k in 0..N_CH {
        if r_meas[k] > 0.0 {
            ln_meas[k] = m::ln(r_meas[k]);
            valid[k] = true;
            n_valid += 1;
        }
    }

    // Multi-start over melanin (light / medium / dark) to avoid local minima.
    const STARTS_LN_MEL: [f32; 3] = [-7.4, -5.5, -4.2]; // m ≈ 0.0006, 0.004, 0.015 mm
    let mut best: Option<([f32; NP], f32, u32)> = None;
    let mut total_iters = 0;
    let mut total_evals = 0;
    // D: one LM run, from the start with the lowest initial cost (3 model
    // evaluations instead of 3 full fits). On 1000 noisy fits to the
    // independent MC library (examples/fit_bench) this cut iterations from 33.8
    // to 9.0 per fit; bilirubin RMS error 2.198 vs 2.205 µmol/L, 62 fits
    // ending > 0.5 µmol/L apart (other local minimum), no change in bias
    // beyond 0.12 µmol/L in any melanin band. C keeps all three runs.
    let mut starts: &[f32] = &STARTS_LN_MEL;
    let mut pick = [0.0f32; 1];
    if let Model::Lut(_) = model {
        let mut bc = f32::INFINITY;
        for &lm0 in STARTS_LN_MEL.iter() {
            let mut x0 = [lm0, PRIOR_LN_FBLOOD, PRIOR_LOGIT_SO2, 0.4, 1.1, 0.0];
            clamp_x(model, &mut x0);
            let mut r0 = [0.0f32; NR];
            residuals(model, &x0, &bands, &ln_meas, &valid, &mut r0);
            total_evals += 1;
            let c0 = cost(&r0);
            if c0 < bc {
                bc = c0;
                pick[0] = lm0;
            }
        }
        starts = &pick;
    }
    for &lm0 in starts.iter() {
        let x0 = [lm0, PRIOR_LN_FBLOOD, PRIOR_LOGIT_SO2, 0.4, 1.1, 0.0];
        let (x, c, it, ev) = lm(model, x0, &bands, &ln_meas, &valid);
        total_iters += it;
        total_evals += ev;
        if best.map_or(true, |b| c < b.1) {
            best = Some((x, c, it));
        }
    }
    let (x, _, _) = best.unwrap();

    // RMS over measured channels only (exclude priors).
    let mut r = [0.0f32; NR];
    residuals(model, &x, &bands, &ln_meas, &valid, &mut r);
    let mut ss = 0.0;
    for k in 0..N_CH {
        ss += r[k] * r[k];
    }
    let rms = if n_valid > 0 { m::sqrt(ss / n_valid as f32) } else { f32::NAN };
    FitResult {
        params: x_to_params(model, &x),
        rms,
        iters: total_iters,
        evals: total_evals,
        ok: n_valid >= NP + 2 && rms.is_finite() && rms < 0.2,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synth(p: &ModelParams) -> [f32; N_CH] {
        let bands = Band::all();
        core::array::from_fn(|k| {
            let det = k % N_DET;
            model_reflectance_band(p, &bands[k / N_DET], RHO_MM[det], if det == 0 { p.near_path } else { 1.0 })
        })
    }

    fn check(truth: ModelParams, tol_um: f32) {
        let fit = fit_spectrum(&synth(&truth));
        assert!(fit.ok, "fit failed for {truth:?}: {fit:?}");
        let err = fit.params.c_bili_um - truth.c_bili_um;
        assert!(err.abs() < tol_um, "truth {truth:?}\n  got {:?} (err {err})", fit.params);
    }

    /// Solver check: noiseless data from the fit's own model, nuisance
    /// parameters at the prior means. Proves the solver, NOT the physics.
    #[test]
    fn solver_recovers_bilirubin_across_melanin() {
        for &m_mel in &[0.0008f32, 0.004, 0.010, 0.020] {
            for &c in &[0.0f32, 20.0, 40.0] {
                check(ModelParams { m_mel_mm: m_mel, f_blood: 0.02, s_o2: 0.8, c_bili_um: c, a_scat: 3.5, near_path: 1.0, t_epi_mm: T_EPI_ASSUMED_MM }, 0.5);
            }
        }
    }

    /// Identifiability: with blood/SO2 away from the priors, bilirubin trades
    /// off against melanin, blood and the path ratio, so the weak priors bias
    /// it slightly even on noiseless data. Worst case measured with the OMLC
    /// spectra: 3.02 µmol/L (≈ 1.5 mg/dL serum at k = 0.12); it was 2.78 with
    /// the earlier approximate tables. The bound (3.5 µmol/L) guards against regressions.
    #[test]
    fn prior_induced_bias_is_bounded() {
        let mut worst = 0.0f32;
        for &m_mel in &[0.0008f32, 0.004, 0.010, 0.020] {
            for &(fb, so2) in &[(0.01f32, 0.6f32), (0.025, 0.7), (0.04, 0.95)] {
                let truth = ModelParams { m_mel_mm: m_mel, f_blood: fb, s_o2: so2, c_bili_um: 20.0, a_scat: 3.5, near_path: 1.0, t_epi_mm: T_EPI_ASSUMED_MM };
                let fit = fit_spectrum(&synth(&truth));
                assert!(fit.ok);
                worst = worst.max((fit.params.c_bili_um - 20.0).abs());
            }
        }
        std::println!("worst prior-induced bilirubin error: {worst:.2} umol/L");
        assert!(worst < 3.5, "worst = {worst}");
    }
}
