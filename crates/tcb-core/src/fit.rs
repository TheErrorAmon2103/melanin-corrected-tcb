//! Levenberg–Marquardt inversion of the two-layer model.
//!
//! Fits 6 parameters (melanin, blood volume, SO₂, bilirubin, scattering,
//! near/far epidermal path ratio) to 12 log-reflectances (6 LEDs × 2
//! distances) plus three weak priors that only stop poorly determined
//! parameters from wandering. Fixed-size arrays only: no heap, runs on the MCU.

use crate::hw::{N_CH, N_DET, N_LED, RHO_MM};
use crate::m;
use crate::optics::{model_reflectance_band, Band, ModelParams};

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

/// Bilirubin is fitted in units of 50 µmol/L to keep the parameters similarly scaled.
const BILI_SCALE: f32 = 50.0;

#[derive(Clone, Copy, Debug)]
pub struct FitResult {
    pub params: ModelParams,
    /// Root-mean-square log-reflectance residual over the measured channels.
    pub rms: f32,
    pub iters: u32,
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

fn clamp_x(x: &mut [f32; NP]) {
    x[0] = clamp(x[0], -11.5, -2.3); // m_mel 1e-5 .. 0.1 mm
    x[1] = clamp(x[1], -6.9, -1.6); // f_blood 0.001 .. 0.2
    x[2] = clamp(x[2], -4.0, 4.0); // SO2 0.018 .. 0.982
    x[3] = clamp(x[3], -1.0, 20.0); // bilirubin -50 .. 1000 µM (negative allowed: no bias at 0)
    x[4] = clamp(x[4], -0.7, 2.7); // a_scat 0.5 .. 15 mm^-1
    x[5] = clamp(x[5], -0.4, 0.9); // near/far path ratio 0.67 .. 2.5
}

pub fn x_to_params(x: &[f32; NP]) -> ModelParams {
    ModelParams {
        m_mel_mm: m::exp(x[0]),
        f_blood: m::exp(x[1]),
        s_o2: sigmoid(x[2]),
        c_bili_um: x[3] * BILI_SCALE,
        a_scat: m::exp(x[4]),
        near_path: m::exp(x[5]),
    }
}

fn residuals(x: &[f32; NP], bands: &[Band; N_LED], ln_meas: &[f32; N_CH], valid: &[bool; N_CH], r: &mut [f32; NR]) {
    let p = x_to_params(x);
    for led in 0..N_LED {
        for det in 0..N_DET {
            let k = led * N_DET + det;
            r[k] = if valid[k] {
                let path = if det == 0 { p.near_path } else { 1.0 };
                let model = model_reflectance_band(&p, &bands[led], RHO_MM[det], path);
                ln_meas[k] - m::ln(if model > 1e-30 { model } else { 1e-30 })
            } else {
                0.0
            };
        }
    }
    r[N_CH] = (x[1] - PRIOR_LN_FBLOOD) / PRIOR_SIGMA;
    r[N_CH + 1] = (x[2] - PRIOR_LOGIT_SO2) / PRIOR_SIGMA;
    r[N_CH + 2] = x[5] / PRIOR_LN_PATH_SIGMA;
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

fn lm(x0: [f32; NP], bands: &[Band; N_LED], ln_meas: &[f32; N_CH], valid: &[bool; N_CH]) -> ([f32; NP], f32, u32) {
    let mut x = x0;
    clamp_x(&mut x);
    let mut r = [0.0f32; NR];
    residuals(&x, bands, ln_meas, valid, &mut r);
    let mut c = cost(&r);
    let mut lambda = 1e-2f32;
    let mut iters = 0;

    while iters < MAX_ITERS {
        iters += 1;
        // Forward-difference Jacobian.
        let mut jac = [[0.0f32; NP]; NR];
        for j in 0..NP {
            let h = 2e-3;
            let mut xh = x;
            xh[j] += h;
            let mut rh = [0.0f32; NR];
            residuals(&xh, bands, ln_meas, valid, &mut rh);
            for i in 0..NR {
                jac[i][j] = (rh[i] - r[i]) / h;
            }
        }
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
            clamp_x(&mut xn);
            let mut rn = [0.0f32; NR];
            residuals(&xn, bands, ln_meas, valid, &mut rn);
            let cn = cost(&rn);
            if cn < c {
                let gain = c - cn;
                x = xn;
                r = rn;
                c = cn;
                lambda = if lambda / 3.0 > 1e-7 { lambda / 3.0 } else { 1e-7 };
                improved = true;
                if gain < 1e-7 * (c + 1e-12) {
                    return (x, c, iters);
                }
                break;
            }
            lambda *= 4.0;
        }
        if !improved {
            break;
        }
    }
    (x, c, iters)
}

/// Fit the model to calibrated reflectances `r_meas[led * N_DET + det]` (mm⁻²).
/// Non-positive entries are treated as missing channels.
pub fn fit_spectrum(r_meas: &[f32; N_CH]) -> FitResult {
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
    for &lm0 in STARTS_LN_MEL.iter() {
        let x0 = [lm0, PRIOR_LN_FBLOOD, PRIOR_LOGIT_SO2, 0.4, 1.1, 0.0];
        let (x, c, it) = lm(x0, &bands, &ln_meas, &valid);
        total_iters += it;
        if best.map_or(true, |b| c < b.1) {
            best = Some((x, c, it));
        }
    }
    let (x, _, _) = best.unwrap();

    // RMS over measured channels only (exclude priors).
    let mut r = [0.0f32; NR];
    residuals(&x, &bands, &ln_meas, &valid, &mut r);
    let mut ss = 0.0;
    for k in 0..N_CH {
        ss += r[k] * r[k];
    }
    let rms = if n_valid > 0 { m::sqrt(ss / n_valid as f32) } else { f32::NAN };
    FitResult {
        params: x_to_params(&x),
        rms,
        iters: total_iters,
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
                check(ModelParams { m_mel_mm: m_mel, f_blood: 0.02, s_o2: 0.8, c_bili_um: c, a_scat: 3.5, near_path: 1.0 }, 0.5);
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
                let truth = ModelParams { m_mel_mm: m_mel, f_blood: fb, s_o2: so2, c_bili_um: 20.0, a_scat: 3.5, near_path: 1.0 };
                let fit = fit_spectrum(&synth(&truth));
                assert!(fit.ok);
                worst = worst.max((fit.params.c_bili_um - 20.0).abs());
            }
        }
        std::println!("worst prior-induced bilirubin error: {worst:.2} umol/L");
        assert!(worst < 3.5, "worst = {worst}");
    }
}
