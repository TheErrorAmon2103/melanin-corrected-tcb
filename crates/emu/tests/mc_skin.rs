//! Checks of the Monte Carlo skin truth model (`tcb_emu::mc_skin`).

use tcb_emu::mc::{batch_stats, simulate, Options};
use tcb_emu::mc_skin::*;

/// Absorption sets (epidermis, dermis, fat), mm⁻¹, spanning the sweep:
/// near-infrared light skin, blue light skin, blue very dark skin.
const CASES: [(&str, [f64; 3]); 3] = [
    ("850nm light", [0.20, 0.03, 0.012]),
    ("450nm light", [1.5, 0.9, 0.5]),
    ("450nm very dark", [30.0, 0.9, 0.5]),
];

fn direct(t_epi: f64, musp: f64, mua: [f64; 3], det: usize, n: u64, seed: u64) -> f64 {
    let mut m = skin_medium(t_epi, musp);
    for k in 0..3 {
        m.layers[k].mua = mua[k];
    }
    let opt = Options { r_max: R_MAX_MM, detectors: detectors(), ..Options::default() };
    let t = simulate(&m, &opt, n, seed);
    let (lo, hi) = detectors()[det];
    let w: f64 = t.detected.iter().filter(|p| p.det as usize == det).map(|p| p.w as f64).sum();
    w / (n as f64 * std::f64::consts::PI * (hi * hi - lo * lo))
}

/// Re-weighting stored path lengths must reproduce a simulation run directly
/// at the target absorption (same physics, independent random numbers).
/// Note: each method reuses its seeds across the six cases, so their errors
/// are correlated between cases (a shared fluctuation gives same-sign diffs).
#[test]
fn reweighting_matches_direct_simulation() {
    let (t_epi, musp) = (0.07, 3.5);
    for (name, mua) in CASES {
        for det in 0..2 {
            let (rw, rw_se) = batch_stats(8, 150_000, 100, |n, s| NodeTable::build(t_epi, musp, n, s).reflectance(det, mua));
            let (dr, dr_se) = batch_stats(8, 150_000, 200, |n, s| direct(t_epi, musp, mua, det, n, s));
            let se = (rw_se * rw_se + dr_se * dr_se).sqrt();
            println!("{name} det{det}: reweighted {rw:.4e} ± {rw_se:.1e}, direct {dr:.4e} ± {dr_se:.1e}, diff {:.2} SE", (rw - dr) / se);
            assert!((rw - dr).abs() < 3.5 * se, "{name} det {det}");
        }
    }
}

/// Discarding photons beyond R_MAX_MM must not bias the detectors (worst
/// case: weakest absorption, where long lateral paths survive).
#[test]
fn radial_cutoff_does_not_bias_detectors() {
    let mua = CASES[0].1;
    for det in 0..2 {
        let a = NodeTable::build_with_rmax(0.07, 1.5, 400_000, 300, R_MAX_MM).reflectance(det, mua);
        let b = NodeTable::build_with_rmax(0.07, 1.5, 400_000, 300, 3.0 * R_MAX_MM).reflectance(det, mua);
        // Same seed: identical photons until one of them crosses R_MAX_MM.
        let rel = (a - b).abs() / b;
        println!("det{det}: r_max {R_MAX_MM} mm {a:.5e} vs {} mm {b:.5e}, rel diff {rel:.2e}", 3.0 * R_MAX_MM);
        assert!(rel < 0.005);
    }
}

/// ln R is interpolated quadratically in ln μs′ (3 nodes) and linearly in t_epi.
/// Each table carries MC noise, so the test allows 3 combined standard errors
/// plus 1 % of genuine interpolation error.
#[test]
fn interpolation_error_is_within_noise_plus_one_percent() {
    let s = s_nodes();
    let ls: Vec<f64> = s.iter().map(|v| v.ln()).collect();
    let n = 1_000_000;
    let mut worst_excess = f64::MIN;
    let mut report = |label: String, interp: f64, rel_var_interp: f64, direct: (f64, f64)| {
        let rel = interp / direct.0 - 1.0;
        let se = (rel_var_interp + (direct.1 / direct.0).powi(2)).sqrt();
        let excess = rel.abs() - 3.0 * se;
        println!("{label}: error {:+.2}%, 1 SE {:.2}%", rel * 100.0, se * 100.0);
        worst_excess = worst_excess.max(excess);
    };
    for i in [1usize, 4] {
        let mid = (s[i] * s[i + 1]).sqrt();
        let j = quad_window(&ls, mid.ln());
        let tables: Vec<NodeTable> = (0..3).map(|k| NodeTable::build(0.07, s[j + k], n, 500 + k as u64)).collect();
        let direct = NodeTable::build(0.07, mid, n, 510);
        let x = [ls[j], ls[j + 1], ls[j + 2]];
        // Lagrange weights at the midpoint, for error propagation.
        let wts: [f64; 3] = core::array::from_fn(|k| {
            let mut e = [0.0; 3];
            e[k] = 1.0;
            lagrange3(x, e, mid.ln())
        });
        for (name, mua) in CASES {
            for det in 0..2 {
                let rs: Vec<(f64, f64)> = tables.iter().map(|t| t.reflectance_se(det, mua)).collect();
                let ys: [f64; 3] = core::array::from_fn(|k| rs[k].0.ln());
                let var: f64 = (0..3).map(|k| (wts[k] * rs[k].1 / rs[k].0).powi(2)).sum();
                report(format!("mus' {mid:.2} {name} det{det}"), lagrange3(x, ys, mid.ln()).exp(), var, direct.reflectance_se(det, mua));
            }
        }
    }
    let (t0, t1) = (T_NODES[0], T_NODES[1]);
    let tm = 0.5 * (t0 + t1);
    let (a, b, c) = (NodeTable::build(t0, 3.0, n, 520), NodeTable::build(t1, 3.0, n, 521), NodeTable::build(tm, 3.0, n, 522));
    for (name, mua) in CASES {
        for det in 0..2 {
            let (ra, rb) = (a.reflectance_se(det, mua), b.reflectance_se(det, mua));
            let var = 0.25 * ((ra.1 / ra.0).powi(2) + (rb.1 / rb.0).powi(2));
            report(format!("t_epi {tm:.3} {name} det{det}"), (0.5 * (ra.0.ln() + rb.0.ln())).exp(), var, c.reflectance_se(det, mua));
        }
    }
    println!("worst |error| − 3 SE = {:+.2}%", worst_excess * 100.0);
    assert!(worst_excess < 0.01);
}
