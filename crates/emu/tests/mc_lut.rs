//! Checks of the firmware's Monte Carlo lookup table (algorithm D).
//!
//! These need the cached "mc" library (target/mc-cache/skin-v1-2M.bin); it is
//! built on first use (about 5 minutes on 4 cores).

use tcb_core::fit::fit_spectrum_lut;
use tcb_core::hw::{N_CH, N_DET, RHO_MM};
use tcb_core::lut::Lut;
use tcb_core::optics::reference_reflectance;
use tcb_emu::mc_lut::{build_lut, LUT_PATH};
use tcb_emu::mc_skin::*;
use tcb_emu::rng::Rng;
use tcb_emu::tissue::Subject;

/// Library cache paths are relative to the workspace root.
fn at_root() {
    std::env::set_current_dir(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")).unwrap();
}

fn lib() -> SkinLibrary {
    at_root();
    load_library("mc").unwrap()
}

fn committed() -> Vec<u8> {
    at_root();
    std::fs::read(LUT_PATH).expect("firmware/lut/skin_lut.bin")
}

/// The committed table must be exactly what the builder makes from the library.
#[test]
fn committed_lut_is_reproducible() {
    assert!(build_lut(&lib()) == committed(), "firmware/lut/skin_lut.bin is stale: run `make lut`");
}

/// Interpolation over the absorption axes, at the table's own (t, μs′) nodes,
/// against exact re-weighting of the same photons (MC noise cancels: this is
/// the interpolation error alone). Random points over the range the sweep
/// uses, kept where ln R > −20 (weaker signals are below the ADC floor).
#[test]
fn absorption_interpolation_error() {
    let lib = lib();
    let bytes = committed();
    let lut = Lut::parse(&bytes).unwrap();
    let mut rng = Rng::new(7);
    let mut errs = Vec::new();
    while errs.len() < 600 {
        let it = (rng.uniform(0.0, 3.0) as usize).min(2);
        let is = (rng.uniform(0.0, N_S as f64) as usize).min(N_S - 1);
        let det = (rng.uniform(0.0, 2.0) as usize).min(1);
        let t = T_NODES[it];
        let od = rng.uniform(0.0, 1.0).powi(2) * 6.0 + 0.002; // denser at light skin
        let md = rng.uniform(0.025f64.ln(), 15f64.ln()).exp();
        let mf = rng.uniform(0.012f64.ln(), 2f64.ln()).exp();
        let exact = lib.node(it, is).reflectance(det, [od / t, md, mf]).ln();
        if exact < -20.0 {
            continue;
        }
        let got = lut.ln_r(det, t as f32, s_nodes()[is] as f32, od as f32, md as f32, mf as f32) as f64;
        errs.push((got - exact).abs());
    }
    errs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = errs.len();
    let (p50, p95, max) = (errs[n / 2], errs[n * 95 / 100], errs[n - 1]);
    println!("|ln R error| over {n} points: median {p50:.4}, 95th pct {p95:.4}, max {max:.4}");
    // Measured: median 0.0006, 95th pct 0.0029, max 0.018.
    assert!(p95 < 0.006 && max < 0.03, "p95 {p95} max {max}");
}

/// Absorption cases (OD_epi, μa dermis, μa fat): NIR light skin, blue light skin, blue dark skin.
const CASES: [(&str, f64, f64, f64); 3] = [("850nm light", 0.014, 0.03, 0.012), ("450nm light", 0.1, 0.9, 0.5), ("450nm dark", 1.75, 0.9, 0.5)];

/// Compare the table with a node simulated directly (independent photons) at
/// (t, μs′); returns the worst |relative error| − 3 SE.
fn versus_direct(lut: &Lut, t: f64, musp: f64, seed: u64) -> f64 {
    let direct = NodeTable::build(t, musp, 600_000, seed);
    let mut worst = 0.0f64;
    for (name, od, md, mf) in CASES {
        for det in 0..N_DET {
            let (r, se) = direct.reflectance_se(det, [od / t, md, mf]);
            let got = (lut.ln_r(det, t as f32, musp as f32, od as f32, md as f32, mf as f32) as f64).exp();
            println!("t {t:.3} mu_s' {musp:.2} {name} det{det}: LUT {got:.4e} direct {r:.4e} ± {se:.1e} ({:+.2}%, {:+.1} SE)",
                100.0 * (got / r - 1.0), (got - r) / se);
            worst = worst.max(((got - r).abs() - 3.0 * se) / r);
        }
    }
    worst
}

/// Interpolation in μs′ (Catmull–Rom in ln μs′): directly simulated nodes
/// halfway between table nodes. Allowed: 3 MC standard errors + 1 %.
#[test]
fn scattering_interpolation_error() {
    let lut_bytes = committed();
    let lut = Lut::parse(&lut_bytes).unwrap();
    let s = s_nodes();
    let mut worst = 0.0f64;
    for j in [0usize, 1, 3, 5, 6] {
        worst = worst.max(versus_direct(&lut, T_NODES[1], (s[j] * s[j + 1]).sqrt(), 4242 + j as u64));
    }
    println!("worst |error| beyond 3 SE: {:.2}%", 100.0 * worst);
    assert!(worst < 0.01);
}

/// Interpolation in epidermal thickness (linear between 0.04 / 0.07 / 0.10 mm,
/// the same scheme as the MC truth library, so the sweeps cannot see this
/// error): directly simulated nodes at 0.055 and 0.085 mm.
#[test]
fn thickness_interpolation_error() {
    let lut_bytes = committed();
    let lut = Lut::parse(&lut_bytes).unwrap();
    let mut worst = 0.0f64;
    for (k, &t) in [0.055f64, 0.085].iter().enumerate() {
        for (j, &musp) in [1.5f64, 3.5, 6.0].iter().enumerate() {
            worst = worst.max(versus_direct(&lut, t, musp, 5000 + 10 * k as u64 + j as u64));
        }
    }
    println!("worst |error| beyond 3 SE: {:.2}%", 100.0 * worst);
    // Regression guard; the measured value is reported in docs/verification.md.
    assert!(worst < 0.05);
}

/// Noiseless round trip: reflectances from the MC library (2 nm LED
/// integration, scattering power 1.4, other nuisances at the defaults),
/// referenced to the diffusion cap model like the firmware does, then fitted
/// with algorithm D.
/// With the "mc" library this is the table's own photons (solver + band
/// quadrature check); with "mc-b" the photons are independent.
fn round_trip(name: &str) -> f32 {
    let bytes = committed();
    let lib = load_library(name).unwrap();
    let lut = Lut::parse(&bytes).unwrap();
    let mut worst = 0.0f32;
    for &f_mel in &[0.03f32, 0.15, 0.30, 0.43] {
        for &(tsb, t_epi) in &[(5.0f32, 0.05f32), (15.0, 0.07), (25.0, 0.09)] {
            let s = Subject { f_mel, tsb_mg_dl: tsb, t_epi_mm: t_epi, b_scat: 1.4, ..Subject::default() };
            let r: [f32; N_CH] = core::array::from_fn(|k| {
                let (led, det) = (k / N_DET, k % N_DET);
                (subject_reflectance(&lib, &s, led, det) / lib.reference[det] * reference_reflectance(RHO_MM[det]) as f64) as f32
            });
            let f = fit_spectrum_lut(&r, &lut);
            let err = f.params.c_bili_um - s.tissue_bili_um();
            println!("{name}: f_mel {f_mel:.2} t_epi {t_epi:.2} TSB {tsb:>4.1}: tissue bili {:.1} vs {:.1} umol/L (err {err:+.2}), t_epi fit {:.4}, rms {:.4}, ok {}",
                f.params.c_bili_um, s.tissue_bili_um(), f.params.t_epi_mm, f.rms, f.ok);
            assert!(f.ok);
            worst = worst.max(err.abs());
        }
    }
    println!("{name}: worst |error| {worst:.2} umol/L");
    worst
}

#[test]
fn fit_recovers_bilirubin_on_own_library() {
    // Measured 1.44 umol/L.
    assert!(round_trip("mc") < 2.0);
}

#[test]
fn fit_recovers_bilirubin_on_independent_library() {
    at_root();
    if !std::path::Path::new(library_spec("mc-b").unwrap().2).exists() {
        eprintln!("skipped: mc-b library not built (make mc-library)");
        return;
    }
    // Measured 2.46 umol/L.
    assert!(round_trip("mc-b") < 3.0);
}

/// Algorithm D's analytic Jacobian against central finite differences of the
/// same residuals, at random parameter points. Thickness is kept away from the
/// table's t nodes (ln R is piecewise linear in t, so a difference across a
/// node averages two slopes); the fat-absorption axis is linear too, so a
/// small share of entries may straddle one of its nodes.
#[test]
fn analytic_jacobian_matches_finite_differences() {
    use tcb_core::fit::{jacobian, residuals, Model, NP, NR};
    use tcb_core::optics::Band;
    let bytes = committed();
    let lut = Lut::parse(&bytes).unwrap();
    let model = Model::Lut(&lut);
    let bands = Band::all();
    let ln_meas = [-5.0f32; N_CH];
    let valid = [true; N_CH];
    let mut rng = Rng::new(42);
    let mut rel = Vec::new();
    for _ in 0..40 {
        let t = [0.05f32, 0.06, 0.085, 0.092][(rng.f64() * 4.0) as usize % 4];
        let x: [f32; NP] = [
            rng.uniform32(-9.0, -3.5),        // melanin
            rng.uniform32(-5.0, -2.5),        // blood volume
            rng.uniform32(-1.0, 2.0),        // SO2 (logit)
            rng.uniform32(0.1, 1.6),         // bilirubin / 50 µM
            rng.uniform32(0.6, 1.8),         // ln a_scat
            (t / tcb_core::fit::T_EPI_D_CENTRE).ln(), // epidermal thickness
        ];
        let mut r = [0.0f32; NR];
        residuals(model, &x, &bands, &ln_meas, &valid, &mut r);
        let ja = jacobian(model, &x, &bands, &ln_meas, &valid, &r);
        for j in 0..NP {
            let h = 5e-3;
            let (mut xp, mut xm) = (x, x);
            xp[j] += h;
            xm[j] -= h;
            let (mut rp, mut rm) = ([0.0f32; NR], [0.0f32; NR]);
            residuals(model, &xp, &bands, &ln_meas, &valid, &mut rp);
            residuals(model, &xm, &bands, &ln_meas, &valid, &mut rm);
            for i in 0..NR {
                let fd = (rp[i] - rm[i]) / (2.0 * h);
                rel.push(((ja[i][j] - fd).abs() / (0.05 + fd.abs())) as f64);
            }
        }
    }
    rel.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let q = |p: f64| rel[((rel.len() - 1) as f64 * p) as usize];
    println!("analytic vs FD Jacobian, |diff|/(0.05+|fd|) over {} entries: median {:.2e}, p99 {:.2e}, max {:.2e}", rel.len(), q(0.5), q(0.99), q(1.0));
    assert!(q(0.99) < 0.02, "p99 = {}", q(0.99));
    assert!(q(1.0) < 0.2, "max = {}", q(1.0));
}
