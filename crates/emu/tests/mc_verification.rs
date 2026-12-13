//! Verification of the Monte Carlo engine (`tcb_emu::mc`).
//!
//! Exact results (must agree within statistical error, 3 standard errors):
//! * Henyey–Greenstein sampling: ⟨cos θ⟩ = g.
//! * Non-scattering slab: Beer–Lambert transmission, and Fresnel multiple
//!   reflections R = r + (1−r)² r T² / (1 − r² T²).
//! * Path-length invariance (Blanco & Fournier 2003; Martelli et al., Sci. Rep.
//!   11, 19486 (2021)): non-absorbing slab, matched boundaries, Lambertian
//!   illumination: ⟨L⟩ = 2d for ANY scattering coefficient and anisotropy.
//! * Semi-infinite isotropic medium, matched boundary (Chandrasekhar):
//!   plane albedo for normal incidence = 1 − H(1)·√(1−ϖ).
//!
//! Published benchmarks (values copied from the MCML manual, Wang & Jacques
//! 1992/1995, Tables 6.1, 6.2, 6.7):
//! * B1 slab n = 1, μa = 10, μs = 90 cm⁻¹, g = 0.75, d = 0.02 cm:
//!   van de Hulst (1980) Rd = 0.09739, Tt = 0.66096.
//! * B2 semi-infinite n = 1.5, μa = 10, μs = 90 cm⁻¹, g = 0:
//!   Giovanelli (1955) 0.2600. The manual does not say whether this includes
//!   the specular part; it matches our specular + diffuse (0.0400 + 0.2199),
//!   while our diffuse part alone is 0.040 lower. Since the same code matches
//!   B3 (mismatched, diffuse-only) and the exact Fresnel slab, we read
//!   Giovanelli's value as TOTAL reflectance. This is an interpretation.
//! * B3 three layers (n 1.37; [μa, μs, g, d] = [1, 100, 0.9, 0.1],
//!   [1, 10, 0, 0.1], [2, 10, 0.7, 0.2] cm), air above and below:
//!   MCML Rd = 0.2375, Tt = 0.0965; Gardner et al. (1992) 0.2381, 0.0974.

use tcb_emu::mc::*;
use tcb_emu::rng::Rng;

fn slab(n_out: f64, layers: Vec<Layer>) -> Medium {
    Medium { n_above: n_out, n_below: n_out, layers }
}

fn lay(n: f64, mua: f64, mus: f64, g: f64, d: f64) -> Layer {
    Layer { n, mua, mus, g, d }
}

fn check(name: &str, got: f64, se: f64, reference: f64, ref_precision: f64) {
    let tol = 3.0 * se + ref_precision;
    println!("{name}: MC {got:.5} ± {se:.5} (1 SE), reference {reference:.5}, |diff| {:.5}, tol {tol:.5}", (got - reference).abs());
    assert!((got - reference).abs() <= tol, "{name}: {got} vs {reference} (tol {tol})");
}

// ------------------------------------------------------------------ exact --

#[test]
fn hg_sampling_mean_cosine_equals_g() {
    let mut rng = Rng::new(3);
    let n = 2_000_000;
    for g in [-0.3, 0.0, 0.5, 0.75, 0.9] {
        let v: Vec<f64> = (0..n).map(|_| sample_hg(g, rng.f64())).collect();
        let mean = v.iter().sum::<f64>() / n as f64;
        let var = v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n as f64 - 1.0);
        check(&format!("HG <cos> g={g}"), mean, (var / n as f64).sqrt(), g, 0.0);
    }
}

#[test]
fn beer_lambert_non_scattering_slab_is_exact() {
    let m = slab(1.0, vec![lay(1.0, 1.0, 0.0, 0.0, 2.0)]);
    let t = simulate(&m, &Options::default(), 10_000, 1);
    assert!((t.tt() - (-2.0f64).exp()).abs() < 1e-12, "Tt {}", t.tt());
    assert_eq!(t.rd(), 0.0);
    assert!((t.absorbed_fraction() - (1.0 - (-2.0f64).exp())).abs() < 1e-12);
}

#[test]
fn fresnel_multiple_reflections_in_clear_slab() {
    // Glass-like slab in air, normal incidence, absorbing but not scattering.
    let (n, mua, d) = (1.5, 0.5, 1.0);
    let r = ((n - 1.0) / (n + 1.0)) as f64;
    let r = r * r;
    let tr = (-mua * d as f64).exp();
    let exact_r = r + (1.0 - r).powi(2) * r * tr * tr / (1.0 - r * r * tr * tr);
    let exact_t = (1.0 - r).powi(2) * tr / (1.0 - r * r * tr * tr);
    let m = slab(1.0, vec![lay(n, mua, 0.0, 0.0, d)]);
    let (rm, rse) = batch_stats(10, 200_000, 11, |np, s| {
        let t = simulate(&m, &Options::default(), np, s);
        t.rsp() + t.rd()
    });
    check("clear slab R", rm, rse, exact_r, 0.0);
    let (tm, tse) = batch_stats(10, 200_000, 12, |np, s| simulate(&m, &Options::default(), np, s).tt());
    check("clear slab T", tm, tse, exact_t, 0.0);
}

#[test]
fn energy_is_conserved() {
    let m = slab(1.0, vec![lay(1.37, 1.0, 100.0, 0.9, 0.1), lay(1.37, 1.0, 10.0, 0.0, 0.1), lay(1.37, 2.0, 10.0, 0.7, 0.2)]);
    let t = simulate_parallel(&m, &Options::default(), 400_000, 5);
    let total = (t.specular + t.diffuse_reflect + t.transmit + t.absorbed + t.lost) / t.n_photons as f64;
    println!("energy balance: {total:.5}");
    // Roulette conserves energy only on average.
    assert!((total - 1.0).abs() < 3e-3, "total {total}");
}

#[test]
fn mean_path_length_invariance_slab() {
    let d = 1.0;
    let opt = Options { launch: Launch::Lambertian, ..Options::default() };
    for (mus, g) in [(1.0, 0.0), (5.0, 0.9), (20.0, 0.0), (20.0, 0.8)] {
        let m = slab(1.0, vec![lay(1.0, 0.0, mus, g, d)]);
        let (mean, se) = batch_stats(10, 40_000, 21, |np, s| simulate(&m, &opt, np, s).mean_path());
        check(&format!("<L> mus={mus} g={g}"), mean, se, 2.0 * d, 0.0);
    }
}

/// Chandrasekhar H-function for isotropic scattering, single-scattering albedo `w`,
/// from 1/H(μ) = √(1−w) + (w/2)∫₀¹ μ' H(μ')/(μ+μ') dμ', midpoint rule.
fn h_function(w: f64, n: usize) -> (Vec<f64>, Vec<f64>) {
    let mu: Vec<f64> = (0..n).map(|i| (i as f64 + 0.5) / n as f64).collect();
    let dmu = 1.0 / n as f64;
    let mut h = vec![1.0; n];
    for _ in 0..500 {
        let new: Vec<f64> = mu
            .iter()
            .map(|&m| {
                let s: f64 = mu.iter().zip(&h).map(|(&mp, &hp)| mp * hp / (m + mp)).sum::<f64>() * dmu;
                1.0 / ((1.0 - w).sqrt() + 0.5 * w * s)
            })
            .collect();
        let diff = new.iter().zip(&h).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        h = new;
        if diff < 1e-13 {
            break;
        }
    }
    (mu, h)
}

fn h_at_one(w: f64) -> f64 {
    // H(1) from the converged H on the grid, via one more application of the equation at μ = 1.
    let n = 4000;
    let (mu, h) = h_function(w, n);
    let s: f64 = mu.iter().zip(&h).map(|(&mp, &hp)| mp * hp / (1.0 + mp)).sum::<f64>() / n as f64;
    1.0 / ((1.0 - w).sqrt() + 0.5 * w * s)
}

#[test]
fn h_function_solver_satisfies_moment_identity() {
    // Exact identity: ∫₀¹ H(μ) dμ = (2/w)(1 − √(1−w)).
    for w in [0.5, 0.9] {
        let n = 4000;
        let (_, h) = h_function(w, n);
        let alpha0 = h.iter().sum::<f64>() / n as f64;
        let exact = 2.0 / w * (1.0 - (1.0 - w).sqrt());
        println!("w={w}: alpha0 {alpha0:.6} exact {exact:.6}");
        assert!((alpha0 - exact).abs() < 1e-4);
    }
}

#[test]
fn semi_infinite_isotropic_albedo_matches_chandrasekhar() {
    for w in [0.5, 0.9] {
        let exact = 1.0 - h_at_one(w) * (1.0 - w).sqrt();
        let m = slab(1.0, vec![lay(1.0, 1.0 - w, w, 0.0, f64::INFINITY)]);
        let (mean, se) = batch_stats(10, 200_000, 31, |np, s| simulate(&m, &Options::default(), np, s).rd());
        check(&format!("semi-infinite albedo w={w}"), mean, se, exact, 1e-5);
    }
}

// ------------------------------------------------------------- published --

#[test]
fn benchmark_b1_van_de_hulst_slab() {
    let m = slab(1.0, vec![lay(1.0, 10.0, 90.0, 0.75, 0.02)]);
    let (rd, rd_se) = batch_stats(10, 200_000, 41, |np, s| simulate(&m, &Options::default(), np, s).rd());
    let (tt, tt_se) = batch_stats(10, 200_000, 42, |np, s| simulate(&m, &Options::default(), np, s).tt());
    // van de Hulst values are given to 5 decimals: ±0.000005.
    check("B1 Rd", rd, rd_se, 0.09739, 5e-6);
    check("B1 Tt", tt, tt_se, 0.66096, 5e-6);
}

#[test]
fn benchmark_b2_giovanelli_semi_infinite_mismatched() {
    let m = Medium { n_above: 1.0, n_below: 1.0, layers: vec![lay(1.5, 10.0, 90.0, 0.0, f64::INFINITY)] };
    let (r, se) = batch_stats(10, 200_000, 51, |np, s| {
        let t = simulate(&m, &Options::default(), np, s);
        t.rsp() + t.rd()
    });
    // Giovanelli value printed to 4 decimals: ±0.00005.
    check("B2 Rsp + Rd", r, se, 0.2600, 5e-5);
}

#[test]
fn benchmark_b3_three_layer_mcml() {
    let m = slab(1.0, vec![lay(1.37, 1.0, 100.0, 0.9, 0.1), lay(1.37, 1.0, 10.0, 0.0, 0.1), lay(1.37, 2.0, 10.0, 0.7, 0.2)]);
    let (rd, rse) = batch_stats(10, 100_000, 61, |np, s| simulate(&m, &Options::default(), np, s).rd());
    let (tt, tse) = batch_stats(10, 100_000, 62, |np, s| simulate(&m, &Options::default(), np, s).tt());
    // Both references are Monte Carlo runs without a published standard
    // error, and they differ from each other by 0.0006 (Rd) and 0.0009 (Tt).
    // Accept 3 SE of ours plus 0.0015 around the MCML value.
    check("B3 Rd (MCML 0.2375, Gardner 0.2381)", rd, rse, 0.2375, 0.0015);
    check("B3 Tt (MCML 0.0965, Gardner 0.0974)", tt, tse, 0.0965, 0.0015);
}

// ---------------------------------------------------- diffusion agreement --

/// Exact consistency: the radial histogram integrates to the total diffuse reflectance.
/// Approximate: diffusion theory (Farrell 1992) should match MC far from the
/// source. Measured: ratio ≈ 0.99 at ρ·μs′ = 12, but 0.63–1.21 for ρ·μs′ = 0.5–5
/// (see `examples/mc_vs_diffusion.rs`): diffusion is NOT accurate at the
/// meter's own distances, which is why the MC truth model exists.
#[test]
fn radial_tally_is_consistent_and_far_field_matches_diffusion() {
    let (mua, musp, g, n) = (0.01, 1.0, 0.9, 1.4);
    let m = Medium { n_above: 1.0, n_below: 1.0, layers: vec![lay(n, mua, musp / (1.0 - g), g, f64::INFINITY)] };
    let dr = 0.1;
    let opt = Options { radial: Some((dr, 400)), ..Options::default() };
    let t = simulate_parallel(&m, &opt, 4_000_000, 71);

    let in_hist: f64 = t.radial.iter().sum::<f64>() / t.n_photons as f64;
    let tail = t.rd() - in_hist; // escaped beyond 40 mm
    println!("Rd {:.5}, in histogram {in_hist:.5}, beyond 40 mm {tail:.2e}", t.rd());
    assert!(tail >= 0.0 && tail < 1e-3);

    let r_at = |rho: f64| {
        let i = (rho / dr) as usize;
        let (lo, hi) = (i as f64 * dr, (i + 1) as f64 * dr);
        let mc = t.radial[i] / (t.n_photons as f64 * std::f64::consts::PI * (hi * hi - lo * lo));
        let d = tcb_core::optics::farrell(((lo + hi) / 2.0) as f32, mua as f32, musp as f32) as f64;
        mc / d
    };
    for rho in [12.0, 15.0] {
        let ratio = r_at(rho);
        println!("rho*musp {rho}: MC/diffusion {ratio:.3}");
        assert!((ratio - 1.0).abs() < 0.06, "rho {rho}: ratio {ratio}");
    }
}
