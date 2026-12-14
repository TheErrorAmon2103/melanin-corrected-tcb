//! Fit the Monte Carlo skin model to MEASURED human skin reflectance spectra.
//!
//! Data: NIST reference data set of human skin reflectance (Cooksey, Allen &
//! Tsai 2017, doi:10.18434/M38597): 100 adult volunteers, inner forearm,
//! 8°/hemispherical reflectance factor, 25 mm sample port, beam ≈ 14 × 6 mm.
//! Fetch with `validation/fetch_data.sh`; skin tone (ITA°) comes from
//! `validation/nist_ita.py` (colorimetry of the measured spectrum, no model).
//!
//! Model: the same three-layer MC skin as the emulator's truth and algorithm
//! D's table (`mc_skin::skin_medium_with`, NOMINAL structure, same spectra),
//! seen by the NIST instrument: pencil-beam photons tallied in 0.5 mm radial
//! bins, each bin weighted by the probability that a photon exiting at that
//! distance from a point of the beam lands inside the 25 mm port (beam
//! uniform over 14 × 6 mm, centred; ASSUMED), plus specular reflection.
//!
//! Free parameters per subject: melanosome fraction, blood volume fraction,
//! SO₂, μs′(500 nm) = a and its power b. Epidermal thickness is FIXED (default
//! 0.07 mm; `--t-epi` for a sensitivity run); bilirubin is 0; there is NO
//! carotenoid, water or lipid absorber in the model. Fit window 450–850 nm (the
//! meter's LED range) on NIST's own 3 nm grid; 410–448 nm is reported unfitted.
//!
//! Output: validation/nist_fit[_tXX].csv (per subject) and
//! validation/nist_residuals[_tXX].csv (mean residual spectrum per ITA group).
//!
//! Usage: cargo run --release -p tcb-emu --example nist_fit [-- --t-epi 0.10 --photons 150000]

use std::collections::HashMap;
use tcb_core::spectra::{mua_blood, mua_melanosome, mua_skin_baseline};
use tcb_emu::mc::{simulate_parallel, Options};
use tcb_emu::mc_skin::{lagrange3, quad_window, skin_medium_with, DetTable, MUA0, NOMINAL};

const PORT_R: f64 = 12.5;
/// Fit parameters: ln f_mel, ln f_blood, logit SO₂, ln a, b, ln k_base.
const NP: usize = 6;
/// μs′ nodes (mm⁻¹). Wider than the neonatal table's 0.9–7.5: adult forearm fits
/// pinned the first version's upper bound (e² ≈ 7.4 mm⁻¹ at 500 nm) for every subject.
const S_LO: f64 = 0.3;
const S_HI: f64 = 40.0;
const N_NODES: usize = 12;

fn s_nodes() -> Vec<f64> {
    (0..N_NODES).map(|i| S_LO * (S_HI / S_LO).powf(i as f64 / (N_NODES - 1) as f64)).collect()
}
const BEAM_HALF: (f64, f64) = (3.0, 7.0); // x, y half-sizes, mm
const BIN: f64 = 0.5;
const R_MAX: f64 = 25.0;

/// Probability that a photon entering uniformly over the beam and exiting at
/// distance `r` in a uniformly random direction exits inside the port.
fn collection(r: f64) -> f64 {
    let (nx, ny, na) = (24, 56, 360);
    let mut hit = 0usize;
    for i in 0..nx {
        let x = -BEAM_HALF.0 + (i as f64 + 0.5) * 2.0 * BEAM_HALF.0 / nx as f64;
        for j in 0..ny {
            let y = -BEAM_HALF.1 + (j as f64 + 0.5) * 2.0 * BEAM_HALF.1 / ny as f64;
            for k in 0..na {
                let a = (k as f64 + 0.5) * std::f64::consts::TAU / na as f64;
                let (ex, ey) = (x + r * a.cos(), y + r * a.sin());
                if ex * ex + ey * ey < PORT_R * PORT_R {
                    hit += 1;
                }
            }
        }
    }
    hit as f64 / (nx * ny * na) as f64
}

/// ln μa grid for one layer: `n` points from MUA0 to `hi` (mm⁻¹).
const GRID_N: [usize; 3] = [44, 44, 16];
const GRID_HI: [f64; 3] = [120.0, 120.0, 4.0];

fn grid_axis(k: usize) -> (f64, f64) {
    let lo = MUA0[k].ln();
    (lo, (GRID_HI[k].ln() - lo) / (GRID_N[k] - 1) as f64)
}

/// Cubic Lagrange weights on 4 grid points around `u` (in grid units), window clamped to the grid.
fn cubic(u: f64, n: usize) -> (usize, [f64; 4]) {
    let i0 = (u.floor() as isize - 1).clamp(0, n as isize - 4) as usize;
    let t = u - i0 as f64;
    let w = [
        -(t - 1.0) * (t - 2.0) * (t - 3.0) / 6.0,
        t * (t - 2.0) * (t - 3.0) / 2.0,
        -t * (t - 1.0) * (t - 3.0) / 2.0,
        t * (t - 1.0) * (t - 2.0) / 6.0,
    ];
    (i0, w)
}

struct Node {
    ln_musp: f64,
    n: f64,
    specular: f64,
    tab: DetTable,
    /// ln(diffuse R) on the ln μa grid, index [i0][i1][i2].
    grid: Vec<f64>,
}

impl Node {
    fn build(t_epi: f64, musp: f64, photons: u64, seed: u64, eff: &[f64]) -> Self {
        let bins: Vec<(f64, f64)> = (0..eff.len()).map(|b| (b as f64 * BIN, (b + 1) as f64 * BIN)).collect();
        let opt = Options { r_max: R_MAX, detectors: bins, ..Options::default() };
        let t = simulate_parallel(&skin_medium_with(&NOMINAL, t_epi, musp), &opt, photons, seed);
        let mut tab = DetTable::default();
        for p in &t.detected {
            tab.w.push(p.w * eff[p.det as usize] as f32);
            for k in 0..3 {
                tab.l[k].push(p.path[k]);
            }
        }
        let mut node = Node { ln_musp: musp.ln(), n: t.n_photons as f64, specular: t.rsp(), tab, grid: Vec::new() };
        // Tabulating once replaces a sum over every detected photon per wavelength per LM evaluation.
        let ax = [0, 1, 2].map(grid_axis);
        let mut grid = vec![0.0; GRID_N[0] * GRID_N[1] * GRID_N[2]];
        std::thread::scope(|sc| {
            let node = &node;
            let per = GRID_N[1] * GRID_N[2];
            for (i0, out) in grid.chunks_mut(per).enumerate() {
                sc.spawn(move || {
                    for i1 in 0..GRID_N[1] {
                        for i2 in 0..GRID_N[2] {
                            let mua = [(ax[0].0 + i0 as f64 * ax[0].1).exp(), (ax[1].0 + i1 as f64 * ax[1].1).exp(), (ax[2].0 + i2 as f64 * ax[2].1).exp()];
                            out[i1 * GRID_N[2] + i2] = node.diffuse_exact(mua).max(1e-300).ln();
                        }
                    }
                });
            }
        });
        node.grid = grid;
        node
    }

    /// Diffuse reflectance collected by the port, tricubic interpolation of ln R in ln μa.
    fn diffuse(&self, mua: [f64; 3]) -> f64 {
        let mut idx = [(0usize, [0.0; 4]); 3];
        for k in 0..3 {
            let (lo, step) = grid_axis(k);
            let u = (mua[k].max(MUA0[k]).ln() - lo) / step;
            assert!(u <= (GRID_N[k] - 1) as f64 + 1e-9, "layer {k} absorption {} above the grid", mua[k]);
            idx[k] = cubic(u, GRID_N[k]);
        }
        let mut acc = 0.0;
        for a in 0..4 {
            for b in 0..4 {
                let row = ((idx[0].0 + a) * GRID_N[1] + idx[1].0 + b) * GRID_N[2] + idx[2].0;
                let w = idx[0].1[a] * idx[1].1[b];
                for c in 0..4 {
                    acc += w * idx[2].1[c] * self.grid[row + c];
                }
            }
        }
        acc.exp()
    }

    /// Diffuse reflectance collected by the port (specular excluded), exact photon sum.
    fn diffuse_exact(&self, mua: [f64; 3]) -> f64 {
        let m = [mua[0].max(MUA0[0]), mua[1].max(MUA0[1]), mua[2].max(MUA0[2])];
        self.tab.sum(m) / self.n
    }
}

#[derive(Clone, Copy, Debug)]
struct Params {
    f_mel: f64,
    f_blood: f64,
    s_o2: f64,
    a: f64,
    b: f64,
    /// Multiplier on the melanin-free baseline absorption (1 unless `--free-baseline`).
    k_base: f64,
}

fn x_to_p(x: &[f64; NP]) -> Params {
    Params { f_mel: x[0].exp(), f_blood: x[1].exp(), s_o2: 1.0 / (1.0 + (-x[2]).exp()), a: x[3].exp(), b: x[4], k_base: x[5].exp() }
}

fn clamp(x: &mut [f64; NP]) {
    // a in 1.5–25 mm⁻¹ and b in 0–2.5 keep μs′(450–850 nm) within 0.40–32.5 mm⁻¹, inside the nodes.
    let lim = [(-7.0, -0.5), (-7.0, -1.6), (-4.0, 4.0), (1.5f64.ln(), 25f64.ln()), (0.0, 2.5), (-4.0, 1.0)];
    for (v, (lo, hi)) in x.iter_mut().zip(lim) {
        *v = v.clamp(lo, hi);
    }
}

fn layer_mua(p: &Params, nm: f64) -> [f64; 3] {
    let nmf = nm as f32;
    let base = p.k_base * mua_skin_baseline(nmf) as f64;
    let blood = mua_blood(nmf, p.s_o2 as f32) as f64;
    [
        p.f_mel * mua_melanosome(nmf) as f64 + (1.0 - p.f_mel) * base,
        p.f_blood * blood + (1.0 - p.f_blood) * base,
        NOMINAL.fat_mua_mm + NOMINAL.fat_blood * blood,
    ]
}

/// Total 8°/h reflectance factor of the model at `nm`.
fn model(nodes: &[Node], p: &Params, nm: f64) -> f64 {
    let musp = p.a * (nm / 500.0).powf(-p.b);
    assert!(musp >= S_LO * 0.999 && musp <= S_HI * 1.001, "mu_s' {musp} outside the MC nodes");
    let xs: Vec<f64> = nodes.iter().map(|n| n.ln_musp).collect();
    let j = quad_window(&xs, musp.ln());
    let mua = layer_mua(p, nm);
    let y = [0, 1, 2].map(|k| nodes[j + k].diffuse(mua).max(1e-12).ln());
    let rd = lagrange3([xs[j], xs[j + 1], xs[j + 2]], y, musp.ln()).exp();
    nodes[0].specular + rd
}

fn residuals(nodes: &[Node], x: &[f64; NP], wl: &[f64], ln_meas: &[f64]) -> Vec<f64> {
    let p = x_to_p(x);
    wl.iter().zip(ln_meas).map(|(&nm, &lm)| lm - model(nodes, &p, nm).ln()).collect()
}

fn ss(r: &[f64]) -> f64 {
    r.iter().map(|v| v * v).sum()
}

/// Levenberg–Marquardt with forward differences (host, f64).
/// Only the first `free` parameters move; the rest stay at `x0`.
fn lm(nodes: &[Node], x0: [f64; NP], free: usize, wl: &[f64], ln_meas: &[f64]) -> ([f64; NP], f64) {
    let mut x = x0;
    clamp(&mut x);
    let mut r = residuals(nodes, &x, wl, ln_meas);
    let mut c = ss(&r);
    let mut lambda = 1e-2;
    for _ in 0..60 {
        let mut jac = vec![[0.0; NP]; r.len()];
        for j in 0..free {
            let mut xh = x;
            xh[j] += 1e-4;
            let rh = residuals(nodes, &xh, wl, ln_meas);
            for i in 0..r.len() {
                jac[i][j] = (rh[i] - r[i]) / 1e-4;
            }
        }
        let mut a = [[0.0; NP]; NP];
        let mut g = [0.0; NP];
        for i in 0..r.len() {
            for p in 0..NP {
                g[p] += jac[i][p] * r[i];
                for q in 0..NP {
                    a[p][q] += jac[i][p] * jac[i][q];
                }
            }
        }
        for d in free..NP {
            a[d][d] = 1.0;
            g[d] = 0.0;
        }
        let mut improved = false;
        while lambda < 1e8 {
            let mut m = a;
            for d in 0..NP {
                m[d][d] += lambda * a[d][d].max(1e-12);
            }
            let step = solve(m, g.map(|v| -v));
            let mut xn = x;
            for k in 0..NP {
                xn[k] += step[k];
            }
            clamp(&mut xn);
            let rn = residuals(nodes, &xn, wl, ln_meas);
            let cn = ss(&rn);
            if cn < c {
                let done = (c - cn) < 1e-9 * c;
                x = xn;
                r = rn;
                c = cn;
                lambda = (lambda / 3.0).max(1e-9);
                improved = true;
                if done {
                    return (x, c);
                }
                break;
            }
            lambda *= 4.0;
        }
        if !improved {
            break;
        }
    }
    (x, c)
}

fn solve(mut a: [[f64; NP]; NP], mut b: [f64; NP]) -> [f64; NP] {
    for col in 0..NP {
        let piv = (col..NP).max_by(|&i, &j| a[i][col].abs().partial_cmp(&a[j][col].abs()).unwrap()).unwrap();
        a.swap(col, piv);
        b.swap(col, piv);
        for row in col + 1..NP {
            let f = a[row][col] / a[col][col];
            for c in col..5 {
                a[row][c] -= f * a[col][c];
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = [0.0; NP];
    for row in (0..NP).rev() {
        let s: f64 = (row + 1..NP).map(|c| a[row][c] * x[c]).sum();
        x[row] = (b[row] - s) / a[row][row];
    }
    x
}

fn load_nist(path: &str) -> (Vec<f64>, Vec<(String, Vec<f64>, [Vec<f64>; 3])>) {
    let text = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e} (run validation/fetch_data.sh)"));
    let text = String::from_utf8_lossy(&text);
    let rows: Vec<Vec<&str>> = text.lines().map(|l| l.split(',').collect()).collect();
    let hdr = rows.iter().position(|r| r[0].starts_with("Wavelength")).unwrap();
    let avg_cols: Vec<usize> = rows[hdr].iter().enumerate().filter(|(_, c)| c.trim() == "Average").map(|(i, _)| i).collect();
    let mut wl = Vec::new();
    let mut subj: Vec<(String, Vec<f64>, [Vec<f64>; 3])> =
        avg_cols.iter().map(|&i| (rows[hdr - 1][i - 3].trim().to_string(), Vec::new(), [Vec::new(), Vec::new(), Vec::new()])).collect();
    for r in &rows[hdr + 1..] {
        let Ok(nm) = r[0].trim().parse::<f64>() else { continue };
        wl.push(nm);
        for (s, &i) in subj.iter_mut().zip(&avg_cols) {
            s.1.push(r[i].trim().parse().unwrap());
            for k in 0..3 {
                s.2[k].push(r[i - 3 + k].trim().parse().unwrap());
            }
        }
    }
    (wl, subj)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |k: &str, d: f64| args.iter().position(|a| a == k).map(|i| args[i + 1].parse().unwrap()).unwrap_or(d);
    let t_epi = get("--t-epi", 0.07);
    let photons = get("--photons", 150_000.0) as u64;
    // Diagnostic: also fit a multiplier on the baseline (melanin- and blood-free) absorption.
    let free_baseline = args.iter().any(|a| a == "--free-baseline");
    let free = if free_baseline { NP } else { NP - 1 };
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    std::env::set_current_dir(&root).unwrap();

    let (wl, subjects) = load_nist("validation/data/nist_skin_reflectance.txt");
    let ita: HashMap<String, (f64, String)> = std::fs::read_to_string("validation/nist_ita.csv")
        .expect("run validation/nist_ita.py first")
        .lines()
        .skip(1)
        .map(|l| {
            let c: Vec<&str> = l.split(',').collect();
            (c[0].to_string(), (c[4].parse().unwrap(), c[5].to_string()))
        })
        .collect();

    let eff: Vec<f64> = (0..(R_MAX / BIN) as usize).map(|b| collection((b as f64 + 0.5) * BIN)).collect();
    eprintln!("port collection efficiency: r=0.25 mm {:.3}, 5 mm {:.3}, 10 mm {:.3}, 15 mm {:.3}", eff[0], eff[10], eff[20], eff[30]);
    eprintln!("tracing {} MC nodes x {photons} photons (t_epi {t_epi} mm, nominal structure)...", s_nodes().len());
    let nodes: Vec<Node> = s_nodes().iter().enumerate().map(|(k, &s)| Node::build(t_epi, s, photons, 4242 + k as u64, &eff)).collect();

    // Interpolation check: grid vs exact photon sum at random absorptions.
    {
        let mut rng = 12345u64;
        let mut u = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (rng >> 11) as f64 / (1u64 << 53) as f64
        };
        let (mut worst, mut checked) = (0.0f64, 0);
        for _ in 0..400 {
            let node = &nodes[(u() * nodes.len() as f64) as usize];
            let mua = [0, 1, 2].map(|k| (MUA0[k].ln() + u() * (GRID_HI[k].ln() - MUA0[k].ln())).exp());
            let exact = node.diffuse_exact(mua);
            if exact > 1e-4 {
                let e = (node.diffuse(mua) / exact).ln().abs();
                assert!(e.is_finite());
                worst = worst.max(e);
                checked += 1;
            }
        }
        eprintln!("ln R grid vs exact photon sum, {checked} of 400 random points with R > 1e-4: max |ln error| {worst:.2e}");
    }

    // Forward prediction, no fitting: literature adult-skin parameters
    // (μs′ = 4.6 mm⁻¹ · (λ/500)^-1.42, skin average, Jacques 2013, Phys. Med. Biol.
    // 58:R37; blood 2 %, SO₂ 0.7; melanosome fraction 0.02 for light skin) against
    // the median measured spectrum of the "light" ITA group.
    {
        let lit = Params { f_mel: 0.02, f_blood: 0.02, s_o2: 0.7, a: 4.6, b: 1.42, k_base: 1.0 };
        let light: Vec<&Vec<f64>> = subjects.iter().filter(|s| ita[&s.0].1 == "light").map(|s| &s.1).collect();
        eprintln!("forward prediction, literature parameters, vs median of {} 'light' subjects:", light.len());
        eprintln!("   nm  measured  model  ln(meas/model)");
        for target in [450.0, 500.0, 540.0, 577.0, 600.0, 650.0, 700.0, 750.0, 800.0, 850.0] {
            let i = (0..wl.len()).min_by(|&a, &b| (wl[a] - target).abs().partial_cmp(&(wl[b] - target).abs()).unwrap()).unwrap();
            let mut v: Vec<f64> = light.iter().map(|r| r[i]).collect();
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let (m, md) = (v[v.len() / 2], model(&nodes, &lit, wl[i]));
            eprintln!("  {:>4} {m:>8.3} {md:>6.3} {:>+8.3}", wl[i], (m / md).ln());
        }
    }

    // Where does the light go? Literature parameters at 800 nm, no radial cutoff,
    // nominal structure vs a homogeneous semi-infinite dermis.
    {
        use tcb_emu::mc::{Layer, Medium};
        let lit = Params { f_mel: 0.02, f_blood: 0.02, s_o2: 0.7, a: 4.6, b: 1.42, k_base: 1.0 };
        let mua = layer_mua(&lit, 800.0);
        let musp = lit.a * 1.6f64.powf(-lit.b);
        let mus = musp / (1.0 - NOMINAL.g);
        let mut nominal = skin_medium_with(&NOMINAL, t_epi, musp);
        for (l, m) in nominal.layers.iter_mut().zip(mua) {
            l.mua = m;
        }
        let homog = Medium {
            n_above: 1.0,
            n_below: 1.0,
            layers: vec![
                Layer { n: 1.4, mua: mua[0], mus, g: NOMINAL.g, d: t_epi },
                Layer { n: 1.4, mua: mua[1], mus, g: NOMINAL.g, d: f64::INFINITY },
            ],
        };
        for (name, med) in [("nominal (dermis 1.2 mm over fat)", &nominal), ("homogeneous dermis", &homog)] {
            let bins: Vec<(f64, f64)> = (0..400).map(|b| (b as f64 * BIN, (b + 1) as f64 * BIN)).collect();
            let opt = Options { detectors: bins, ..Options::default() };
            let t = simulate_parallel(med, &opt, 100_000, 99);
            let (mut total, mut port) = (0.0, 0.0);
            for p in &t.detected {
                total += p.w as f64;
                let r = (p.det as f64 + 0.5) * BIN;
                port += p.w as f64 * if r < R_MAX { eff[p.det as usize] } else { 0.0 };
            }
            let n = t.n_photons as f64;
            eprintln!(
                "800 nm, literature parameters, {name}: diffuse R total {:.3}, within r<25 mm {:.3}, collected by the 25 mm port {:.3}; specular {:.3}",
                t.diffuse_reflect / n, total / n, port / n, t.rsp()
            );
        }
    }

    // Fit window on NIST's own grid (every point, 3 nm), and the unfitted blue window.
    let fit_idx: Vec<usize> = (0..wl.len()).filter(|&i| wl[i] >= 450.0 && wl[i] <= 850.0).collect();
    let blue_idx: Vec<usize> = (0..wl.len()).filter(|&i| wl[i] >= 410.0 && wl[i] < 450.0).collect();
    let fwl: Vec<f64> = fit_idx.iter().map(|&i| wl[i]).collect();

    let threads = std::thread::available_parallelism().map(|v| v.get()).unwrap_or(1);
    let results: Vec<_> = std::thread::scope(|sc| {
        let chunks: Vec<_> = subjects.chunks(subjects.len().div_ceil(threads)).collect();
        let hs: Vec<_> = chunks
            .into_iter()
            .map(|chunk| {
                let (nodes, fwl, fit_idx, blue_idx, wl) = (&nodes, &fwl, &fit_idx, &blue_idx, &wl);
                let free = free;
                sc.spawn(move || {
                    chunk
                        .iter()
                        .map(|(name, r, reps)| {
                            let lm_meas: Vec<f64> = fit_idx.iter().map(|&i| r[i].ln()).collect();
                            let mut best: Option<([f64; NP], f64)> = None;
                            for &m0 in &[-4.6, -3.0, -1.8] {
                                let (x, c) = lm(nodes, [m0, -3.5, 1.4, 1.0, 1.2, 0.0], NP - 1, fwl, &lm_meas);
                                if best.map_or(true, |b| c < b.1) {
                                    best = Some((x, c));
                                }
                            }
                            let (mut x, mut c) = best.unwrap();
                            if free == NP {
                                // Continue from the 5-parameter optimum, so adding k_base cannot end worse.
                                (x, c) = lm(nodes, x, NP, fwl, &lm_meas);
                            }
                            let p = x_to_p(&x);
                            let res = residuals(nodes, &x, fwl, &lm_meas);
                            let rms = (c / res.len() as f64).sqrt();
                            let blue: Vec<f64> = blue_idx.iter().map(|&i| r[i].ln() - model(nodes, &p, wl[i]).ln()).collect();
                            let blue_mean = blue.iter().sum::<f64>() / blue.len() as f64;
                            // repeatability: RMS of ln(R_k / R_avg) over the fit window, 3 repeats
                            let mut rep = 0.0;
                            for k in 0..3 {
                                for &i in fit_idx {
                                    rep += (reps[k][i] / r[i]).ln().powi(2);
                                }
                            }
                            let rep = (rep / (3 * fit_idx.len()) as f64).sqrt();
                            (name.clone(), p, rms, blue_mean, rep, res)
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });

    let tag = if (t_epi - 0.07).abs() < 1e-9 { String::new() } else { format!("_t{:03}", (t_epi * 1000.0).round() as u32) };
    let tag = if free_baseline { format!("{tag}_kb") } else { tag };
    let mut csv = String::from("subject,ITA_deg,category,f_mel,f_blood,s_o2,a_scat_500,b_scat,k_base,rms_ln_450_850,mean_ln_resid_410_448,repeat_rms_ln\n");
    let groups = ["very light", "light", "intermediate", "tan", "brown"];
    let mut gres: HashMap<&str, (Vec<f64>, usize)> = groups.iter().map(|g| (*g, (vec![0.0; fwl.len()], 0))).collect();
    for (name, p, rms, blue, rep, res) in &results {
        let (ita_v, cat) = &ita[name];
        csv += &format!("{name},{ita_v:.1},{cat},{:.4},{:.4},{:.3},{:.3},{:.3},{:.3},{rms:.4},{blue:+.4},{rep:.4}\n", p.f_mel, p.f_blood, p.s_o2, p.a, p.b, p.k_base);
        if let Some(g) = gres.get_mut(cat.as_str()) {
            for (a, b) in g.0.iter_mut().zip(res) {
                *a += b;
            }
            g.1 += 1;
        }
    }
    std::fs::write(format!("validation/nist_fit{tag}.csv"), csv).unwrap();
    let mut rcsv = String::from("nm");
    for g in groups {
        rcsv += &format!(",{g} (n={})", gres[g].1);
    }
    rcsv += "\n";
    for (i, nm) in fwl.iter().enumerate() {
        rcsv += &format!("{nm}");
        for g in groups {
            let (s, n) = &gres[g];
            rcsv += &format!(",{:+.4}", if *n > 0 { s[i] / *n as f64 } else { f64::NAN });
        }
        rcsv += "\n";
    }
    std::fs::write(format!("validation/nist_residuals{tag}.csv"), rcsv).unwrap();

    // Summary by ITA group.
    println!("t_epi {t_epi} mm; fit 450–850 nm, {} points per subject", fwl.len());
    println!("{:<13} {:>3} | {:>16} | {:>22} | {:>12} | {:>14}", "ITA group", "n", "RMS ln R, median", "melanosome fraction", "repeat RMS", "410–448 resid");
    for g in groups {
        let sel: Vec<_> = results.iter().filter(|r| ita[&r.0].1 == g).collect();
        if sel.is_empty() {
            continue;
        }
        let med = |mut v: Vec<f64>| {
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            v[v.len() / 2]
        };
        let rms = med(sel.iter().map(|r| r.2).collect());
        let fm: Vec<f64> = sel.iter().map(|r| r.1.f_mel).collect();
        let rep = med(sel.iter().map(|r| r.4).collect());
        let blue = med(sel.iter().map(|r| r.3).collect());
        println!(
            "{g:<13} {:>3} | {rms:>16.4} | {:>6.3} (min {:.3} max {:.3}) | {rep:>12.4} | {blue:>+14.3}",
            sel.len(),
            med(fm.clone()),
            fm.iter().cloned().fold(f64::INFINITY, f64::min),
            fm.iter().cloned().fold(0.0, f64::max)
        );
    }
    let mut all: Vec<f64> = results.iter().map(|r| r.2).collect();
    all.sort_by(|a, b| a.partial_cmp(b).unwrap());
    println!("all {}: RMS ln R median {:.4}, p90 {:.4}, max {:.4}", all.len(), all[all.len() / 2], all[all.len() * 9 / 10], all[all.len() - 1]);
    println!("wrote validation/nist_fit{tag}.csv, validation/nist_residuals{tag}.csv");
}
