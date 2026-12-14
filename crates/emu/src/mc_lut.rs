//! Build the firmware's Monte Carlo lookup table (`tcb_core::lut`) from a
//! cached MC skin library.
//!
//! The table uses the library's nodes exactly (3 epidermal thicknesses × 8
//! μs′ values; no interpolation at build time). Each entry is the exact
//! re-weighting of that node's stored photons to the entry's absorptions.

use crate::mc_skin::{det_area, s_nodes, SkinLibrary, MUA0, N_S, S_MAX, S_MIN, T_NODES};
use tcb_core::hw::N_DET;
use tcb_core::lut::{Axis, HEADER_BYTES, MAGIC};

pub const N_T: usize = T_NODES.len();
/// Epidermal optical-depth axis: uniform in ln(OD + E_OFF) from E_MIN to E_MAX.
pub const E_OFF: f64 = 0.1;
pub const E_MIN: f64 = 0.002; // = MUA0[0] · thickest node
pub const E_MAX: f64 = 8.0;
pub const N_E: usize = 24;
pub const N_D: usize = 26;
pub const MUA_D_MAX: f64 = 30.0;
pub const N_F: usize = 10;
pub const MUA_F_MAX: f64 = 5.0;
/// ln R is stored as i16 / SCALE: resolution 0.002, range down to ln R = −65
/// (the ADC floor is near ln R = −19).
pub const SCALE: f32 = 500.0;

/// Where the firmware expects the table.
pub const LUT_PATH: &str = "firmware/lut/skin_lut.bin";

pub fn axes() -> [Axis; 5] {
    let ln_step = |lo: f64, hi: f64, n: usize| ((hi / lo).ln() / (n - 1) as f64) as f32;
    [
        Axis { start: T_NODES[0] as f32, step: (T_NODES[1] - T_NODES[0]) as f32, n: N_T },
        Axis { start: S_MIN.ln() as f32, step: ln_step(S_MIN, S_MAX, N_S), n: N_S },
        Axis { start: (E_MIN + E_OFF).ln() as f32, step: ln_step(E_MIN + E_OFF, E_MAX + E_OFF, N_E), n: N_E },
        Axis { start: MUA0[1].ln() as f32, step: ln_step(MUA0[1], MUA_D_MAX, N_D), n: N_D },
        Axis { start: MUA0[2].ln() as f32, step: ln_step(MUA0[2], MUA_F_MAX, N_F), n: N_F },
    ]
}

/// The f32 axes must land on the library's thickness and μs′ nodes.
pub fn check_axes() {
    let a = axes();
    for (i, &t) in T_NODES.iter().enumerate() {
        assert!((a[0].node(i) as f64 - t).abs() < 1e-6, "t axis");
    }
    for (i, &v) in s_nodes().iter().enumerate() {
        assert!(((a[1].node(i) as f64).exp() / v - 1.0).abs() < 1e-5, "s axis");
    }
}

/// Serialised lookup table (see `tcb_core::lut` for the layout).
pub fn build_lut(lib: &SkinLibrary) -> Vec<u8> {
    check_axes();
    let ax = axes();
    // Node values are recomputed from the f32 axes so firmware and table agree.
    let od: Vec<f64> = (0..N_E).map(|i| (ax[2].node(i) as f64).exp() - E_OFF).collect();
    let mua_d: Vec<f64> = (0..N_D).map(|i| (ax[3].node(i) as f64).exp().max(MUA0[1])).collect();
    let mua_f: Vec<f64> = (0..N_F).map(|i| (ax[4].node(i) as f64).exp().max(MUA0[2])).collect();

    // One job per (det, t, s) node; each summed by one thread, so the file is deterministic.
    let jobs: Vec<(usize, usize, usize)> =
        (0..N_DET).flat_map(|d| (0..N_T).flat_map(move |t| (0..N_S).map(move |s| (d, t, s)))).collect();
    let results: Vec<std::sync::Mutex<Vec<i16>>> = jobs.iter().map(|_| std::sync::Mutex::new(Vec::new())).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let j = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if j >= jobs.len() {
                    break;
                }
                let (det, it, is) = jobs[j];
                let t = T_NODES[it];
                let nt = lib.node(it, is);
                let tab = &nt.det[det];
                let n = tab.w.len();
                let norm = nt.n_photons as f64 * det_area(det);
                let mua_e: Vec<f64> = od.iter().map(|&e| (e / t).max(MUA0[0])).collect();
                let fac = |mua: &[f64], k: usize, wt: bool| -> Vec<Vec<f64>> {
                    mua.iter()
                        .map(|&m| {
                            (0..n)
                                .map(|i| {
                                    let v = (-(m - MUA0[k]) * tab.l[k][i] as f64).exp();
                                    if wt { v * tab.w[i] as f64 } else { v }
                                })
                                .collect()
                        })
                        .collect()
                };
                let fe = fac(&mua_e, 0, true);
                let fd = fac(&mua_d, 1, false);
                let ff = fac(&mua_f, 2, false);
                let mut out = Vec::with_capacity(N_E * N_D * N_F);
                let mut tmp = vec![0.0f64; n];
                for ie in 0..N_E {
                    for id in 0..N_D {
                        for i in 0..n {
                            tmp[i] = fe[ie][i] * fd[id][i];
                        }
                        for jf in 0..N_F {
                            let s: f64 = tmp.iter().zip(&ff[jf]).map(|(a, b)| a * b).sum();
                            let ln_r = if s > 0.0 { (s / norm).ln() } else { -65.0 };
                            out.push((ln_r.max(-65.0) as f32 * SCALE).round() as i16);
                        }
                    }
                }
                *results[j].lock().unwrap() = out;
            });
        }
    });

    let mut b = Vec::with_capacity(HEADER_BYTES + 2 * N_DET * N_T * N_S * N_E * N_D * N_F);
    b.extend_from_slice(MAGIC);
    for a in &ax {
        b.extend_from_slice(&(a.n as u32).to_le_bytes());
    }
    for a in &ax {
        b.extend_from_slice(&a.start.to_le_bytes());
        b.extend_from_slice(&a.step.to_le_bytes());
    }
    b.extend_from_slice(&(E_OFF as f32).to_le_bytes());
    for d in 0..N_DET {
        b.extend_from_slice(&(lib.reference[d] as f32).to_le_bytes());
    }
    b.extend_from_slice(&SCALE.to_le_bytes());
    assert_eq!(b.len(), HEADER_BYTES);
    for r in results {
        for v in r.into_inner().unwrap() {
            b.extend_from_slice(&v.to_le_bytes());
        }
    }
    b
}
