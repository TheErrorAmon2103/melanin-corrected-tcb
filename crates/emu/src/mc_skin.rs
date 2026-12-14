//! Monte Carlo "truth" model of neonatal skin, used instead of the diffusion
//! truth with `--truth mc`.
//!
//! Three layers under air (all n = 1.4, Henyey–Greenstein g = 0.8):
//!
//! | layer     | thickness          | absorption                                     | μs′            |
//! |-----------|--------------------|------------------------------------------------|----------------|
//! | epidermis | t_epi (0.04–0.10)  | melanin + melanin-free baseline                | a·(λ/500)^-b   |
//! | dermis    | 1.2 mm             | blood (f, SO₂) + baseline + bilirubin          | a·(λ/500)^-b   |
//! | fat       | semi-infinite      | 0.01 mm⁻¹ + 0.5 % blood + bilirubin            | 0.4 × dermis   |
//!
//! Dermal thickness, fat composition, g and n are ASSUMPTIONS.
//!
//! Photons are traced once per (t_epi, μs′) grid node with a small in-flight
//! absorption `MUA0`; each detected photon stores its path length per layer.
//! The reflectance for any absorption is then the exact re-weighting
//! `Σ w·exp(-Σ (μa_i − MUA0_i)·L_i)` (requires μa_i ≥ MUA0_i). Between grid
//! nodes ln R is interpolated quadratically in ln μs′ (3 nearest nodes) and
//! linearly in t_epi; the interpolation error and the MC noise are measured
//! in `tests/mc_skin.rs`.
//!
//! Detectors are 0.2 mm wide rings centred on the meter's separations, which
//! is the finite size of a real fibre/photodiode (the firmware assumes points).

use crate::mc::{simulate_parallel, Layer, Medium, Options};
use std::io::{Read, Write};
use tcb_core::hw::{LED_FWHM_NM, LED_NM, N_DET, RHO_MM};
use tcb_core::spectra::*;

pub const N_TISSUE: f64 = 1.4;
/// Anisotropy of the white reference cap (the cap is the same object whatever the skin variant).
pub const G: f64 = 0.8;

/// Structural assumptions of the skin model. `NOMINAL` is the model the
/// firmware's lookup table is built from; `ALTERED` is a deliberately
/// different skin used to test the lookup table out of its own structure.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SkinParams {
    pub g: f64,
    pub t_dermis_mm: f64,
    pub fat_scatter_ratio: f64,
    pub fat_mua_mm: f64,
    pub fat_blood: f64,
}

pub const NOMINAL: SkinParams = SkinParams { g: 0.8, t_dermis_mm: 1.2, fat_scatter_ratio: 0.4, fat_mua_mm: 0.01, fat_blood: 0.005 };
pub const ALTERED: SkinParams = SkinParams { g: 0.85, t_dermis_mm: 0.9, fat_scatter_ratio: 0.5, fat_mua_mm: 0.02, fat_blood: 0.01 };
pub const T_DERMIS_MM: f64 = NOMINAL.t_dermis_mm;
pub const FAT_SCATTER_RATIO: f64 = NOMINAL.fat_scatter_ratio;
pub const FAT_MUA_MM: f64 = NOMINAL.fat_mua_mm;
pub const FAT_BLOOD: f64 = NOMINAL.fat_blood;
/// In-flight absorption per layer (lower bound of every μa the library is asked for).
pub const MUA0: [f64; 3] = [0.02, 0.02, 0.01];
pub const R_MAX_MM: f64 = 10.0;
pub const DET_HALF_WIDTH_MM: f64 = 0.1;

pub const T_NODES: [f64; 3] = [0.04, 0.07, 0.10];
pub const S_MIN: f64 = 0.9;
pub const S_MAX: f64 = 7.5;
pub const N_S: usize = 8;

/// Reference cap: homogeneous, semi-infinite, the firmware's REF_MUA / REF_MUSP.
pub const REF_MUA: f64 = tcb_core::optics::REF_MUA as f64;
pub const REF_MUSP: f64 = tcb_core::optics::REF_MUSP as f64;

pub fn s_nodes() -> [f64; N_S] {
    core::array::from_fn(|i| S_MIN * (S_MAX / S_MIN).powf(i as f64 / (N_S - 1) as f64))
}

pub fn detectors() -> Vec<(f64, f64)> {
    RHO_MM.iter().map(|&r| (r as f64 - DET_HALF_WIDTH_MM, r as f64 + DET_HALF_WIDTH_MM)).collect()
}

pub fn det_area(det: usize) -> f64 {
    let (lo, hi) = detectors()[det];
    std::f64::consts::PI * (hi * hi - lo * lo)
}

pub fn skin_medium(t_epi: f64, musp: f64) -> Medium {
    skin_medium_with(&NOMINAL, t_epi, musp)
}

pub fn skin_medium_with(p: &SkinParams, t_epi: f64, musp: f64) -> Medium {
    let g = p.g;
    let mus = musp / (1.0 - g);
    Medium {
        n_above: 1.0,
        n_below: 1.0,
        layers: vec![
            Layer { n: N_TISSUE, mua: MUA0[0], mus, g, d: t_epi },
            Layer { n: N_TISSUE, mua: MUA0[1], mus, g, d: p.t_dermis_mm },
            Layer { n: N_TISSUE, mua: MUA0[2], mus: p.fat_scatter_ratio * mus, g, d: f64::INFINITY },
        ],
    }
}

/// Detected photons of one grid node and one detector, structure-of-arrays.
#[derive(Clone, Default)]
pub struct DetTable {
    pub w: Vec<f32>,
    pub l: [Vec<f32>; 3],
}

impl DetTable {
    /// Σ w·exp(-Σ Δμa·L).
    pub fn sum(&self, mua: [f64; 3]) -> f64 {
        self.sums(mua).0
    }

    /// (Σ x, Σ x²) with x = w·exp(-Σ Δμa·L): the second sum gives the MC standard error.
    pub fn sums(&self, mua: [f64; 3]) -> (f64, f64) {
        let d = [(mua[0] - MUA0[0]) as f32, (mua[1] - MUA0[1]) as f32, (mua[2] - MUA0[2]) as f32];
        assert!(d.iter().all(|&v| v >= -1e-6), "absorption below the library's in-flight value: {mua:?}");
        let (mut acc, mut acc2) = (0.0f64, 0.0f64);
        for i in 0..self.w.len() {
            let x = (self.w[i] * (-(d[0] * self.l[0][i] + d[1] * self.l[1][i] + d[2] * self.l[2][i])).exp()) as f64;
            acc += x;
            acc2 += x * x;
        }
        (acc, acc2)
    }
}

#[derive(Clone)]
pub struct NodeTable {
    pub t_epi: f64,
    pub musp: f64,
    pub n_photons: u64,
    pub det: [DetTable; N_DET],
}

impl NodeTable {
    pub fn build(t_epi: f64, musp: f64, n_photons: u64, seed: u64) -> Self {
        Self::build_with_rmax(t_epi, musp, n_photons, seed, R_MAX_MM)
    }

    pub fn build_with_rmax(t_epi: f64, musp: f64, n_photons: u64, seed: u64, r_max: f64) -> Self {
        Self::build_full(&NOMINAL, t_epi, musp, n_photons, seed, r_max)
    }

    pub fn build_full(p: &SkinParams, t_epi: f64, musp: f64, n_photons: u64, seed: u64, r_max: f64) -> Self {
        let opt = Options { r_max, detectors: detectors(), ..Options::default() };
        let t = simulate_parallel(&skin_medium_with(p, t_epi, musp), &opt, n_photons, seed);
        let mut det: [DetTable; N_DET] = Default::default();
        for p in &t.detected {
            let d = &mut det[p.det as usize];
            d.w.push(p.w);
            for k in 0..3 {
                d.l[k].push(p.path[k]);
            }
        }
        NodeTable { t_epi, musp, n_photons, det }
    }

    /// Reflectance per mm² at detector `det` for layer absorptions `mua` (mm⁻¹).
    pub fn reflectance(&self, det: usize, mua: [f64; 3]) -> f64 {
        self.det[det].sum(mua) / (self.n_photons as f64 * det_area(det))
    }

    /// Reflectance and its Monte Carlo standard error (photons are independent;
    /// undetected photons contribute 0).
    pub fn reflectance_se(&self, det: usize, mua: [f64; 3]) -> (f64, f64) {
        let n = self.n_photons as f64;
        let (s1, s2) = self.det[det].sums(mua);
        let mean = s1 / n;
        let var = (s2 / n - mean * mean).max(0.0);
        let a = det_area(det);
        (mean / a, (var / n).sqrt() / a)
    }
}

pub struct SkinLibrary {
    pub params: SkinParams,
    pub seed: u64,
    pub photons_per_node: u64,
    /// index = it * N_S + is
    pub nodes: Vec<NodeTable>,
    /// Reference-cap reflectance per detector (MC).
    pub reference: [f64; N_DET],
}

/// v1 files carry no structure/seed (they are NOMINAL, `SEED_A`); v2 files do.
const MAGIC_V1: &[u8; 8] = b"TCBMC001";
const MAGIC: &[u8; 8] = b"TCBMC002";

impl SkinLibrary {
    pub fn build(photons_per_node: u64, seed: u64, progress: bool) -> Self {
        Self::build_with(&NOMINAL, photons_per_node, seed, progress)
    }

    pub fn build_with(params: &SkinParams, photons_per_node: u64, seed: u64, progress: bool) -> Self {
        let s = s_nodes();
        let mut nodes = Vec::new();
        for (it, &t) in T_NODES.iter().enumerate() {
            for (is, &sv) in s.iter().enumerate() {
                if progress {
                    eprint!("\r  MC skin library: node {}/{}", it * N_S + is + 1, T_NODES.len() * N_S);
                }
                nodes.push(NodeTable::build_full(params, t, sv, photons_per_node, seed + (it * N_S + is) as u64, R_MAX_MM));
            }
        }
        if progress {
            eprintln!();
        }
        // Reference cap: absorption is the real one in flight, nothing to re-weight.
        let ref_medium = Medium {
            n_above: 1.0,
            n_below: 1.0,
            layers: vec![Layer { n: N_TISSUE, mua: REF_MUA, mus: REF_MUSP / (1.0 - G), g: G, d: f64::INFINITY }],
        };
        let opt = Options { r_max: R_MAX_MM * 3.0, detectors: detectors(), ..Options::default() };
        let t = simulate_parallel(&ref_medium, &opt, photons_per_node, seed + 999);
        let mut reference = [0.0; N_DET];
        for p in &t.detected {
            reference[p.det as usize] += p.w as f64;
        }
        for d in 0..N_DET {
            reference[d] /= t.n_photons as f64 * det_area(d);
        }
        SkinLibrary { params: *params, seed, photons_per_node, nodes, reference }
    }

    pub fn node(&self, it: usize, is: usize) -> &NodeTable {
        &self.nodes[it * N_S + is]
    }

    /// Reflectance (mm⁻²) for epidermal thickness `t_epi`, μs′ `musp` (epidermis and
    /// dermis) and layer absorptions `mua`: ln R quadratic in ln μs′, linear in t_epi.
    pub fn reflectance(&self, det: usize, t_epi: f64, musp: f64, mua: [f64; 3]) -> f64 {
        let s = s_nodes();
        let ls_nodes: [f64; N_S] = core::array::from_fn(|i| s[i].ln());
        let t = t_epi.clamp(T_NODES[0], T_NODES[T_NODES.len() - 1]);
        let ls = musp.clamp(S_MIN, S_MAX).ln();
        let it = (0..T_NODES.len() - 1).find(|&i| t <= T_NODES[i + 1]).unwrap();
        let ft = (t - T_NODES[it]) / (T_NODES[it + 1] - T_NODES[it]);
        let j = quad_window(&ls_nodes, ls);
        let at_t = |a: usize| {
            let ys: [f64; 3] = core::array::from_fn(|k| self.node(a, j + k).reflectance(det, mua).max(1e-300).ln());
            lagrange3([ls_nodes[j], ls_nodes[j + 1], ls_nodes[j + 2]], ys, ls)
        };
        ((1.0 - ft) * at_t(it) + ft * at_t(it + 1)).exp()
    }

    // ------------------------------------------------------------ caching --

    pub fn save(&self, path: &std::path::Path) -> std::io::Result<()> {
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir)?;
        }
        let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
        f.write_all(MAGIC)?;
        let p = &self.params;
        for v in [p.g, p.t_dermis_mm, p.fat_scatter_ratio, p.fat_mua_mm, p.fat_blood] {
            f.write_all(&v.to_le_bytes())?;
        }
        f.write_all(&self.seed.to_le_bytes())?;
        f.write_all(&self.photons_per_node.to_le_bytes())?;
        for r in self.reference {
            f.write_all(&r.to_le_bytes())?;
        }
        f.write_all(&(self.nodes.len() as u64).to_le_bytes())?;
        for n in &self.nodes {
            f.write_all(&n.t_epi.to_le_bytes())?;
            f.write_all(&n.musp.to_le_bytes())?;
            for d in &n.det {
                f.write_all(&(d.w.len() as u64).to_le_bytes())?;
                for v in d.w.iter().chain(d.l[0].iter()).chain(d.l[1].iter()).chain(d.l[2].iter()) {
                    f.write_all(&v.to_le_bytes())?;
                }
            }
        }
        f.flush()
    }

    pub fn load(path: &std::path::Path) -> std::io::Result<Self> {
        let mut b = Vec::new();
        std::fs::File::open(path)?.read_to_end(&mut b)?;
        let bad = || std::io::Error::new(std::io::ErrorKind::InvalidData, "corrupt MC library");
        if b.len() < 8 || (&b[..8] != MAGIC && &b[..8] != MAGIC_V1) {
            return Err(bad());
        }
        let v2 = &b[..8] == MAGIC;
        let mut o = 8;
        let u64_ = |o: &mut usize| -> std::io::Result<u64> {
            let v = b.get(*o..*o + 8).ok_or_else(bad)?;
            *o += 8;
            Ok(u64::from_le_bytes(v.try_into().unwrap()))
        };
        let (params, seed) = if v2 {
            let mut v = [0.0f64; 5];
            for x in v.iter_mut() {
                *x = f64::from_bits(u64_(&mut o)?);
            }
            let p = SkinParams { g: v[0], t_dermis_mm: v[1], fat_scatter_ratio: v[2], fat_mua_mm: v[3], fat_blood: v[4] };
            (p, u64_(&mut o)?)
        } else {
            (NOMINAL, SEED_A)
        };
        let photons_per_node = u64_(&mut o)?;
        let mut reference = [0.0; N_DET];
        for r in reference.iter_mut() {
            *r = f64::from_bits(u64_(&mut o)?);
        }
        let n_nodes = u64_(&mut o)? as usize;
        let mut nodes = Vec::with_capacity(n_nodes);
        for _ in 0..n_nodes {
            let t_epi = f64::from_bits(u64_(&mut o)?);
            let musp = f64::from_bits(u64_(&mut o)?);
            let mut det: [DetTable; N_DET] = Default::default();
            for d in det.iter_mut() {
                let n = u64_(&mut o)? as usize;
                let take = |o: &mut usize| -> std::io::Result<Vec<f32>> {
                    let s = b.get(*o..*o + 4 * n).ok_or_else(bad)?;
                    *o += 4 * n;
                    Ok(s.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap())).collect())
                };
                d.w = take(&mut o)?;
                d.l = [take(&mut o)?, take(&mut o)?, take(&mut o)?];
            }
            nodes.push(NodeTable { t_epi, musp, n_photons: photons_per_node, det });
        }
        if nodes.len() != T_NODES.len() * N_S {
            return Err(bad());
        }
        Ok(SkinLibrary { params, seed, photons_per_node, nodes, reference })
    }

    /// Load the NOMINAL, `SEED_A` library from `path` if present, else build and save there.
    pub fn load_or_build(path: &std::path::Path, photons_per_node: u64) -> Self {
        Self::load_or_build_with(path, &NOMINAL, SEED_A, photons_per_node)
    }

    /// Load from `path` if it holds exactly this structure, seed and photon count; else build and save there.
    pub fn load_or_build_with(path: &std::path::Path, params: &SkinParams, seed: u64, photons_per_node: u64) -> Self {
        if let Ok(lib) = Self::load(path) {
            if lib.photons_per_node == photons_per_node && lib.params == *params && lib.seed == seed {
                return lib;
            }
        }
        eprintln!("building MC skin library ({} nodes x {photons_per_node} photons, {params:?}, seed {seed}) -> {}", T_NODES.len() * N_S, path.display());
        let lib = Self::build_with(params, photons_per_node, seed, true);
        if let Err(e) = lib.save(path) {
            eprintln!("warning: could not cache MC library: {e}");
        }
        lib
    }
}

/// First index of the 3 consecutive nodes whose centre is closest to `x`.
pub fn quad_window(nodes: &[f64], x: f64) -> usize {
    let n = nodes.len();
    let mut best = 0;
    for j in 0..=n - 3 {
        if (nodes[j + 1] - x).abs() < (nodes[best + 1] - x).abs() {
            best = j;
        }
    }
    best
}

/// Quadratic Lagrange interpolation through three points.
pub fn lagrange3(x: [f64; 3], y: [f64; 3], v: f64) -> f64 {
    let l0 = (v - x[1]) * (v - x[2]) / ((x[0] - x[1]) * (x[0] - x[2]));
    let l1 = (v - x[0]) * (v - x[2]) / ((x[1] - x[0]) * (x[1] - x[2]));
    let l2 = (v - x[0]) * (v - x[1]) / ((x[2] - x[0]) * (x[2] - x[1]));
    l0 * y[0] + l1 * y[1] + l2 * y[2]
}

/// Default cache location and size.
pub const DEFAULT_LIBRARY: &str = "target/mc-cache/skin-v1-2M.bin";
pub const DEFAULT_PHOTONS: u64 = 2_000_000;

/// Seed of the library the firmware lookup table is built from ("mc").
pub const SEED_A: u64 = 20_261_213;
/// Independent seed, same structure ("mc-b"): grades the lookup table on photons it never saw.
pub const SEED_B: u64 = 77_000_001;
/// Seed of the altered-structure library ("mc-alt").
pub const SEED_ALT: u64 = 91_000_001;

/// The MC truth libraries by name: (structure, seed, cache file).
pub fn library_spec(name: &str) -> Option<(SkinParams, u64, &'static str)> {
    match name {
        "mc" | "monte-carlo" => Some((NOMINAL, SEED_A, DEFAULT_LIBRARY)),
        "mc-b" => Some((NOMINAL, SEED_B, "target/mc-cache/skin-nominal-seedB-2M.bin")),
        "mc-alt" => Some((ALTERED, SEED_ALT, "target/mc-cache/skin-altered-2M.bin")),
        _ => None,
    }
}

pub fn load_library(name: &str) -> Option<SkinLibrary> {
    let (p, seed, path) = library_spec(name)?;
    Some(SkinLibrary::load_or_build_with(std::path::Path::new(path), &p, seed, DEFAULT_PHOTONS))
}

/// Layer absorptions (mm⁻¹) of a subject at wavelength `nm`.
pub fn layer_mua(s: &crate::tissue::Subject, nm: f32) -> [f64; 3] {
    layer_mua_with(&NOMINAL, s, nm)
}

pub fn layer_mua_with(p: &SkinParams, s: &crate::tissue::Subject, nm: f32) -> [f64; 3] {
    let base = mua_skin_baseline(nm) as f64;
    let blood = mua_blood(nm, s.s_o2) as f64;
    let bili = mua_bili(nm, s.tissue_bili_um()) as f64;
    let f_mel = s.f_mel as f64;
    let fb = s.f_blood as f64;
    [
        f_mel * mua_melanosome(nm) as f64 + (1.0 - f_mel) * base,
        fb * blood + (1.0 - fb) * base + bili,
        p.fat_mua_mm + p.fat_blood * blood + bili,
    ]
}

/// LED-spectrum-weighted MC reflectance of a subject (2 nm steps over ±3σ).
pub fn subject_reflectance(lib: &SkinLibrary, s: &crate::tissue::Subject, led: usize, det: usize) -> f64 {
    let c = LED_NM[led];
    let sigma = LED_FWHM_NM[led] / 2.3548;
    let (mut num, mut den) = (0.0f64, 0.0f64);
    let mut nm = c - 3.0 * sigma;
    while nm <= c + 3.0 * sigma {
        let w = (-0.5 * ((nm - c) / sigma).powi(2)).exp() as f64;
        let musp = (s.a_scat * (nm / 500.0).powf(-s.b_scat)) as f64;
        num += w * lib.reflectance(det, s.t_epi_mm as f64, musp, layer_mua_with(&lib.params, s, nm));
        den += w;
        nm += 2.0;
    }
    num / den
}
