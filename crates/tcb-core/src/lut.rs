//! Monte Carlo lookup-table forward model (algorithm D).
//!
//! The table holds ln R(ρ) of the three-layer Monte Carlo skin (see
//! `tcb_emu::mc_skin`) for each detector over
//!
//! | axis | quantity                                   | spacing                    | interpolation |
//! |------|--------------------------------------------|----------------------------|---------------|
//! | t    | epidermal thickness, mm                    | the library's 3 nodes      | linear        |
//! | s    | μs′ of epidermis and dermis, mm⁻¹          | uniform in ln μs′          | Catmull–Rom   |
//! | e    | epidermal optical depth OD = μa_epi · t    | uniform in ln(OD + E_OFF)  | Catmull–Rom   |
//! | d    | dermal μa, mm⁻¹                            | uniform in ln μa           | Catmull–Rom   |
//! | f    | fat (subcutis) μa, mm⁻¹                    | uniform in ln μa           | linear        |
//!
//! Catmull–Rom (blended quadratics, C¹) keeps the fit's finite-difference
//! Jacobian free of jumps; the e axis is denser near OD = 0 (light skin).
//!
//! ASSUMPTIONS baked into the use of the table (measured in `tests/mc_lut.rs`):
//! * the fat layer's absorption is `FAT_MUA_MM + FAT_BLOOD · μa_blood + bilirubin`;
//! * dermal thickness, anisotropy, refractive index and fat scattering are
//!   those of the nominal MC skin;
//! * ln R is linear in t between the 0.04 / 0.07 / 0.10 mm nodes.
//!
//! The table is produced on the host by `make lut` (example `build_lut`) and
//! compiled into the firmware with `include_bytes!`. On a real meter it would
//! sit in flash.
//!
//! File layout (little-endian): magic `TCBLUT02`; u32 n_t, n_s, n_e, n_d, n_f;
//! f32 (start, step) for the t, s, e, d, f axes (in their interpolation
//! coordinates); f32 E_OFF; f32 reference-cap R per detector (MC, mm⁻²);
//! f32 scale; then i16 ln R · scale at index
//! `(((((det · n_t + t) · n_s + s) · n_e + e) · n_d + d) · n_f + f)`.

use crate::hw::N_DET;
use crate::m;

pub const MAGIC: &[u8; 8] = b"TCBLUT02";
pub const N_AXES: usize = 5;
pub const HEADER_BYTES: usize = 8 + 4 * N_AXES + 8 * N_AXES + 4 + 4 * N_DET + 4;

/// Fat absorption the firmware assumes: baseline + this fraction of whole blood.
pub const FAT_MUA_MM: f32 = 0.01;
pub const FAT_BLOOD: f32 = 0.005;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Axis {
    pub start: f32,
    pub step: f32,
    pub n: usize,
}

impl Axis {
    /// Fractional index, clamped to the table.
    fn coord(&self, v: f32) -> f32 {
        let u = (v - self.start) / self.step;
        let hi = (self.n - 1) as f32;
        if u < 0.0 {
            0.0
        } else if u > hi {
            hi
        } else {
            u
        }
    }

    /// Cell index and fraction for linear interpolation.
    fn cell(&self, v: f32) -> (usize, f32) {
        let u = self.coord(v);
        let mut i = u as usize;
        if i > self.n - 2 {
            i = self.n - 2;
        }
        (i, u - i as f32)
    }

    /// Is `v` inside the table (not clamped)? Outside, the interpolant is flat.
    fn inside(&self, v: f32) -> bool {
        let u = (v - self.start) / self.step;
        u >= 0.0 && u <= (self.n - 1) as f32
    }

    pub fn node(&self, i: usize) -> f32 {
        self.start + self.step * i as f32
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Lut<'a> {
    data: &'a [u8],
    /// epidermal thickness axis, mm
    pub t: Axis,
    /// ln μs′ axis
    pub s: Axis,
    /// ln(OD_epi + e_off) axis
    pub e: Axis,
    pub e_off: f32,
    /// ln μa dermis axis
    pub d: Axis,
    /// ln μa fat axis
    pub f: Axis,
    /// MC reflectance of the reference cap per detector, mm⁻²
    pub reference: [f32; N_DET],
    scale: f32,
}

fn rd_u32(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])
}

fn rd_f32(b: &[u8], o: usize) -> f32 {
    f32::from_bits(rd_u32(b, o))
}

impl<'a> Lut<'a> {
    pub fn parse(b: &'a [u8]) -> Option<Self> {
        if b.len() < HEADER_BYTES || &b[..8] != MAGIC {
            return None;
        }
        let n: [usize; N_AXES] = core::array::from_fn(|i| rd_u32(b, 8 + 4 * i) as usize);
        if n.iter().any(|&k| k < 2) {
            return None;
        }
        let o = 8 + 4 * N_AXES;
        let ax = |i: usize| Axis { start: rd_f32(b, o + 8 * i), step: rd_f32(b, o + 4 + 8 * i), n: n[i] };
        let o = o + 8 * N_AXES;
        let e_off = rd_f32(b, o);
        let reference = core::array::from_fn(|d| rd_f32(b, o + 4 + 4 * d));
        let scale = rd_f32(b, o + 4 + 4 * N_DET);
        let lut = Lut { data: &b[HEADER_BYTES..], t: ax(0), s: ax(1), e: ax(2), e_off, d: ax(3), f: ax(4), reference, scale };
        if lut.data.len() != 2 * N_DET * n.iter().product::<usize>() {
            return None;
        }
        Some(lut)
    }

    /// Stored ln R at a grid node.
    pub fn node_ln_r(&self, det: usize, it: usize, is: usize, ie: usize, id: usize, jf: usize) -> f32 {
        let k = ((((det * self.t.n + it) * self.s.n + is) * self.e.n + ie) * self.d.n + id) * self.f.n + jf;
        i16::from_le_bytes([self.data[2 * k], self.data[2 * k + 1]]) as f32 / self.scale
    }

    /// ln R (mm⁻²) at detector `det` for epidermal thickness `t_epi` (mm),
    /// reduced scattering `musp`, epidermal optical depth `od_epi` and
    /// dermal / fat absorption (mm⁻¹).
    pub fn ln_r(&self, det: usize, t_epi: f32, musp: f32, od_epi: f32, mua_d: f32, mua_f: f32) -> f32 {
        let tiny = 1e-6;
        self.ln_r_at(det, &self.point(t_epi, m::ln(if musp > tiny { musp } else { tiny }), od_epi, mua_d, mua_f))
    }

    /// Interpolation weights for one optical state (shared by both detectors).
    /// `ln_musp` is passed as a logarithm so the fit can supply it without a log call.
    pub fn point(&self, t_epi: f32, ln_musp: f32, od_epi: f32, mua_d: f32, mua_f: f32) -> Point {
        let tiny = 1e-6;
        let e = Taps::catmull_rom(self.e.n, self.e.cell(m::ln(if od_epi > 0.0 { od_epi } else { 0.0 } + self.e_off)));
        let d = Taps::catmull_rom(self.d.n, self.d.cell(m::ln(if mua_d > tiny { mua_d } else { tiny })));
        let f = Taps::linear(self.f.cell(m::ln(if mua_f > tiny { mua_f } else { tiny })));
        // Combined (e, d, f) weights: computed once, used for every (det, t, s) row.
        let mut w = [0i32; 32];
        let mut off = [0u16; 32];
        let mut n = 0;
        for c in 0..e.n {
            for dd in 0..d.n {
                let wed = (e.w[c] as i64 * d.w[dd] as i64) >> Q;
                for ff in 0..2 {
                    w[n] = ((wed * f.w[ff] as i64) >> Q) as i32;
                    off[n] = (((e.first + c) * self.d.n + d.first + dd) * self.f.n + f.first + ff) as u16;
                    n += 1;
                }
            }
        }
        Point { t: Taps::linear(self.t.cell(t_epi)), s: Taps::catmull_rom(self.s.n, self.s.cell(ln_musp)), w, off, n }
    }

    /// ln R at detector `det` for the state `p`.
    ///
    /// Weights are Q24 fixed point and the 2·4·(4·4·2) = 256-node tensor
    /// product is accumulated in integers, every product being i32 × i32 → i64
    /// (two instructions on RV32IM; the MCU has no FPU). The result is smooth
    /// to ~1e-5 in ln R, well below what the fit's finite differences resolve.
    pub fn ln_r_at(&self, det: usize, p: &Point) -> f32 {
        let block = self.e.n * self.d.n * self.f.n;
        let mut acc_t: i64 = 0;
        for a in 0..p.t.n {
            let mut acc_s: i64 = 0;
            for b in 0..p.s.n {
                let base = ((det * self.t.n + p.t.first + a) * self.s.n + p.s.first + b) * block;
                let rows = &self.data[2 * base..2 * (base + block)];
                let mut acc: i64 = 0; // table · 2^24
                for k in 0..p.n {
                    let o = 2 * p.off[k] as usize;
                    let v = i16::from_le_bytes([rows[o], rows[o + 1]]) as i32;
                    acc += v as i64 * p.w[k] as i64;
                }
                acc_s += p.s.w[b] as i64 * (acc >> 12) as i32 as i64; // table · 2^36
            }
            acc_t += p.t.w[a] as i64 * (acc_s >> Q) as i32 as i64; // table · 2^36
        }
        // acc_t = ln R · scale · 2^36
        (acc_t >> Q) as f32 * (1.0 / (4096.0 * self.scale))
    }
}

impl<'a> Lut<'a> {
    /// Interpolation weights and their derivatives for one optical state
    /// (algorithm D's analytic Jacobian). Inputs as for [`Lut::point`], plus
    /// the axis coordinates they map to are returned so the caller can chain.
    pub fn point_grad(&self, t_epi: f32, ln_musp: f32, od_epi: f32, mua_d: f32, mua_f: f32) -> PointGrad {
        let tiny = 1e-6;
        let ce = m::ln(if od_epi > 0.0 { od_epi } else { 0.0 } + self.e_off);
        let cd = m::ln(if mua_d > tiny { mua_d } else { tiny });
        let cf = m::ln(if mua_f > tiny { mua_f } else { tiny });
        let (e, de) = Taps::catmull_rom_grad(self.e.n, self.e.cell(ce), self.e.inside(ce) && od_epi > 0.0);
        let (d, dd) = Taps::catmull_rom_grad(self.d.n, self.d.cell(cd), self.d.inside(cd) && mua_d > tiny);
        let (f, df) = Taps::linear_grad(self.f.cell(cf), self.f.inside(cf) && mua_f > tiny);
        let mut w = [[0i32; 32]; 4];
        let mut off = [0u16; 32];
        let mut n = 0;
        for c in 0..e.n {
            for k in 0..d.n {
                let (we, wd) = (e.w[c] as i64, d.w[k] as i64);
                let (ge, gd) = (de[c] as i64, dd[k] as i64);
                for ff in 0..2 {
                    let wf = f.w[ff] as i64;
                    w[0][n] = ((((we * wd) >> Q) * wf) >> Q) as i32;
                    w[1][n] = ((((ge * wd) >> Q) * wf) >> Q) as i32;
                    w[2][n] = ((((we * gd) >> Q) * wf) >> Q) as i32;
                    w[3][n] = ((((we * wd) >> Q) * df[ff] as i64) >> Q) as i32;
                    off[n] = (((e.first + c) * self.d.n + d.first + k) * self.f.n + f.first + ff) as u16;
                    n += 1;
                }
            }
        }
        let (t, dt) = Taps::linear_grad(self.t.cell(t_epi), self.t.inside(t_epi));
        let (s, ds) = Taps::catmull_rom_grad(self.s.n, self.s.cell(ln_musp), self.s.inside(ln_musp));
        PointGrad { t, dt, s, ds, w, off, n }
    }

    /// ln R at detector `det` and its derivatives with respect to the table
    /// inputs: `[ln R, ∂/∂t_epi (per mm), ∂/∂ln μs′, ∂/∂ln(OD + e_off),
    /// ∂/∂ln μa_dermis, ∂/∂ln μa_fat]`. The value is computed exactly as
    /// [`Lut::ln_r_at`] computes it; every table node is read once and
    /// accumulated with the value and the three inner derivative weights.
    pub fn ln_r_grad(&self, det: usize, p: &PointGrad) -> [f32; 6] {
        let block = self.e.n * self.d.n * self.f.n;
        let mut acc_t = [0i64; 6];
        for a in 0..p.t.n {
            let mut acc_s = [0i64; 5]; // value, ∂s, ∂e, ∂d, ∂f
            for b in 0..p.s.n {
                let base = ((det * self.t.n + p.t.first + a) * self.s.n + p.s.first + b) * block;
                let rows = &self.data[2 * base..2 * (base + block)];
                let (mut v, mut ge, mut gd, mut gf) = (0i64, 0i64, 0i64, 0i64);
                for k in 0..p.n {
                    let o = 2 * p.off[k] as usize;
                    let x = i16::from_le_bytes([rows[o], rows[o + 1]]) as i64;
                    v += x * p.w[0][k] as i64;
                    ge += x * p.w[1][k] as i64;
                    gd += x * p.w[2][k] as i64;
                    gf += x * p.w[3][k] as i64;
                }
                let v = (v >> 12) as i32 as i64;
                let (sw, sd) = (p.s.w[b] as i64, p.ds[b] as i64);
                acc_s[0] += sw * v;
                acc_s[1] += sd * v;
                acc_s[2] += sw * (ge >> 12);
                acc_s[3] += sw * (gd >> 12);
                acc_s[4] += sw * (gf >> 12);
            }
            let (tw, td) = (p.t.w[a] as i64, p.dt[a] as i64);
            let s0 = (acc_s[0] >> Q) as i32 as i64;
            acc_t[0] += tw * s0;
            acc_t[1] += td * (acc_s[0] >> Q);
            for j in 1..5 {
                acc_t[j + 1] += tw * (acc_s[j] >> Q);
            }
        }
        let k = 1.0 / (4096.0 * self.scale);
        // Derivatives so far are per unit of fractional table index: divide by the axis steps.
        let steps = [1.0, self.t.step, self.s.step, self.e.step, self.d.step, self.f.step];
        core::array::from_fn(|j| (acc_t[j] >> Q) as f32 * k / steps[j])
    }
}

/// Weights of [`Point`] plus derivative weights, for the analytic Jacobian.
#[derive(Clone, Copy, Debug)]
pub struct PointGrad {
    t: Taps,
    dt: [i32; 4],
    s: Taps,
    ds: [i32; 4],
    /// combined (e, d, f) weights: value, ∂e, ∂d, ∂f
    w: [[i32; 32]; 4],
    off: [u16; 32],
    n: usize,
}

/// Interpolation weights of one optical state: linear in t, Catmull–Rom in s,
/// and the combined (e, d, f) weights with their offsets inside a (t, s) block.
#[derive(Clone, Copy, Debug)]
pub struct Point {
    t: Taps,
    s: Taps,
    w: [i32; 32],
    off: [u16; 32],
    n: usize,
}

/// Fixed-point fraction bits of interpolation weights.
const Q: u32 = 24;

/// Interpolation taps on one axis: weights (Q24) of nodes `first .. first + n`.
#[derive(Clone, Copy, Debug)]
struct Taps {
    first: usize,
    n: usize,
    w: [i32; 4],
}

fn q(x: f32) -> i32 {
    let v = x * (1u32 << Q) as f32;
    (if v >= 0.0 { v + 0.5 } else { v - 0.5 }) as i32
}

impl Taps {
    fn linear((i, t): (usize, f32)) -> Self {
        Taps { first: i, n: 2, w: [q(1.0 - t), q(t), 0, 0] }
    }

    /// Linear weights and their derivatives (d w / d u, zero if `inside` is false).
    fn linear_grad((i, t): (usize, f32), inside: bool) -> (Self, [i32; 4]) {
        let g = if inside { q(1.0) } else { 0 };
        (Taps::linear((i, t)), [-g, g, 0, 0])
    }

    /// [`Taps::catmull_rom`] plus the derivatives of its weights with respect
    /// to the fractional index (zero if `inside` is false: the input was clamped).
    fn catmull_rom_grad(n: usize, cell: (usize, f32), inside: bool) -> (Self, [i32; 4]) {
        let taps = Taps::catmull_rom(n, cell);
        if !inside {
            return (taps, [0; 4]);
        }
        let t = cell.1;
        let t2 = t * t;
        let dw = match (taps.n, cell.0 >= 1) {
            // interior: w = (1-t)·left + t·right, expanded (standard Catmull–Rom)
            (4, _) => [-1.5 * t2 + 2.0 * t - 0.5, 4.5 * t2 - 5.0 * t, -4.5 * t2 + 4.0 * t + 0.5, 1.5 * t2 - t],
            (3, true) => [t - 0.5, -2.0 * t, t + 0.5, 0.0],          // left quadratic only
            (3, false) => [t - 1.5, 2.0 - 2.0 * t, t - 0.5, 0.0],    // right quadratic only
            _ => [-1.0, 1.0, 0.0, 0.0],                             // linear
        };
        (taps, [q(dw[0]), q(dw[1]), q(dw[2]), q(dw[3])])
    }

    /// Catmull–Rom style weights on a uniform grid of `n` nodes, cell `(i, t)`:
    /// the blend `(1−t)·q_left + t·q_right` of the quadratics through nodes
    /// (i−1, i, i+1) and (i, i+1, i+2). C¹, exact at nodes; one-sided at the ends.
    fn catmull_rom(n: usize, (i, t): (usize, f32)) -> Self {
        let t2 = t * t;
        // left quadratic on (i-1, i, i+1), right quadratic on (i, i+1, i+2)
        let l = [-0.5 * t + 0.5 * t2, 1.0 - t2, 0.5 * t + 0.5 * t2];
        let r = [1.0 - 1.5 * t + 0.5 * t2, 2.0 * t - t2, -0.5 * t + 0.5 * t2];
        let has_l = i >= 1;
        let has_r = i + 2 < n;
        match (has_l, has_r) {
            (true, true) => Taps {
                first: i - 1,
                n: 4,
                w: [q((1.0 - t) * l[0]), q((1.0 - t) * l[1] + t * r[0]), q((1.0 - t) * l[2] + t * r[1]), q(t * r[2])],
            },
            (true, false) => Taps { first: i - 1, n: 3, w: [q(l[0]), q(l[1]), q(l[2]), 0] },
            (false, true) => Taps { first: i, n: 3, w: [q(r[0]), q(r[1]), q(r[2]), 0] },
            (false, false) => Taps::linear((i, t)),
        }
    }
}
