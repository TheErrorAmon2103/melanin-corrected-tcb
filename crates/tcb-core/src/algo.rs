//! The three bilirubin algorithms compared by this project.
//!
//! * **A – single-path, two-wavelength.** ΔOD = OD₄₅₀ − OD₅₅₀ at the far
//!   detector. The classic approach: one bilirubin band, one haemoglobin
//!   correction, nothing for melanin.
//! * **B – dual-path, two-wavelength.** Same two wavelengths, but the
//!   near-detector OD is subtracted first to cancel the outer skin layer (the
//!   idea behind dual-optical-path meters).
//! * **C – spectral two-layer fit (this project).** Six wavelengths incl. a
//!   red/NIR melanin anchor, two distances, physical model inversion
//!   ([`crate::fit`]) of a diffusion-theory model.
//! * **D – spectral Monte Carlo fit.** Same measurement and solver, but the
//!   forward model is a lookup table computed from a three-layer Monte Carlo
//!   skin model ([`crate::lut`]), and the epidermal thickness is fitted.
//!
//! All four map their raw index to TSB (mg/dL) with a linear factory
//! calibration stored in NVM. For a fair comparison the calibration is fitted
//! **on light-skinned subjects only**, the way a device would be if its
//! development cohort lacked dark-skinned newborns.

use crate::hw::{N_CH, N_DET};
use crate::m;

/// LED indices used by the two-wavelength algorithms.
pub const LED_BLUE: usize = 0; // 450 nm
pub const LED_GREEN: usize = 3; // 550 nm
pub const DET_NEAR: usize = 0;
pub const DET_FAR: usize = 1;

fn od(r: f32) -> f32 {
    -m::log10(if r > 1e-30 { r } else { 1e-30 })
}

fn ch(led: usize, det: usize) -> usize {
    led * N_DET + det
}

/// Algorithm A needs these channels to be valid (reflectance > 0).
pub fn valid_a(r: &[f32; N_CH]) -> bool {
    r[ch(LED_BLUE, DET_FAR)] > 0.0 && r[ch(LED_GREEN, DET_FAR)] > 0.0
}

/// Algorithm B needs these channels to be valid.
pub fn valid_b(r: &[f32; N_CH]) -> bool {
    valid_a(r) && r[ch(LED_BLUE, DET_NEAR)] > 0.0 && r[ch(LED_GREEN, DET_NEAR)] > 0.0
}

/// Algorithm A raw index.
pub fn index_a(r: &[f32; N_CH]) -> f32 {
    od(r[ch(LED_BLUE, DET_FAR)]) - od(r[ch(LED_GREEN, DET_FAR)])
}

/// Algorithm B raw index.
pub fn index_b(r: &[f32; N_CH]) -> f32 {
    let blue = od(r[ch(LED_BLUE, DET_FAR)]) - od(r[ch(LED_BLUE, DET_NEAR)]);
    let green = od(r[ch(LED_GREEN, DET_FAR)]) - od(r[ch(LED_GREEN, DET_NEAR)]);
    blue - green
}

/// Linear map raw index → TSB (mg/dL).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Linear {
    pub slope: f32,
    pub intercept: f32,
}

impl Linear {
    pub fn apply(&self, x: f32) -> f32 {
        self.slope * x + self.intercept
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Calibration {
    pub a: Linear,
    pub b: Linear,
    pub c: Linear,
    pub d: Linear,
}

impl Calibration {
    /// Decode from NVM words; `None` if the magic is missing.
    pub fn from_nvm(words: &[u32]) -> Option<Self> {
        use crate::hw::nvm::*;
        if words.len() <= W_ICPT_D || words[W_MAGIC] != MAGIC {
            return None;
        }
        let f = |i: usize| f32::from_bits(words[i]);
        Some(Self {
            a: Linear { slope: f(W_SLOPE_A), intercept: f(W_ICPT_A) },
            b: Linear { slope: f(W_SLOPE_B), intercept: f(W_ICPT_B) },
            c: Linear { slope: f(W_SLOPE_C), intercept: f(W_ICPT_C) },
            d: Linear { slope: f(W_SLOPE_D), intercept: f(W_ICPT_D) },
        })
    }

    pub fn to_nvm(&self) -> [u32; crate::hw::map::NVM_WORDS] {
        use crate::hw::nvm::*;
        let mut w = [0u32; crate::hw::map::NVM_WORDS];
        w[W_MAGIC] = MAGIC;
        w[W_VERSION] = 2;
        w[W_SLOPE_A] = self.a.slope.to_bits();
        w[W_ICPT_A] = self.a.intercept.to_bits();
        w[W_SLOPE_B] = self.b.slope.to_bits();
        w[W_ICPT_B] = self.b.intercept.to_bits();
        w[W_SLOPE_C] = self.c.slope.to_bits();
        w[W_ICPT_C] = self.c.intercept.to_bits();
        w[W_SLOPE_D] = self.d.slope.to_bits();
        w[W_ICPT_D] = self.d.intercept.to_bits();
        w
    }
}
