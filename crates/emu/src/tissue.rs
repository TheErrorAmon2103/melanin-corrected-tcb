//! "Truth" optics of the simulated newborn, used by the emulated AFE.
//!
//! Shares spectra with the firmware, but deliberately adds effects the
//! firmware model does NOT know about, so the test is not a pure
//! self-consistency check:
//!
//! * LED spectral bandwidth (integrated over a Gaussian spectrum);
//! * epidermal thickness and melanin varied independently (firmware fits only their product);
//! * detector-dependent epidermal path factor (photons reaching the near
//!   detector cross the epidermis more obliquely) – firmware assumes 1;
//! * scattering power `b` varies (firmware assumes 1.4);
//! * tissue/serum bilirubin partition varies between babies, so skin bilirubin
//!   is only an imperfect proxy for serum bilirubin (sets an accuracy floor for
//!   *every* algorithm).
//!
//! All parameter ranges are ASSUMPTIONS chosen to be plausible, not measured
//! neonatal data. It is still the same diffusion-model family, so it cannot
//! reveal errors of the diffusion model itself (a Monte Carlo truth model is
//! the planned next step).

use tcb_core::hw::{LED_FWHM_NM, LED_NM, RHO_MM};
use tcb_core::optics::{farrell, musp, REF_MUA, REF_MUSP};
use tcb_core::spectra::*;

/// µmol/L per mg/dL of bilirubin.
pub const UMOL_PER_MGDL: f32 = 17.1;

#[derive(Clone, Copy, Debug)]
pub struct Subject {
    /// Melanosome volume fraction in the epidermis (Jacques: light 0.013–0.063,
    /// moderately pigmented 0.11–0.16, darkly pigmented 0.18–0.43).
    pub f_mel: f32,
    pub t_epi_mm: f32,
    pub f_blood: f32,
    pub s_o2: f32,
    /// Ground truth: total serum bilirubin, mg/dL.
    pub tsb_mg_dl: f32,
    /// Tissue bilirubin = k · serum bilirubin (ASSUMED range 0.09–0.15).
    pub k_partition: f32,
    pub a_scat: f32,
    pub b_scat: f32,
    /// Epidermal path factor per detector (near, far).
    pub path: [f32; 2],
}

impl Default for Subject {
    fn default() -> Self {
        Subject {
            f_mel: 0.03,
            t_epi_mm: 0.06,
            f_blood: 0.02,
            s_o2: 0.8,
            tsb_mg_dl: 12.0,
            k_partition: 0.12,
            a_scat: 3.5,
            b_scat: 1.4,
            path: [1.3, 1.1],
        }
    }
}

impl Subject {
    pub fn tissue_bili_um(&self) -> f32 {
        self.k_partition * self.tsb_mg_dl * UMOL_PER_MGDL
    }

    fn reflectance_mono(&self, nm: f32, det: usize) -> f64 {
        let mua_epi = self.f_mel * mua_melanosome(nm) + (1.0 - self.f_mel) * mua_skin_baseline(nm);
        let od_epi = self.path[det] * mua_epi * self.t_epi_mm;
        let mua_d = self.f_blood * mua_blood(nm, self.s_o2)
            + (1.0 - self.f_blood) * mua_skin_baseline(nm)
            + mua_bili(nm, self.tissue_bili_um());
        let r = farrell(RHO_MM[det], mua_d, musp(self.a_scat, self.b_scat, nm));
        (-2.0 * od_epi as f64).exp() * r as f64
    }

    /// Reflectance seen through LED `led` at detector `det` (LED-spectrum weighted), mm⁻².
    pub fn reflectance(&self, led: usize, det: usize) -> f64 {
        led_average(led, |nm| self.reflectance_mono(nm, det))
    }
}

/// Which optics model the emulated AFE uses as ground truth.
#[derive(Clone)]
pub enum Truth {
    /// Diffusion-theory two-layer model below (same family as the firmware's
    /// model, plus the deliberate nuisances listed in the module docs).
    Diffusion,
    /// Three-layer Monte Carlo skin ([`crate::mc_skin`]). The path factors
    /// in [`Subject::path`] are ignored: the geometry is simulated directly.
    MonteCarlo(std::sync::Arc<crate::mc_skin::SkinLibrary>),
}

impl Truth {
    pub fn name(&self) -> String {
        match self {
            Truth::Diffusion => "diffusion".into(),
            Truth::MonteCarlo(lib) => {
                let structure = if lib.params == crate::mc_skin::NOMINAL { "nominal" } else { "altered" };
                format!("monte-carlo ({structure} skin, seed {})", lib.seed)
            }
        }
    }

    /// Skin reflectance through LED `led` at detector `det`, mm⁻².
    pub fn skin(&self, s: &Subject, led: usize, det: usize) -> f64 {
        match self {
            Truth::Diffusion => s.reflectance(led, det),
            Truth::MonteCarlo(lib) => crate::mc_skin::subject_reflectance(lib, s, led, det),
        }
    }

    /// Reference-cap reflectance at detector `det`, mm⁻².
    pub fn reference(&self, det: usize) -> f64 {
        match self {
            Truth::Diffusion => reference_truth(det),
            Truth::MonteCarlo(lib) => lib.reference[det],
        }
    }
}

/// Reference-cap reflectance (spectrally flat, so bandwidth has no effect).
pub fn reference_truth(det: usize) -> f64 {
    farrell(RHO_MM[det], REF_MUA, REF_MUSP) as f64
}

fn led_average(led: usize, f: impl Fn(f32) -> f64) -> f64 {
    let c = LED_NM[led];
    let sigma = LED_FWHM_NM[led] / 2.3548;
    let (mut num, mut den) = (0.0f64, 0.0f64);
    let mut nm = c - 3.0 * sigma;
    while nm <= c + 3.0 * sigma {
        let w = (-0.5 * ((nm - c) / sigma).powi(2)).exp() as f64;
        num += w * f(nm);
        den += w;
        nm += 1.0;
    }
    num / den
}
