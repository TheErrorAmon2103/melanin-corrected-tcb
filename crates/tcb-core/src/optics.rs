//! Two-layer skin reflectance model used by the firmware.
//!
//! Model: a thin absorbing epidermis (melanin) on top of a semi-infinite
//! scattering dermis (blood, bilirubin). Light crosses the epidermis twice
//! (in and out), so the epidermis multiplies the dermal reflectance by
//! `exp(-2 · OD_epi)`. The dermal spatially resolved reflectance comes from
//! the diffusion-theory dipole model of Farrell, Patterson & Wilson,
//! Med. Phys. 19 (1992) 879.
//!
//! KNOWN LIMITATIONS (also in the README):
//! * diffusion theory is only approximate when μa is not ≪ μs′ (true in the
//!   blue for blood-rich or very jaundiced skin) and for ρ ≲ 1 transport mean free path;
//! * the epidermis is treated as a pure attenuator with a path factor of 1.
//!
//! Units: lengths in mm, μa/μs′ in mm⁻¹, reflectance in mm⁻².

use crate::m;
use crate::spectra::*;

/// Epidermal thickness the firmware assumes (only scales the small baseline term).
pub const T_EPI_ASSUMED_MM: f32 = 0.06;
/// Scattering power the firmware assumes: μs′(λ) = a · (λ/500)^-b.
pub const B_SCAT_ASSUMED: f32 = 1.4;
/// Tissue refractive index.
pub const N_TISSUE: f32 = 1.4;

/// Optical properties of the white reference cap (spectrally flat, ASSUMED values).
pub const REF_MUA: f32 = 0.01;
pub const REF_MUSP: f32 = 1.5;

/// Boundary mismatch factor A from the internal reflection r_id (Groenhuis fit).
fn boundary_a() -> f32 {
    let n = N_TISSUE;
    let r_id = -1.440 / (n * n) + 0.710 / n + 0.668 + 0.0636 * n;
    (1.0 + r_id) / (1.0 - r_id)
}

/// Reduced scattering coefficient, mm⁻¹.
pub fn musp(a_500: f32, b: f32, nm: f32) -> f32 {
    a_500 * m::pow(nm / 500.0, -b)
}

/// Farrell dipole spatially resolved diffuse reflectance R(ρ), mm⁻².
pub fn farrell(rho: f32, mua: f32, musp: f32) -> f32 {
    let mua = if mua < 1e-5 { 1e-5 } else { mua };
    let mut_ = mua + musp;
    let albedo = musp / mut_;
    let z0 = 1.0 / mut_;
    let d = 1.0 / (3.0 * mut_);
    let zb = 2.0 * boundary_a() * d;
    let mueff = m::sqrt(3.0 * mua * mut_);
    let z2 = z0 + 2.0 * zb;
    let r1 = m::sqrt(z0 * z0 + rho * rho);
    let r2 = m::sqrt(z2 * z2 + rho * rho);
    let t1 = z0 * (mueff + 1.0 / r1) * m::exp(-mueff * r1) / (r1 * r1);
    let t2 = z2 * (mueff + 1.0 / r2) * m::exp(-mueff * r2) / (r2 * r2);
    albedo / (4.0 * core::f32::consts::PI) * (t1 + t2)
}

/// Reflectance of the reference cap at separation `rho`.
pub fn reference_reflectance(rho: f32) -> f32 {
    farrell(rho, REF_MUA, REF_MUSP)
}

/// The parameters the firmware fits.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ModelParams {
    /// Melanin optical thickness: melanosome volume fraction × epidermal thickness, mm.
    pub m_mel_mm: f32,
    /// Dermal blood volume fraction.
    pub f_blood: f32,
    /// Dermal oxygen saturation (0..1).
    pub s_o2: f32,
    /// Tissue (extravascular) bilirubin, µmol/L.
    pub c_bili_um: f32,
    /// Reduced scattering at 500 nm, mm⁻¹.
    pub a_scat: f32,
    /// Epidermal path length seen by the NEAR detector relative to the far
    /// one (photons reaching a close detector cross the epidermis more obliquely).
    /// Algorithm C only (1 for D).
    pub near_path: f32,
    /// Epidermal thickness, mm: fitted by algorithm D, fixed at
    /// `T_EPI_ASSUMED_MM` for C (where it only scales the small baseline term).
    pub t_epi_mm: f32,
}

/// Dermal absorption, mm⁻¹.
pub fn mua_dermis(nm: f32, f_blood: f32, s_o2: f32, c_bili_um: f32) -> f32 {
    f_blood * mua_blood(nm, s_o2) + (1.0 - f_blood) * mua_skin_baseline(nm) + mua_bili(nm, c_bili_um)
}

/// Model reflectance at a single wavelength `nm`, separation `rho`.
pub fn model_reflectance(p: &ModelParams, nm: f32, rho: f32) -> f32 {
    let od_epi = p.m_mel_mm * mua_melanosome(nm) + p.t_epi_mm * mua_skin_baseline(nm);
    let mua_d = mua_dermis(nm, p.f_blood, p.s_o2, p.c_bili_um);
    m::exp(-2.0 * od_epi) * farrell(rho, mua_d, musp(p.a_scat, B_SCAT_ASSUMED, nm))
}

/// Chromophore coefficients at one wavelength.
#[derive(Clone, Copy, Debug, Default)]
pub struct Line {
    /// quadrature weight (weights of one band sum to 1)
    pub w: f32,
    pub mel: f32,
    pub base: f32,
    pub hbo2: f32,
    pub hb: f32,
    /// mm⁻¹ per µmol/L
    pub bili: f32,
    /// (λ/500)^-b
    pub scat: f32,
    /// ln of `scat`
    pub ln_scat: f32,
}

impl Line {
    fn at(nm: f32, w: f32) -> Self {
        Line {
            w,
            mel: mua_melanosome(nm),
            base: mua_skin_baseline(nm),
            hbo2: mua_hbo2(nm),
            hb: mua_hb(nm),
            bili: mua_bili(nm, 1.0),
            scat: m::pow(nm / 500.0, -B_SCAT_ASSUMED),
            ln_scat: -B_SCAT_ASSUMED * m::ln(nm / 500.0),
        }
    }
}

pub const MAX_QUAD: usize = 9;

/// One LED's emission spectrum (Gaussian, FWHM from the datasheet) as a
/// small quadrature. The detector sums *reflectance* over the LED
/// spectrum, so the model must average R(λ), not μa(λ): R depends
/// exponentially on μa, and averaging μa first overestimates absorption
/// badly at 450 nm where the LED tail reaches the haemoglobin Soret band.
#[derive(Clone, Copy, Debug)]
pub struct Band {
    pub n: usize,
    pub lines: [Line; MAX_QUAD],
}

/// Quadrature points per LED: more where the spectra are steep (blue), one in the red/NIR.
pub const QUAD_POINTS: [usize; crate::hw::N_LED] = [9, 7, 5, 7, 1, 1];

impl Band {
    /// `n` evenly spaced points over ±3σ, Gaussian-weighted and normalised.
    pub fn new(center_nm: f32, fwhm_nm: f32, n: usize) -> Self {
        let n = if n > MAX_QUAD { MAX_QUAD } else { n };
        let sigma = fwhm_nm / 2.3548;
        let mut lines = [Line::default(); MAX_QUAD];
        if n == 1 {
            lines[0] = Line::at(center_nm, 1.0);
            return Band { n, lines };
        }
        let mut wsum = 0.0;
        for k in 0..n {
            let z = -3.0 + 6.0 * k as f32 / (n - 1) as f32;
            let w = m::exp(-0.5 * z * z);
            lines[k] = Line::at(center_nm + z * sigma, w);
            wsum += w;
        }
        for l in lines[..n].iter_mut() {
            l.w /= wsum;
        }
        Band { n, lines }
    }

/// Bands of all LEDs of this meter.
    pub fn all() -> [Band; crate::hw::N_LED] {
        core::array::from_fn(|i| Band::new(crate::hw::LED_NM[i], crate::hw::LED_FWHM_NM[i], QUAD_POINTS[i]))
    }
}

/// Model reflectance through LED band `b` at separation `rho` (what the firmware fits).
/// `path` scales the epidermal optical depth (1 for the far detector,
/// `p.near_path` for the near one).
pub fn model_reflectance_band(p: &ModelParams, b: &Band, rho: f32, path: f32) -> f32 {
    let mut r = 0.0;
    for l in &b.lines[..b.n] {
        let od_epi = path * (p.m_mel_mm * l.mel + p.t_epi_mm * l.base);
        let mua_d = p.f_blood * (p.s_o2 * l.hbo2 + (1.0 - p.s_o2) * l.hb) + (1.0 - p.f_blood) * l.base + l.bili * p.c_bili_um;
        r += l.w * m::exp(-2.0 * od_epi) * farrell(rho, mua_d, p.a_scat * l.scat);
    }
    r
}

/// Monte Carlo lookup-table model through LED band `b`, both detectors
/// (algorithm D). Same chromophores as [`model_reflectance_band`]; the
/// geometry (epidermis, dermis, fat, finite detector) comes from the table.
/// `p.near_path` is not used: oblique epidermal paths are in the MC photons;
/// `p.t_epi_mm` (fitted) is.
pub fn model_reflectance_band_lut(p: &ModelParams, b: &Band, lut: &crate::lut::Lut) -> [f32; crate::hw::N_DET] {
    let ln_a = m::ln(p.a_scat);
    let mut r = [0.0; crate::hw::N_DET];
    for l in &b.lines[..b.n] {
        let od_epi = p.m_mel_mm * l.mel + p.t_epi_mm * l.base;
        let blood = p.s_o2 * l.hbo2 + (1.0 - p.s_o2) * l.hb;
        let bili = l.bili * p.c_bili_um;
        let mua_d = p.f_blood * blood + (1.0 - p.f_blood) * l.base + bili;
        let mua_f = crate::lut::FAT_MUA_MM + crate::lut::FAT_BLOOD * blood + bili;
        let pt = lut.point(p.t_epi_mm, ln_a + l.ln_scat, od_epi, mua_d, mua_f);
        for (det, rd) in r.iter_mut().enumerate() {
            *rd += l.w * m::exp(lut.ln_r_at(det, &pt));
        }
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reflectance_falls_with_distance_and_absorption() {
        assert!(farrell(1.0, 0.1, 2.0) > farrell(3.0, 0.1, 2.0));
        assert!(farrell(2.0, 0.1, 2.0) > farrell(2.0, 0.5, 2.0));
    }

    #[test]
    fn boundary_factor_is_sane() {
        // For n = 1.4 the literature value is about 3.2–3.3.
        let a = boundary_a();
        assert!(a > 3.0 && a < 3.5, "A = {a}");
    }

    #[test]
    fn melanin_attenuates_blue_more_than_nir() {
        let light = ModelParams { m_mel_mm: 0.001, f_blood: 0.02, s_o2: 0.8, c_bili_um: 0.0, a_scat: 3.0, near_path: 1.0, t_epi_mm: T_EPI_ASSUMED_MM };
        let dark = ModelParams { m_mel_mm: 0.02, ..light };
        let r = |p: &ModelParams, nm| model_reflectance(p, nm, 3.0);
        let blue = r(&dark, 450.0) / r(&light, 450.0);
        let nir = r(&dark, 850.0) / r(&light, 850.0);
        assert!(blue < nir);
    }
}
