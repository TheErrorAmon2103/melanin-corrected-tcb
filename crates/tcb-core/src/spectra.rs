//! Chromophore absorption spectra.
//!
//! * Haemoglobin and bilirubin: tabulated data from OMLC, see
//!   [`crate::spectra_data`] (generated from `data/` by `tools/gen_spectra.py`).
//!   The bilirubin spectrum was measured in chloroform (peak ≈ 451–454 nm);
//!   albumin-bound bilirubin in skin peaks nearer 460 nm. That shift is NOT modelled.
//! * Melanin and melanin-free skin baseline: power laws from S. L. Jacques,
//!   "Optical properties of biological tissues: a review", Phys. Med. Biol. 58
//!   (2013) R37, and OMLC "Skin optics summary" (1998).
//!
//! All absorption coefficients returned here are in **mm⁻¹**.

use crate::m;
use crate::spectra_data::{EPS_BILI, EPS_HB, EPS_HBO2, START_NM, STEP_NM};

const LN10: f32 = core::f32::consts::LN_10;

/// Haemoglobin concentration of whole blood: 150 g/L / 64 500 g/mol.
const HB_MOLAR: f32 = 150.0 / 64_500.0;

fn interp(table: &[f32], start: f32, step: f32, nm: f32, beyond_end: Option<f32>) -> f32 {
    let pos = (nm - start) / step;
    if pos <= 0.0 {
        return table[0];
    }
    let last = table.len() - 1;
    if pos >= last as f32 {
        return beyond_end.unwrap_or(table[last]);
    }
    let i = pos as usize;
    let t = pos - i as f32;
    table[i] * (1.0 - t) + table[i + 1] * t
}

/// Absorption of fully oxygenated whole blood, mm⁻¹.
pub fn mua_hbo2(nm: f32) -> f32 {
    LN10 * interp(&EPS_HBO2, START_NM, STEP_NM, nm, None) * HB_MOLAR / 10.0
}

/// Absorption of fully deoxygenated whole blood, mm⁻¹.
pub fn mua_hb(nm: f32) -> f32 {
    LN10 * interp(&EPS_HB, START_NM, STEP_NM, nm, None) * HB_MOLAR / 10.0
}

/// Whole blood at oxygen saturation `s_o2` (0..1), mm⁻¹.
pub fn mua_blood(nm: f32, s_o2: f32) -> f32 {
    s_o2 * mua_hbo2(nm) + (1.0 - s_o2) * mua_hb(nm)
}

/// Bilirubin absorption at concentration `c_um` (µmol/L), mm⁻¹.
pub fn mua_bili(nm: f32, c_um: f32) -> f32 {
    LN10 * interp(&EPS_BILI, START_NM, STEP_NM, nm, Some(0.0)) * c_um * 1e-6 / 10.0
}

/// Absorption *inside a melanosome*, mm⁻¹ (Jacques: 6.6e11 · λ⁻³·³³ cm⁻¹).
pub fn mua_melanosome(nm: f32) -> f32 {
    6.6e11 * m::pow(nm, -3.33) / 10.0
}

/// Melanin-free baseline skin absorption, mm⁻¹ (Jacques: 7.84e8 · λ⁻³·²⁵⁵ cm⁻¹).
pub fn mua_skin_baseline(nm: f32) -> f32 {
    7.84e8 * m::pow(nm, -3.255) / 10.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bilirubin_peaks_in_blue_and_vanishes_in_red() {
        assert!(mua_bili(460.0, 100.0) > mua_bili(500.0, 100.0));
        assert_eq!(mua_bili(660.0, 100.0), 0.0);
        assert_eq!(mua_bili(850.0, 100.0), 0.0);
    }

    #[test]
    fn melanin_is_monotonic_decreasing() {
        let mut prev = f32::INFINITY;
        for nm in (400..=900).step_by(10) {
            let v = mua_melanosome(nm as f32);
            assert!(v < prev);
            prev = v;
        }
    }

    /// Spot checks against values printed in the OMLC source table.
    #[test]
    fn tables_match_omlc_source_values() {
        let at = |t: &[f32], nm: f32| interp(t, START_NM, STEP_NM, nm, None);
        assert_eq!(at(&EPS_HBO2, 450.0), 62816.0);
        assert_eq!(at(&EPS_HB, 450.0), 103292.0);
        assert_eq!(at(&EPS_HBO2, 430.0), 246072.0);
        assert_eq!(at(&EPS_HB, 420.0), 407560.0);
        assert!((at(&EPS_HB, 850.0) - 691.32).abs() < 0.01);
    }

    #[test]
    fn bilirubin_scaled_to_published_peak() {
        // PhotochemCAD scaling: 55000 cm^-1/M at 450.8 nm.
        let peak = (400..600).step_by(2).map(|nm| interp(&EPS_BILI, START_NM, STEP_NM, nm as f32, None)).fold(0.0, f32::max);
        assert!((peak - 55000.0).abs() < 500.0, "peak {peak}");
    }
}
