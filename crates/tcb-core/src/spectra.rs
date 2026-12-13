//! Chromophore absorption spectra.
//!
//! **APPROXIMATE DATA.** The haemoglobin and bilirubin tables below are
//! hand-transcribed approximations of the shapes in the Oregon Medical Laser
//! Center (OMLC, S. Prahl) compilations, at 10 nm steps. They are good enough
//! to exercise the algorithms and show the melanin/bilirubin overlap, but
//! must be replaced with the tabulated OMLC data before any quantitative claim.
//!
//! Melanin and baseline skin use the power laws from S. L. Jacques,
//! "Optical properties of biological tissues: a review", Phys. Med. Biol. 58
//! (2013) R37, and OMLC "Skin optics summary" (1998).
//!
//! All absorption coefficients returned here are in **mm⁻¹**.

use crate::m;

const LN10: f32 = core::f32::consts::LN_10;

/// Haemoglobin tables: 420..=900 nm, 10 nm step, molar extinction in cm⁻¹/M (decadic).
const HB_START_NM: f32 = 420.0;
const HB_STEP_NM: f32 = 10.0;

#[rustfmt::skip]
const EPS_HBO2: [f32; 49] = [
    480000.0, 320000.0, 103000.0, 62816.0, 44480.0, 33209.0, 26629.0, 23684.0, // 420-490
    20933.0, 20036.0, 24202.0, 39957.0, 53236.0, 43016.0, 32613.0, 44496.0,   // 500-570
    50104.0, 14400.0, 3200.0, 1506.0, 942.0, 610.0, 442.0, 368.0,             // 580-650
    320.0, 294.0, 277.0, 276.0, 290.0, 314.0, 348.0, 390.0,                   // 660-730
    446.0, 518.0, 586.0, 650.0, 710.0, 770.0, 816.0, 864.0,                   // 740-810
    916.0, 974.0, 1022.0, 1058.0, 1098.0, 1128.0, 1154.0, 1178.0,             // 820-890
    1198.0,                                                                   // 900
];

#[rustfmt::skip]
const EPS_HB: [f32; 49] = [
    325000.0, 528000.0, 413000.0, 103292.0, 23389.0, 16156.0, 14550.0, 16684.0,
    20035.0, 25774.0, 31590.0, 39036.0, 46592.0, 53412.0, 53788.0, 45072.0,
    37020.0, 28324.0, 14677.0, 9443.0, 6510.0, 5149.0, 4345.0, 3750.0,
    3227.0, 2795.0, 2407.0, 2051.0, 1794.0, 1540.0, 1325.0, 1200.0,
    1240.0, 1405.0, 1550.0, 1380.0, 1075.0, 900.0, 762.0, 730.0,
    717.0, 705.0, 691.0, 691.0, 727.0, 750.0, 770.0, 765.0,
    761.0,
];

/// Bilirubin (albumin-bound shape, peak ~460 nm): 400..=600 nm, 10 nm step, cm⁻¹/M (decadic).
const BILI_START_NM: f32 = 400.0;
const BILI_STEP_NM: f32 = 10.0;

#[rustfmt::skip]
const EPS_BILI: [f32; 21] = [
    17000.0, 22000.0, 29000.0, 37000.0, 45000.0, 51000.0, 54000.0, 51000.0, // 400-470
    41000.0, 27000.0, 14000.0, 6000.0, 2000.0, 600.0, 150.0, 0.0,          // 480-550
    0.0, 0.0, 0.0, 0.0, 0.0,                                               // 560-600
];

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
    LN10 * interp(&EPS_HBO2, HB_START_NM, HB_STEP_NM, nm, None) * HB_MOLAR / 10.0
}

/// Absorption of fully deoxygenated whole blood, mm⁻¹.
pub fn mua_hb(nm: f32) -> f32 {
    LN10 * interp(&EPS_HB, HB_START_NM, HB_STEP_NM, nm, None) * HB_MOLAR / 10.0
}

/// Whole blood at oxygen saturation `s_o2` (0..1), mm⁻¹.
pub fn mua_blood(nm: f32, s_o2: f32) -> f32 {
    s_o2 * mua_hbo2(nm) + (1.0 - s_o2) * mua_hb(nm)
}

/// Bilirubin absorption at concentration `c_um` (µmol/L), mm⁻¹.
pub fn mua_bili(nm: f32, c_um: f32) -> f32 {
    LN10 * interp(&EPS_BILI, BILI_START_NM, BILI_STEP_NM, nm, Some(0.0)) * c_um * 1e-6 / 10.0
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

    #[test]
    fn interp_hits_table_points() {
        let v = interp(&EPS_HBO2, HB_START_NM, HB_STEP_NM, 450.0, None);
        assert!((v - 62816.0).abs() < 1e-1);
    }
}
