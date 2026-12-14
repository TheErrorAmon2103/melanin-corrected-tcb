//! Compare the emulator's truth optics with the firmware's fit model at
//! matched parameters. With every deliberate nuisance switched off, the only
//! remaining difference is LED-bandwidth nonlinearity, which must be small.

use tcb_core::hw::{LED_NM, N_DET, N_LED};
use tcb_core::optics::{model_reflectance_band, Band, ModelParams, T_EPI_ASSUMED_MM};
use tcb_emu::tissue::Subject;

fn ln_mismatch(s: &Subject) -> Vec<f64> {
    let bands = Band::all();
    let p = ModelParams {
        m_mel_mm: s.f_mel * s.t_epi_mm,
        f_blood: s.f_blood,
        s_o2: s.s_o2,
        c_bili_um: s.tissue_bili_um(),
        a_scat: s.a_scat,
        near_path: 1.0,
        t_epi_mm: tcb_core::optics::T_EPI_ASSUMED_MM,
    };
    let mut out = Vec::new();
    for led in 0..N_LED {
        for det in 0..N_DET {
            let truth = s.reflectance(led, det);
            let model = model_reflectance_band(&p, &bands[led], tcb_core::hw::RHO_MM[det], 1.0) as f64;
            let d = (truth / model).ln();
            println!("{:>4} nm det {det}: ln(truth/model) = {d:+.4}", LED_NM[led]);
            out.push(d);
        }
    }
    out
}

#[test]
fn matched_truth_and_model_agree_without_nuisances() {
    let s = Subject { f_mel: 0.03, t_epi_mm: T_EPI_ASSUMED_MM, b_scat: 1.4, path: [1.0, 1.0], ..Subject::default() };
    let d = ln_mismatch(&s);
    let worst = d.iter().fold(0.0f64, |a, b| a.max(b.abs()));
    // Measured: 0.023 at 450 nm / far detector (LED quadrature vs 1 nm integration).
    assert!(worst < 0.03, "worst |ln mismatch| = {worst}");
}
