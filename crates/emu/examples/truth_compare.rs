//! Monte Carlo skin vs diffusion truth, per channel, for a few subjects
//! (path factors set to 1 so only the physics differs).
use tcb_core::hw::{LED_NM, N_DET, N_LED, RHO_MM};
use tcb_emu::tissue::{Subject, Truth};

fn main() {
    let mc = tcb_emu::mc_truth();
    println!("reference cap: MC / diffusion = {:.3} (near), {:.3} (far)",
        mc.reference(0) / Truth::Diffusion.reference(0), mc.reference(1) / Truth::Diffusion.reference(1));
    for (name, f_mel) in [("light 3%", 0.03f32), ("moderate 13%", 0.13), ("very dark 38%", 0.38)] {
        let s = Subject { f_mel, path: [1.0, 1.0], tsb_mg_dl: 15.0, ..Subject::default() };
        println!("\n{name}: ln(R_MC / R_diffusion) per channel; and calibrated R ratio (skin/ref)");
        for led in 0..N_LED {
            let mut line = format!("  {:>3} nm", LED_NM[led]);
            for det in 0..N_DET {
                let m = mc.skin(&s, led, det);
                let d = Truth::Diffusion.skin(&s, led, det);
                let cal = (m / mc.reference(det)) / (d / Truth::Diffusion.reference(det));
                line += &format!("   rho {:.1}: {:+.3} (cal {:+.3})", RHO_MM[det], (m / d).ln(), cal.ln());
            }
            println!("{line}");
        }
    }
}
