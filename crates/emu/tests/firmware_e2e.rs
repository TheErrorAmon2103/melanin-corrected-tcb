//! End-to-end: boot the real RISC-V firmware in the emulator.
//! Requires the firmware to be built first (`make firmware`).

use tcb_core::fit::fit_spectrum;
use tcb_core::hw::res;
use tcb_emu::soc::DeviceModel;
use tcb_emu::tissue::Subject;
use tcb_emu::{elf, rng::Rng, run, RunConfig};

fn firmware() -> elf::Image {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../firmware/target/riscv32im-unknown-none-elf/release/tcb-firmware");
    elf::load_file(path).expect("firmware not built: run `make firmware` first")
}

fn measure(subject: Subject) -> tcb_emu::RunOutput {
    run(&firmware(), &RunConfig {
        subject,
        truth: tcb_emu::tissue::Truth::Diffusion,
        device: DeviceModel::random(&mut Rng::new(7)),
        noise_seed: 7,
        calibration: None,
        echo_uart: false,
        max_instructions: 2_000_000_000,
    })
}

#[test]
fn firmware_boots_measures_and_exits_cleanly() {
    let s = Subject { tsb_mg_dl: 15.0, ..Subject::default() };
    let out = measure(s);
    assert!(out.ok(), "exit {:?}\n{}", out.exit, out.uart);
    assert!(out.uart.contains("TcB-RV"));
    assert_eq!(out.status() & res::ST_FIT_FAILED, 0, "{}", out.uart);
    // Tissue bilirubin within 15 % of truth for a light-skinned default baby.
    let truth = s.tissue_bili_um();
    let got = out.f(res::C_BILI_UM);
    assert!((got - truth).abs() < 0.15 * truth, "truth {truth}, firmware {got}\n{}", out.uart);
}

#[test]
fn soft_float_firmware_matches_host_bit_for_bit() {
    for f_mel in [0.02, 0.15, 0.40] {
        let out = measure(Subject { f_mel, ..Subject::default() });
        assert!(out.ok());
        let host = fit_spectrum(&out.r_meas());
        assert_eq!(host.params.c_bili_um.to_bits(), out.result[res::C_BILI_UM], "f_mel {f_mel}");
    }
}
