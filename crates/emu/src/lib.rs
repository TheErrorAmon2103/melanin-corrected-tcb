//! Emulator of the TcB meter: an RV32IM core plus a virtual SoC whose optical
//! front end looks at a simulated newborn.
//!
//! ```text
//!  firmware ELF ──► Cpu (RV32IM) ◄──► Soc bus ──► UART / SYSCON / NVM / RESULT
//!                                           └──► AFE ──► tissue::Truth (diffusion or Monte Carlo skin) + noise
//! ```

pub mod cpu;
pub mod elf;
pub mod mc;
pub mod mc_lut;
pub mod mc_skin;
pub mod rng;
pub mod soc;
pub mod tissue;

use cpu::{Cpu, Trap};
use soc::{Afe, DeviceModel, Soc};
use tcb_core::algo::{Calibration, Linear};
use tcb_core::hw::{map, res, N_CH};
use tissue::{Subject, Truth};

/// Load the cached MC skin library (building it on first use, several minutes).
pub fn mc_truth() -> Truth {
    let lib = mc_skin::SkinLibrary::load_or_build(std::path::Path::new(mc_skin::DEFAULT_LIBRARY), mc_skin::DEFAULT_PHOTONS);
    Truth::MonteCarlo(std::sync::Arc::new(lib))
}

pub fn parse_truth(name: &str) -> Result<Truth, String> {
    match name {
        "diffusion" => Ok(Truth::Diffusion),
        _ => match mc_skin::load_library(name) {
            Some(lib) => Ok(Truth::MonteCarlo(std::sync::Arc::new(lib))),
            None => Err(format!("unknown truth model {name:?} (use diffusion, mc, mc-b or mc-alt)")),
        },
    }
}

/// Default firmware location (after `cargo build --release` in `firmware/`).
pub const DEFAULT_FIRMWARE: &str = "firmware/target/riscv32im-unknown-none-elf/release/tcb-firmware";
/// The same firmware built for a core with a single-precision FPU (RV32IMAFC).
pub const FPU_FIRMWARE: &str = "firmware/target/riscv32imafc-unknown-none-elf/release/tcb-firmware";

/// `--fw` value: a path, or the shorthands `im` (soft-float) and `fpu`.
pub fn firmware_path(arg: &str) -> &str {
    match arg {
        "im" | "soft" => DEFAULT_FIRMWARE,
        "fpu" | "imafc" => FPU_FIRMWARE,
        p => p,
    }
}

pub struct RunConfig {
    pub subject: Subject,
    pub truth: Truth,
    pub device: DeviceModel,
    pub noise_seed: u64,
    pub calibration: Option<Calibration>,
    pub echo_uart: bool,
    pub max_instructions: u64,
}

#[derive(Debug, Clone)]
pub struct RunOutput {
    pub exit: Trap,
    pub uart: String,
    pub result: [u32; map::RESULT_WORDS],
    pub cycles: u64,
    pub instret: u64,
    pub conversions: u64,
}

impl RunOutput {
    pub fn f(&self, idx: usize) -> f32 {
        f32::from_bits(self.result[idx])
    }
    pub fn status(&self) -> u32 {
        self.result[res::STATUS]
    }
    pub fn ok(&self) -> bool {
        self.exit == Trap::Exit(0) && self.status() & res::ST_DONE != 0
    }
    pub fn r_meas(&self) -> [f32; N_CH] {
        core::array::from_fn(|k| self.f(res::R_MEAS + k))
    }
}

/// Boot the firmware on a fresh SoC and run until it stops.
pub fn run(image: &elf::Image, cfg: &RunConfig) -> RunOutput {
    let afe = Afe::new(cfg.subject, cfg.device.clone(), cfg.noise_seed, &cfg.truth);
    let nvm = cfg.calibration.map(|c| c.to_nvm()).unwrap_or([0xffff_ffff; map::NVM_WORDS]);
    let mut soc = Soc::new(image.ram.clone(), afe, nvm);
    soc.echo_uart = cfg.echo_uart;
    let mut cpu = Cpu::with_isa(image.entry, cpu::Isa::from_elf_flags(image.flags));
    let exit = loop {
        if let Err(t) = cpu.step(&mut soc) {
            break t;
        }
        if cpu.instret >= cfg.max_instructions {
            break Trap::Ebreak { pc: cpu.pc };
        }
    };
    RunOutput {
        exit,
        uart: String::from_utf8_lossy(&soc.uart).into_owned(),
        result: soc.result,
        cycles: cpu.cycles,
        instret: cpu.instret,
        conversions: soc.afe.conversions,
    }
}

/// Factory calibration file: `key = value` lines (`a_slope`, `a_intercept`, … `d_intercept`).
pub fn load_calibration(path: &str) -> Result<Calibration, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let get = |k: &str| -> Result<f32, String> {
        text.lines()
            .filter(|l| !l.trim_start().starts_with('#'))
            .filter_map(|l| l.split_once('='))
            .find(|(key, _)| key.trim() == k)
            .ok_or_else(|| format!("{path}: missing {k}"))
            .and_then(|(_, v)| v.trim().parse::<f32>().map_err(|e| format!("{path}: {k}: {e}")))
    };
    Ok(Calibration {
        a: Linear { slope: get("a_slope")?, intercept: get("a_intercept")? },
        b: Linear { slope: get("b_slope")?, intercept: get("b_intercept")? },
        c: Linear { slope: get("c_slope")?, intercept: get("c_intercept")? },
        d: Linear { slope: get("d_slope")?, intercept: get("d_intercept")? },
    })
}

pub fn save_calibration(path: &str, c: &Calibration, header: &str) -> std::io::Result<()> {
    let body = format!(
        "# {header}\n# TSB [mg/dL] = slope * raw_index + intercept\na_slope = {}\na_intercept = {}\nb_slope = {}\nb_intercept = {}\nc_slope = {}\nc_intercept = {}\nd_slope = {}\nd_intercept = {}\n",
        c.a.slope, c.a.intercept, c.b.slope, c.b.intercept, c.c.slope, c.c.intercept, c.d.slope, c.d.intercept
    );
    std::fs::write(path, body)
}
