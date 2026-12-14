//! Bare-metal firmware for the virtual TcB meter (RV32IM, no OS, no heap).
//!
//! Measurement sequence:
//! 1. For every LED × detector: measure the white reference cap at gain ×1,
//!    take a short skin preview, pick the highest PGA gain that keeps the skin
//!    signal below 70 % of full scale, then average N_AVG dark and skin
//!    conversions at that gain.
//! 2. Calibrated reflectance  R = (skin − dark_g)/(G · (ref − dark_1)) · R_ref(ρ).
//!    Channels whose signal is below MIN_SIGNAL_COUNTS are dropped (R = 0).
//! 3. Run algorithms A, B (two-wavelength), C (spectral fit, diffusion model)
//!    and D (spectral fit, Monte Carlo lookup table compiled into the image).
//! 4. Apply the factory calibration from NVM, print a report on the UART,
//!    write machine-readable results to the result mailbox and stop.
#![no_std]
#![no_main]

use core::fmt::Write;
use tcb_core::algo::{self, Calibration};
use tcb_core::fit;
use tcb_core::lut::Lut;

/// Monte Carlo lookup table for algorithm D (built by `make lut`).
static SKIN_LUT: &[u8] = include_bytes!("../lut/skin_lut.bin");
use tcb_core::hw::{map, res, ADC_FULL_SCALE, AFE_GAINS, CORE_HZ, LED_NM, MIN_SIGNAL_COUNTS, N_CH, N_DET, N_LED, RHO_MM};
use tcb_core::optics::reference_reflectance;

/// Reset entry: stack, zero .bss, (FPU on), fw_main.
macro_rules! start_asm {
    ($fpu:literal) => {
        core::arch::global_asm!(concat!(
            r#"
    .section .text.start, "ax"
    .global _start
_start:
    la sp, _stack_top
"#,
            $fpu,
            r#"
    la t0, _sbss
    la t1, _ebss
1:
    bgeu t0, t1, 2f
    sw zero, 0(t0)
    addi t0, t0, 4
    j 1b
2:
    call fw_main
3:
    j 3b
"#
        ));
    };
}

// On a core with an FPU, set mstatus.FS = Initial before any FP instruction
// (with FS = Off every FP instruction traps).
#[cfg(has_fpu)]
start_asm!("    li t0, 0x2000\n    csrs mstatus, t0\n");
#[cfg(not(has_fpu))]
start_asm!("");

const N_AVG: u32 = 16;

// ---------------------------------------------------------------- drivers --

fn mmio_write(addr: u32, v: u32) {
    unsafe { core::ptr::write_volatile(addr as *mut u32, v) }
}

fn mmio_read(addr: u32) -> u32 {
    unsafe { core::ptr::read_volatile(addr as *const u32) }
}

fn cycles() -> u32 {
    let c: u32;
    unsafe { core::arch::asm!("rdcycle {0}", out(reg) c) };
    c
}

struct Uart;

impl Write for Uart {
    fn write_str(&mut self, s: &str) -> core::fmt::Result {
        for b in s.bytes() {
            mmio_write(map::UART_BASE + map::UART_TX, b as u32);
        }
        Ok(())
    }
}

fn exit(code: u32) -> ! {
    mmio_write(map::SYSCON_BASE + map::SYSCON_EXIT, code);
    loop {}
}

fn result_u32(idx: usize, v: u32) {
    mmio_write(map::RESULT_BASE + 4 * idx as u32, v);
}

fn result_f32(idx: usize, v: f32) {
    result_u32(idx, v.to_bits());
}

/// Average `n` ADC conversions on one channel in one optical mode at one gain.
fn afe_measure(led: usize, det: usize, mode: u32, gain_code: u32, n: u32) -> f32 {
    mmio_write(map::AFE_BASE + map::AFE_LED, led as u32);
    mmio_write(map::AFE_BASE + map::AFE_DET, det as u32);
    mmio_write(map::AFE_BASE + map::AFE_MODE, mode);
    mmio_write(map::AFE_BASE + map::AFE_GAIN, gain_code);
    let mut sum: u64 = 0;
    for _ in 0..n {
        mmio_write(map::AFE_BASE + map::AFE_CTRL, 1);
        while mmio_read(map::AFE_BASE + map::AFE_STATUS) & 1 == 0 {}
        sum += mmio_read(map::AFE_BASE + map::AFE_DATA) as u64;
    }
    sum as f32 / n as f32
}

// ------------------------------------------------------------------- main --

#[no_mangle]
extern "C" fn fw_main() -> ! {
    let t_start = cycles();
    let mut uart = Uart;
    let _ = writeln!(uart, "TcB-RV v0.2  ({} LEDs x {} detectors)", N_LED, N_DET);

    let mut nvm = [0u32; map::NVM_WORDS];
    for (i, w) in nvm.iter_mut().enumerate() {
        *w = mmio_read(map::NVM_BASE + 4 * i as u32);
    }
    let cal = Calibration::from_nvm(&nvm);

    // 1-2. Acquire and calibrate.
    let mut r = [0.0f32; N_CH];
    let mut status = 0;
    let full = ADC_FULL_SCALE as f32;
    let _ = writeln!(uart, " LED   rho  gain   signal   R [1/mm^2]");
    for led in 0..N_LED {
        for det in 0..N_DET {
            let k = led * N_DET + det;
            let dark1 = afe_measure(led, det, map::AFE_MODE_DARK, 0, N_AVG);
            let refc = afe_measure(led, det, map::AFE_MODE_REF, 0, N_AVG);
            if refc >= full - 1.0 {
                status |= res::ST_SATURATED;
            }
            // Auto-gain from a 4-conversion preview at gain x1.
            let preview = afe_measure(led, det, map::AFE_MODE_SKIN, 0, 4) - dark1;
            let mut code = 0usize;
            while code + 1 < AFE_GAINS.len() && preview * AFE_GAINS[code + 1] < 0.7 * (full - dark1) {
                code += 1;
            }
            let gain = AFE_GAINS[code];
            let dark = if code == 0 { dark1 } else { afe_measure(led, det, map::AFE_MODE_DARK, code as u32, N_AVG) };
            let skin = afe_measure(led, det, map::AFE_MODE_SKIN, code as u32, N_AVG);
            if skin >= full - 1.0 {
                status |= res::ST_SATURATED;
            }
            let signal = skin - dark;
            let denom = gain * (refc - dark1);
            r[k] = if signal >= MIN_SIGNAL_COUNTS && denom > 0.0 {
                signal / denom * reference_reflectance(RHO_MM[det])
            } else {
                status |= res::ST_LOW_SIGNAL;
                0.0
            };
            result_f32(res::R_MEAS + k, r[k]);
            result_u32(res::GAIN_CODE + k, code as u32);
            let _ = writeln!(uart, " {:>3.0}  {:.1}   x{:<3.0} {:>8.0}   {}", LED_NM[led], RHO_MM[det], gain, signal,
                Sci(r[k]));
        }
    }

    // 3. Algorithms.
    let idx_a = algo::index_a(&r);
    let idx_b = algo::index_b(&r);
    if !algo::valid_a(&r) {
        status |= res::ST_A_INVALID;
    }
    if !algo::valid_b(&r) {
        status |= res::ST_B_INVALID;
    }
    let t_fit = cycles();
    let f = fit::fit_spectrum(&r);
    let fit_cycles = cycles().wrapping_sub(t_fit);
    if !f.ok {
        status |= res::ST_FIT_FAILED;
    }
    let Some(lut) = Lut::parse(SKIN_LUT) else {
        let _ = writeln!(uart, "lookup table corrupt");
        exit(3);
    };
    let t_fit_d = cycles();
    let fd = fit::fit_spectrum_lut(&r, &lut);
    let fit_d_cycles = cycles().wrapping_sub(t_fit_d);
    if !fd.ok {
        status |= res::ST_FIT_D_FAILED;
    }

    result_f32(res::IDX_A, idx_a);
    result_f32(res::IDX_B, idx_b);
    result_f32(res::C_BILI_UM, f.params.c_bili_um);
    result_f32(res::M_MEL, f.params.m_mel_mm);
    result_f32(res::F_BLOOD, f.params.f_blood);
    result_f32(res::S_O2, f.params.s_o2);
    result_f32(res::A_SCAT, f.params.a_scat);
    result_f32(res::NEAR_PATH, f.params.near_path);
    result_f32(res::FIT_RMS, f.rms);
    result_u32(res::FIT_ITERS, f.iters);
    result_u32(res::FIT_CYCLES, fit_cycles);
    result_f32(res::C_BILI_D, fd.params.c_bili_um);
    result_f32(res::FIT_D_RMS, fd.rms);
    result_u32(res::FIT_D_ITERS, fd.iters);
    result_u32(res::FIT_D_CYCLES, fit_d_cycles);
    result_f32(res::M_MEL_D, fd.params.m_mel_mm);
    result_f32(res::T_EPI_D, fd.params.t_epi_mm);
    result_f32(res::A_SCAT_D, fd.params.a_scat);

    let _ = writeln!(uart, "fit: melanin OD-thickness {:.4} mm, blood {:.3}, SO2 {:.2}, mus'500 {:.2}/mm, near/far path {:.2}",
        f.params.m_mel_mm, f.params.f_blood, f.params.s_o2, f.params.a_scat, f.params.near_path);
    let _ = writeln!(uart, "fit: tissue bilirubin {:.1} umol/L, rms {:.4}, {} iters, {} cycles ({} ms @ {} MHz)",
        f.params.c_bili_um, f.rms, f.iters, fit_cycles, fit_cycles / (CORE_HZ / 1000), CORE_HZ / 1_000_000);
    let _ = writeln!(uart, "fit D (MC table): melanin OD-thickness {:.4} mm, epidermis {:.3} mm, blood {:.3}, SO2 {:.2}, mus'500 {:.2}/mm",
        fd.params.m_mel_mm, fd.params.t_epi_mm, fd.params.f_blood, fd.params.s_o2, fd.params.a_scat);
    let _ = writeln!(uart, "fit D (MC table): tissue bilirubin {:.1} umol/L, rms {:.4}, {} iters, {} cycles ({} ms)",
        fd.params.c_bili_um, fd.rms, fd.iters, fit_d_cycles, fit_d_cycles / (CORE_HZ / 1000));

    // 4. Calibrated output.
    match cal {
        Some(cal) => {
            status |= res::ST_CAL_PRESENT;
            let (a, b, c) = (cal.a.apply(idx_a), cal.b.apply(idx_b), cal.c.apply(f.params.c_bili_um));
            let d = cal.d.apply(fd.params.c_bili_um);
            result_f32(res::TSB_A, a);
            result_f32(res::TSB_B, b);
            result_f32(res::TSB_C, c);
            result_f32(res::TSB_D, d);
            let show = |u: &mut Uart, name: &str, v: f32, invalid: bool| {
                if invalid {
                    let _ = writeln!(u, "TcB  {name}: --- (signal too low, no reading)");
                } else {
                    let _ = writeln!(u, "TcB  {name}: {:5.1} mg/dL", v);
                }
            };
            show(&mut uart, "A (1-path 2-lambda)", a, status & res::ST_A_INVALID != 0);
            show(&mut uart, "B (2-path 2-lambda)", b, status & res::ST_B_INVALID != 0);
            let _ = writeln!(uart, "TcB  C (spectral fit)   : {:5.1} mg/dL{}", c,
                if f.ok { "" } else { "  [FIT QUALITY LOW]" });
            let _ = writeln!(uart, "TcB  D (MC-table fit)   : {:5.1} mg/dL{}", d,
                if fd.ok { "" } else { "  [FIT QUALITY LOW]" });
        }
        None => {
            let _ = writeln!(uart, "no factory calibration in NVM: raw indices A={:.4} B={:.4}", idx_a, idx_b);
        }
    }
    if status & res::ST_LOW_SIGNAL != 0 {
        let _ = writeln!(uart, "note: weak channel(s) dropped (R = 0 above)");
    }
    if status & res::ST_SATURATED != 0 {
        let _ = writeln!(uart, "WARNING: ADC saturated");
    }

    status |= res::ST_DONE;
    result_u32(res::TOTAL_CYCLES, cycles().wrapping_sub(t_start));
    result_u32(res::STATUS, status);
    exit(0);
}

/// Reflectance for the UART report: scientific notation, or `dropped` for an unusable channel.
struct Sci(f32);

impl core::fmt::Display for Sci {
    fn fmt(&self, f: &mut core::fmt::Formatter) -> core::fmt::Result {
        if self.0 == 0.0 {
            f.write_str("dropped")
        } else {
            write!(f, "{:.4e}", self.0)
        }
    }
}

#[panic_handler]
fn panic(info: &core::panic::PanicInfo) -> ! {
    let _ = writeln!(Uart, "PANIC: {}", info);
    exit(101);
}
