//! Hardware description of the virtual TcB meter.
//!
//! Both the firmware and the emulator import these constants, so the memory
//! map and optical layout can never drift apart.

/// Number of LEDs (wavelength channels).
pub const N_LED: usize = 6;
/// Number of photodiodes (source–detector separations).
pub const N_DET: usize = 2;
/// Number of optical channels (LED x detector).
pub const N_CH: usize = N_LED * N_DET;

/// LED peak wavelengths in nm.
/// 450/470 : on the bilirubin band. 500 : bilirubin shoulder.
/// 550 : haemoglobin. 660/850 : melanin anchor (no bilirubin absorption).
pub const LED_NM: [f32; N_LED] = [450.0, 470.0, 500.0, 550.0, 660.0, 850.0];

/// LED spectral full-width-half-maximum in nm (typical datasheet values, ASSUMED).
/// The firmware models each LED with a few-point quadrature
/// ([`crate::optics::Band`]); the emulator integrates at 1 nm steps.
pub const LED_FWHM_NM: [f32; N_LED] = [20.0, 25.0, 30.0, 30.0, 20.0, 35.0];

/// Source–detector separations in mm (near, far).
pub const RHO_MM: [f32; N_DET] = [0.8, 2.0];

/// 22-bit ADC full scale.
pub const ADC_FULL_SCALE: u32 = (1 << 22) - 1;

/// Nominal programmable-gain steps of the AFE (codes 0..=3).
pub const AFE_GAINS: [f32; 4] = [1.0, 4.0, 16.0, 64.0];

/// A channel whose (skin − dark) signal stays below this many counts even at
/// maximum gain is treated as unusable.
pub const MIN_SIGNAL_COUNTS: f32 = 200.0;

/// Core clock assumed when converting cycles to time.
pub const CORE_HZ: u32 = 64_000_000;

/// Memory map.
pub mod map {
    pub const RAM_BASE: u32 = 0x8000_0000;
    /// 2 MiB: room for the 0.6 MB Monte Carlo lookup table (flash on a real meter).
    pub const RAM_SIZE: u32 = 2048 * 1024;

    pub const UART_BASE: u32 = 0x1000_0000;
    /// write: transmit one byte
    pub const UART_TX: u32 = 0x00;

    pub const SYSCON_BASE: u32 = 0x1000_1000;
    /// write: stop the machine with this exit code
    pub const SYSCON_EXIT: u32 = 0x00;

    pub const AFE_BASE: u32 = 0x1000_2000;
    /// rw: LED index 0..N_LED
    pub const AFE_LED: u32 = 0x00;
    /// rw: detector index 0..N_DET
    pub const AFE_DET: u32 = 0x04;
    /// rw: optical path, see `AFE_MODE_*`
    pub const AFE_MODE: u32 = 0x08;
    /// write 1: start one conversion
    pub const AFE_CTRL: u32 = 0x0C;
    /// read: bit0 = conversion ready
    pub const AFE_STATUS: u32 = 0x10;
    /// read: last conversion result (22-bit counts)
    pub const AFE_DATA: u32 = 0x14;
    /// rw: programmable gain code, gain = AFE_GAINS[code]
    pub const AFE_GAIN: u32 = 0x18;

    /// probe on the baby's skin
    pub const AFE_MODE_SKIN: u32 = 0;
    /// probe on the white reference cap (factory phantom)
    pub const AFE_MODE_REF: u32 = 1;
    /// LEDs off (dark/offset measurement)
    pub const AFE_MODE_DARK: u32 = 2;

    /// Read-only factory calibration (non-volatile memory), 32-bit words.
    pub const NVM_BASE: u32 = 0x1000_3000;
    pub const NVM_WORDS: usize = 16;

    /// Write-only result mailbox, read by the host after the run.
    pub const RESULT_BASE: u32 = 0x1000_4000;
    pub const RESULT_WORDS: usize = 64;
}

/// NVM layout (word indices).
pub mod nvm {
    /// "TCBC"
    pub const MAGIC: u32 = 0x5443_4243;
    pub const W_MAGIC: usize = 0;
    pub const W_VERSION: usize = 1;
    /// f32 slope/intercept for algorithms A, B, C
    pub const W_SLOPE_A: usize = 2;
    pub const W_ICPT_A: usize = 3;
    pub const W_SLOPE_B: usize = 4;
    pub const W_ICPT_B: usize = 5;
    pub const W_SLOPE_C: usize = 6;
    pub const W_ICPT_C: usize = 7;
    pub const W_SLOPE_D: usize = 8;
    pub const W_ICPT_D: usize = 9;
}

/// Result mailbox layout (word indices). Floats are stored as raw f32 bits.
pub mod res {
    pub const STATUS: usize = 0;
    pub const IDX_A: usize = 1;
    pub const IDX_B: usize = 2;
    pub const C_BILI_UM: usize = 3;
    pub const M_MEL: usize = 4;
    pub const F_BLOOD: usize = 5;
    pub const S_O2: usize = 6;
    pub const A_SCAT: usize = 7;
    pub const FIT_RMS: usize = 8;
    pub const FIT_ITERS: usize = 9;
    pub const TSB_A: usize = 10;
    pub const TSB_B: usize = 11;
    pub const TSB_C: usize = 12;
    /// u32: cycles spent in the spectral fit
    pub const FIT_CYCLES: usize = 13;
    /// u32: cycles for the whole measurement
    pub const TOTAL_CYCLES: usize = 14;
    /// f32: fitted near/far epidermal path ratio
    pub const NEAR_PATH: usize = 15;
    /// 12 f32: calibrated reflectance, index = led * N_DET + det (0 = unusable channel)
    pub const R_MEAS: usize = 16;
    /// 12 u32: gain code used per channel
    pub const GAIN_CODE: usize = 32;

    // Algorithm D (Monte Carlo lookup-table fit), f32 unless noted.
    pub const C_BILI_D: usize = 48;
    pub const TSB_D: usize = 49;
    pub const FIT_D_RMS: usize = 50;
    /// u32
    pub const FIT_D_ITERS: usize = 51;
    /// u32: cycles spent in fit D
    pub const FIT_D_CYCLES: usize = 52;
    pub const M_MEL_D: usize = 53;
    pub const T_EPI_D: usize = 54;
    pub const A_SCAT_D: usize = 55;

    pub const ST_DONE: u32 = 1 << 0;
    pub const ST_SATURATED: u32 = 1 << 1;
    pub const ST_FIT_FAILED: u32 = 1 << 2;
    pub const ST_CAL_PRESENT: u32 = 1 << 3;
    /// at least one channel was too weak and was dropped
    pub const ST_LOW_SIGNAL: u32 = 1 << 4;
    /// algorithm A / B could not produce a reading (its channels were dropped)
    pub const ST_A_INVALID: u32 = 1 << 5;
    pub const ST_B_INVALID: u32 = 1 << 6;
    /// algorithm D's fit did not converge to an acceptable residual
    pub const ST_FIT_D_FAILED: u32 = 1 << 7;
}
