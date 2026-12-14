//! Shared core of the virtual TcB meter.
//!
//! This crate is `no_std` so the *same* code runs inside the RISC-V firmware
//! and on the host (emulator truth model, tests, lock-step checks).
//!
//! * [`hw`]      – hardware description and memory map (single source of truth)
//! * [`spectra`] – chromophore absorption spectra (OMLC data + Jacques power laws)
//! * [`optics`]  – two-layer skin reflectance model (diffusion theory)
//! * [`lut`]     – Monte Carlo lookup-table skin model (algorithm D)
//! * [`fit`]     – Levenberg–Marquardt spectral inversion (diffusion or lookup-table model)
//! * [`algo`]    – the bilirubin algorithms compared by this project
#![no_std]

#[cfg(test)]
extern crate std;

pub mod algo;
pub mod fit;
pub mod hw;
pub mod lut;
pub mod optics;
pub mod spectra;
pub mod spectra_data;

/// Thin wrappers so every float op goes through `libm` (identical on host and target).
pub(crate) mod m {
    #[inline]
    pub fn exp(x: f32) -> f32 {
        libm::expf(x)
    }
    #[inline]
    pub fn ln(x: f32) -> f32 {
        libm::logf(x)
    }
    #[inline]
    pub fn log10(x: f32) -> f32 {
        libm::log10f(x)
    }
    #[inline]
    pub fn sqrt(x: f32) -> f32 {
        libm::sqrtf(x)
    }
    #[inline]
    pub fn pow(x: f32, y: f32) -> f32 {
        libm::powf(x, y)
    }
}
