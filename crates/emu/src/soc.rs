//! The virtual system-on-chip: RAM + UART + SYSCON + optical AFE + NVM + result mailbox.

use crate::rng::Rng;
use crate::tissue::{reference_truth, Subject, Truth};
use tcb_core::hw::{map, ADC_FULL_SCALE, AFE_GAINS, N_DET, N_LED};

/// AFE conversion time in core cycles (100 µs at 64 MHz, ASSUMED).
pub const AFE_CONV_CYCLES: u64 = 6_400;

/// Per-unit analog characteristics of one physical meter (ASSUMED values).
#[derive(Clone, Debug)]
pub struct DeviceModel {
    /// counts per (mm⁻² of reflectance); differs per LED/detector and per unit.
    pub gain: [[f64; N_DET]; N_LED],
    pub dark_counts: [f64; N_DET],
    /// Actual gain of each PGA step (nominal × small unit-specific error the firmware does not know).
    pub pga: [f64; 4],
    pub read_noise_counts: f64,
    /// Photo-electrons per ADC count; shot noise σ = sqrt(signal_counts / electrons_per_count).
    pub electrons_per_count: f64,
}

impl DeviceModel {
    /// A unit whose gains put the reference cap at ~60 % of full scale, ±20 % unit-to-unit spread.
    pub fn random(rng: &mut Rng) -> Self {
        let mut gain = [[0.0; N_DET]; N_LED];
        for row in gain.iter_mut() {
            for (det, g) in row.iter_mut().enumerate() {
                *g = 0.6 * ADC_FULL_SCALE as f64 / reference_truth(det) * rng.uniform(0.8, 1.2);
            }
        }
        DeviceModel {
            gain,
            dark_counts: [rng.uniform(1500.0, 2500.0), rng.uniform(1500.0, 2500.0)],
            pga: core::array::from_fn(|i| AFE_GAINS[i] as f64 * if i == 0 { 1.0 } else { rng.uniform(0.995, 1.005) }),
            read_noise_counts: 8.0,
            electrons_per_count: 4.0,
        }
    }

    /// Noise-free device (for debugging).
    pub fn ideal() -> Self {
        let mut d = DeviceModel::random(&mut Rng::new(1));
        d.read_noise_counts = 0.0;
        d.electrons_per_count = f64::INFINITY;
        d
    }
}

pub struct Afe {
    led: u32,
    det: u32,
    mode: u32,
    gain: u32,
    ready_at: u64,
    data: u32,
    pub conversions: u64,
    subject: Subject,
    device: DeviceModel,
    /// Cached noiseless reflectance per (led, det) for the skin.
    skin_r: [[f64; N_DET]; N_LED],
    ref_r: [f64; N_DET],
    rng: Rng,
}

impl Afe {
    pub fn new(subject: Subject, device: DeviceModel, noise_seed: u64, truth: &Truth) -> Self {
        let mut skin_r = [[0.0; N_DET]; N_LED];
        for (led, row) in skin_r.iter_mut().enumerate() {
            for (det, r) in row.iter_mut().enumerate() {
                *r = truth.skin(&subject, led, det);
            }
        }
        let ref_r = core::array::from_fn(|det| truth.reference(det));
        Afe { led: 0, det: 0, mode: 0, gain: 0, ready_at: 0, data: 0, conversions: 0, subject, device, skin_r, ref_r, rng: Rng::new(noise_seed) }
    }

    pub fn subject(&self) -> &Subject {
        &self.subject
    }

    fn convert(&mut self) -> u32 {
        let (led, det) = ((self.led as usize).min(N_LED - 1), (self.det as usize).min(N_DET - 1));
        let reflect = match self.mode {
            map::AFE_MODE_SKIN => self.skin_r[led][det],
            map::AFE_MODE_REF => self.ref_r[det],
            _ => 0.0,
        };
        let signal = self.device.gain[led][det] * self.device.pga[(self.gain as usize).min(3)] * reflect;
        let shot_sigma = if self.device.electrons_per_count.is_finite() {
            (signal / self.device.electrons_per_count).sqrt()
        } else {
            0.0
        };
        let noise = self.rng.normal() * (shot_sigma.powi(2) + self.device.read_noise_counts.powi(2)).sqrt();
        let counts = self.device.dark_counts[det] + signal + noise;
        counts.round().clamp(0.0, ADC_FULL_SCALE as f64) as u32
    }

    fn read(&mut self, off: u32, now: u64) -> u32 {
        match off {
            map::AFE_LED => self.led,
            map::AFE_DET => self.det,
            map::AFE_MODE => self.mode,
            map::AFE_GAIN => self.gain,
            map::AFE_STATUS => (now >= self.ready_at) as u32,
            map::AFE_DATA => self.data,
            _ => 0,
        }
    }

    fn write(&mut self, off: u32, v: u32, now: u64) {
        match off {
            map::AFE_LED => self.led = v,
            map::AFE_DET => self.det = v,
            map::AFE_MODE => self.mode = v,
            map::AFE_GAIN => self.gain = v & 3,
            map::AFE_CTRL if v & 1 == 1 => {
                self.data = self.convert();
                self.conversions += 1;
                self.ready_at = now + AFE_CONV_CYCLES;
            }
            _ => {}
        }
    }
}

pub enum StoreError {
    Fault,
    Exit(u32),
}

pub struct Soc {
    pub ram: Vec<u8>,
    pub uart: Vec<u8>,
    /// Echo UART bytes to stdout as they arrive.
    pub echo_uart: bool,
    pub afe: Afe,
    pub nvm: [u32; map::NVM_WORDS],
    pub result: [u32; map::RESULT_WORDS],
}

impl Soc {
    pub fn new(ram_image: Vec<u8>, afe: Afe, nvm: [u32; map::NVM_WORDS]) -> Self {
        Soc { ram: ram_image, uart: Vec::new(), echo_uart: false, afe, nvm, result: [0; map::RESULT_WORDS] }
    }

    #[inline]
    fn ram_off(&self, addr: u32, size: u32) -> Option<usize> {
        let off = addr.wrapping_sub(map::RAM_BASE);
        if off < map::RAM_SIZE && off + size <= map::RAM_SIZE {
            Some(off as usize)
        } else {
            None
        }
    }

    /// Fetch 16 instruction bits (compressed instructions are 2-byte aligned).
    #[inline]
    pub fn fetch16(&self, pc: u32) -> Option<u32> {
        let o = self.ram_off(pc, 2)?;
        Some(u16::from_le_bytes([self.ram[o], self.ram[o + 1]]) as u32)
    }

    #[inline]
    pub fn fetch(&self, pc: u32) -> Option<u32> {
        let o = self.ram_off(pc, 4)?;
        Some(u32::from_le_bytes(self.ram[o..o + 4].try_into().unwrap()))
    }

    pub fn load(&mut self, addr: u32, size: u32, now: u64) -> Option<u32> {
        if let Some(o) = self.ram_off(addr, size) {
            let mut v = 0u32;
            for i in 0..size as usize {
                v |= (self.ram[o + i] as u32) << (8 * i);
            }
            return Some(v);
        }
        if size != 4 {
            return None; // peripherals are word-access only
        }
        let in_block = |base: u32, words: usize| addr >= base && addr < base + 4 * words as u32;
        if in_block(map::AFE_BASE, 8) {
            Some(self.afe.read(addr - map::AFE_BASE, now))
        } else if in_block(map::NVM_BASE, map::NVM_WORDS) {
            Some(self.nvm[((addr - map::NVM_BASE) / 4) as usize])
        } else if in_block(map::RESULT_BASE, map::RESULT_WORDS) {
            Some(self.result[((addr - map::RESULT_BASE) / 4) as usize])
        } else {
            None
        }
    }

    pub fn store(&mut self, addr: u32, size: u32, v: u32, now: u64) -> Result<(), StoreError> {
        if let Some(o) = self.ram_off(addr, size) {
            for i in 0..size as usize {
                self.ram[o + i] = (v >> (8 * i)) as u8;
            }
            return Ok(());
        }
        if size != 4 {
            return Err(StoreError::Fault);
        }
        if addr == map::UART_BASE + map::UART_TX {
            let b = v as u8;
            self.uart.push(b);
            if self.echo_uart {
                use std::io::Write;
                let _ = std::io::stdout().write_all(&[b]);
            }
            Ok(())
        } else if addr == map::SYSCON_BASE + map::SYSCON_EXIT {
            Err(StoreError::Exit(v))
        } else if addr >= map::AFE_BASE && addr < map::AFE_BASE + 32 {
            self.afe.write(addr - map::AFE_BASE, v, now);
            Ok(())
        } else if addr >= map::RESULT_BASE && addr < map::RESULT_BASE + 4 * map::RESULT_WORDS as u32 {
            self.result[((addr - map::RESULT_BASE) / 4) as usize] = v;
            Ok(())
        } else {
            Err(StoreError::Fault)
        }
    }
}
