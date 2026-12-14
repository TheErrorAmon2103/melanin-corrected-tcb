//! RISC-V interpreter: RV32IM, or RV32IMAFC (single-precision FPU, atomics,
//! compressed instructions), plus the counter CSRs, `mstatus`, `misa` and `fcsr`.
//!
//! Cycle model (rough, in-order single-issue core, ASSUMED): 1 cycle per
//! instruction, +1 for loads (integer, FP and atomic), +2 for taken branches
//! and jumps, +2 for multiplies, +33 for divides. FPU (ASSUMED, similar to a
//! Cortex-M4F): fused multiply-add 3 cycles, divide and square root 14, every
//! other FP instruction 1. A compressed instruction costs what its 32-bit
//! expansion costs.
//!
//! FP details that matter for bit-exactness follow the ISA manual: NaN results
//! are the canonical NaN, `fmin`/`fmax` order −0 below +0 and return the
//! non-NaN operand, conversions to integers saturate (NaN → largest), and the
//! fused multiply-adds round once. Only round-to-nearest-even is implemented
//! for arithmetic (compilers emit it, or the dynamic mode with `frm` = 0); a
//! static rounding mode other than RNE traps as illegal so it cannot go
//! unnoticed. Conversions to integers support all five modes. `fflags`
//! accrues NV (invalid) and DZ (divide by zero) only; OF, UF and NX are not tracked.

use crate::soc::Soc;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Trap {
    /// Firmware wrote SYSCON_EXIT.
    Exit(u32),
    Ecall { pc: u32 },
    Ebreak { pc: u32 },
    IllegalInstruction { pc: u32, inst: u32 },
    BusFault { pc: u32, addr: u32 },
}

/// Which extensions the core implements.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Isa {
    pub a: bool,
    pub f: bool,
    pub c: bool,
}

impl Isa {
    pub const RV32IM: Isa = Isa { a: false, f: false, c: false };
    pub const RV32IMAFC: Isa = Isa { a: true, f: true, c: true };

    /// The core an ELF image was built for, from its `e_flags`
    /// (EF_RISCV_RVC = 1, float ABI in bits 1–2).
    pub fn from_elf_flags(flags: u32) -> Isa {
        if flags & 0x7 != 0 {
            Isa::RV32IMAFC
        } else {
            Isa::RV32IM
        }
    }

    pub fn name(&self) -> &'static str {
        match (self.a, self.f, self.c) {
            (false, false, false) => "RV32IM",
            (true, true, true) => "RV32IMAFC",
            _ => "RV32IM+custom",
        }
    }

    fn misa(&self) -> u32 {
        let mut v = (1 << 30) | (1 << 8) | (1 << 12); // MXL = 32, I, M
        if self.a {
            v |= 1 << 0;
        }
        if self.c {
            v |= 1 << 2;
        }
        if self.f {
            v |= 1 << 5;
        }
        v
    }
}

pub struct Cpu {
    pub isa: Isa,
    pub x: [u32; 32],
    /// FP registers as raw single-precision bits.
    pub f: [u32; 32],
    pub pc: u32,
    pub cycles: u64,
    pub instret: u64,
    /// fflags (bits 0–4) and frm (bits 5–7)
    pub fcsr: u32,
    pub mstatus: u32,
    reservation: Option<u32>,
}

const MSTATUS_FS: u32 = 3 << 13;
const CANONICAL_NAN: u32 = 0x7fc0_0000;
const NV: u32 = 0x10;
const DZ: u32 = 0x08;

#[inline]
fn sext(v: u32, bits: u32) -> u32 {
    let s = 32 - bits;
    (((v << s) as i32) >> s) as u32
}

#[inline]
fn is_nan(b: u32) -> bool {
    b & 0x7f80_0000 == 0x7f80_0000 && b & 0x007f_ffff != 0
}

#[inline]
fn is_snan(b: u32) -> bool {
    is_nan(b) && b & 0x0040_0000 == 0
}

fn fclass(b: u32) -> u32 {
    let neg = b >> 31 != 0;
    let exp = (b >> 23) & 0xff;
    let man = b & 0x007f_ffff;
    let bit = match (exp, man) {
        (0xff, 0) => if neg { 0 } else { 7 },
        (0xff, _) => if is_snan(b) { 8 } else { 9 },
        (0, 0) => if neg { 3 } else { 4 },
        (0, _) => if neg { 2 } else { 5 },
        _ => if neg { 1 } else { 6 },
    };
    1 << bit
}

/// Round `v` to an integer-valued f64 in rounding mode `rm` (0 RNE, 1 RTZ, 2 RDN, 3 RUP, 4 RMM).
fn round_rm(v: f64, rm: u32) -> f64 {
    match rm {
        0 => v.round_ties_even(),
        1 => v.trunc(),
        2 => v.floor(),
        3 => v.ceil(),
        _ => v.round(),
    }
}

// ------------------------------------------------------------ encoders --
// Used to expand compressed instructions into their 32-bit equivalents.

fn enc_r(f7: u32, rs2: u32, rs1: u32, f3: u32, rd: u32, op: u32) -> u32 {
    (f7 << 25) | (rs2 << 20) | (rs1 << 15) | (f3 << 12) | (rd << 7) | op
}
fn enc_i(imm: u32, rs1: u32, f3: u32, rd: u32, op: u32) -> u32 {
    ((imm & 0xfff) << 20) | (rs1 << 15) | (f3 << 12) | (rd << 7) | op
}
fn enc_s(imm: u32, rs2: u32, rs1: u32, f3: u32, op: u32) -> u32 {
    (((imm >> 5) & 0x7f) << 25) | (rs2 << 20) | (rs1 << 15) | (f3 << 12) | ((imm & 0x1f) << 7) | op
}
fn enc_b(imm: u32, rs2: u32, rs1: u32, f3: u32) -> u32 {
    (((imm >> 12) & 1) << 31)
        | (((imm >> 5) & 0x3f) << 25)
        | (rs2 << 20)
        | (rs1 << 15)
        | (f3 << 12)
        | (((imm >> 1) & 0xf) << 8)
        | (((imm >> 11) & 1) << 7)
        | 0x63
}
fn enc_j(imm: u32, rd: u32) -> u32 {
    (((imm >> 20) & 1) << 31) | (((imm >> 1) & 0x3ff) << 21) | (((imm >> 11) & 1) << 20) | (((imm >> 12) & 0xff) << 12) | (rd << 7) | 0x6f
}

#[inline]
fn bit(h: u32, i: u32) -> u32 {
    (h >> i) & 1
}
#[inline]
fn bits(h: u32, hi: u32, lo: u32) -> u32 {
    (h >> lo) & ((1 << (hi - lo + 1)) - 1)
}

/// Expand a 16-bit RV32C (+ RV32FC) instruction to the 32-bit instruction
/// it stands for. `None` for reserved, illegal or RV64/D-only encodings.
pub fn expand_compressed(h: u32) -> Option<u32> {
    let f3 = h >> 13;
    let rdp = 8 + bits(h, 4, 2); // rd' / rs2'
    let rs1p = 8 + bits(h, 9, 7);
    let rd = bits(h, 11, 7);
    let rs2 = bits(h, 6, 2);
    let imm6 = sext((bit(h, 12) << 5) | bits(h, 6, 2), 6);
    // c.lw / c.sw / c.flw / c.fsw offset
    let off_w = (bits(h, 12, 10) << 3) | (bit(h, 6) << 2) | (bit(h, 5) << 6);
    match (h & 3, f3) {
        (0, 0) => {
            let nzuimm = (bits(h, 12, 11) << 4) | (bits(h, 10, 7) << 6) | (bit(h, 6) << 2) | (bit(h, 5) << 3);
            if nzuimm == 0 {
                return None; // includes the all-zero illegal instruction
            }
            Some(enc_i(nzuimm, 2, 0, rdp, 0x13)) // c.addi4spn
        }
        (0, 2) => Some(enc_i(off_w, rs1p, 2, rdp, 0x03)), // c.lw
        (0, 3) => Some(enc_i(off_w, rs1p, 2, rdp, 0x07)), // c.flw
        (0, 6) => Some(enc_s(off_w, rdp, rs1p, 2, 0x23)), // c.sw
        (0, 7) => Some(enc_s(off_w, rdp, rs1p, 2, 0x27)), // c.fsw
        (1, 0) => Some(enc_i(imm6, rd, 0, rd, 0x13)),     // c.addi / c.nop
        (1, 1) | (1, 5) => {
            let imm = (bit(h, 12) << 11)
                | (bit(h, 11) << 4)
                | (bits(h, 10, 9) << 8)
                | (bit(h, 8) << 10)
                | (bit(h, 7) << 6)
                | (bit(h, 6) << 7)
                | (bits(h, 5, 3) << 1)
                | (bit(h, 2) << 5);
            Some(enc_j(sext(imm, 12), if f3 == 1 { 1 } else { 0 })) // c.jal / c.j
        }
        (1, 2) => Some(enc_i(imm6, 0, 0, rd, 0x13)), // c.li
        (1, 3) => {
            if rd == 2 {
                let imm = (bit(h, 12) << 9) | (bit(h, 6) << 4) | (bit(h, 5) << 6) | (bits(h, 4, 3) << 7) | (bit(h, 2) << 5);
                if imm == 0 {
                    return None;
                }
                Some(enc_i(sext(imm, 10), 2, 0, 2, 0x13)) // c.addi16sp
            } else {
                let imm = (bit(h, 12) << 17) | (bits(h, 6, 2) << 12);
                if imm == 0 {
                    return None;
                }
                Some((sext(imm, 18) & 0xffff_f000) | (rd << 7) | 0x37) // c.lui
            }
        }
        (1, 4) => {
            let shamt = bits(h, 6, 2);
            match bits(h, 11, 10) {
                0 if bit(h, 12) == 0 => Some(enc_i(shamt, rs1p, 5, rs1p, 0x13)), // c.srli
                1 if bit(h, 12) == 0 => Some(enc_i(0x400 | shamt, rs1p, 5, rs1p, 0x13)), // c.srai
                2 => Some(enc_i(imm6, rs1p, 7, rs1p, 0x13)), // c.andi
                3 if bit(h, 12) == 0 => {
                    let (f7, op3) = match bits(h, 6, 5) {
                        0 => (0x20, 0), // c.sub
                        1 => (0, 4),    // c.xor
                        2 => (0, 6),    // c.or
                        _ => (0, 7),    // c.and
                    };
                    Some(enc_r(f7, rdp, rs1p, op3, rs1p, 0x33))
                }
                _ => None,
            }
        }
        (1, 6) | (1, 7) => {
            let imm = (bit(h, 12) << 8) | (bits(h, 11, 10) << 3) | (bits(h, 6, 5) << 6) | (bits(h, 4, 3) << 1) | (bit(h, 2) << 5);
            Some(enc_b(sext(imm, 9), 0, rs1p, if f3 == 6 { 0 } else { 1 })) // c.beqz / c.bnez
        }
        (2, 0) if bit(h, 12) == 0 => Some(enc_i(rs2, rd, 1, rd, 0x13)), // c.slli
        (2, 2) | (2, 3) => {
            let off = (bit(h, 12) << 5) | (bits(h, 6, 4) << 2) | (bits(h, 3, 2) << 6);
            if f3 == 2 && rd == 0 {
                return None;
            }
            Some(enc_i(off, 2, 2, rd, if f3 == 2 { 0x03 } else { 0x07 })) // c.lwsp / c.flwsp
        }
        (2, 4) => match (bit(h, 12), rd, rs2) {
            (0, 0, 0) => None,
            (0, _, 0) => Some(enc_i(0, rd, 0, 0, 0x67)),      // c.jr
            (0, _, _) => Some(enc_r(0, rs2, 0, 0, rd, 0x33)), // c.mv
            (1, 0, 0) => Some(0x0010_0073),                   // c.ebreak
            (1, _, 0) => Some(enc_i(0, rd, 0, 1, 0x67)),      // c.jalr
            _ => Some(enc_r(0, rs2, rd, 0, rd, 0x33)),        // c.add
        },
        (2, 6) | (2, 7) => {
            let off = (bits(h, 12, 9) << 2) | (bits(h, 8, 7) << 6);
            Some(enc_s(off, rs2, 2, 2, if f3 == 6 { 0x23 } else { 0x27 })) // c.swsp / c.fswsp
        }
        _ => None,
    }
}

impl Cpu {
    pub fn new(pc: u32) -> Self {
        Self::with_isa(pc, Isa::RV32IM)
    }

    pub fn with_isa(pc: u32, isa: Isa) -> Self {
        Cpu { isa, x: [0; 32], f: [0; 32], pc, cycles: 0, instret: 0, fcsr: 0, mstatus: 0, reservation: None }
    }

    #[inline]
    fn wr(&mut self, rd: usize, v: u32) {
        if rd != 0 {
            self.x[rd] = v;
        }
    }

    #[inline]
    fn fwr(&mut self, rd: usize, v: u32) {
        self.f[rd] = v;
        self.mstatus |= MSTATUS_FS; // dirty
    }

    fn fpu_on(&self) -> bool {
        self.isa.f && self.mstatus & MSTATUS_FS != 0
    }

    fn csr_read(&self, csr: u32) -> Option<u32> {
        Some(match csr {
            0xC00 | 0xC01 | 0xB00 => self.cycles as u32, // cycle, time, mcycle
            0xC80 | 0xC81 | 0xB80 => (self.cycles >> 32) as u32,
            0xC02 | 0xB02 => self.instret as u32,
            0xC82 | 0xB82 => (self.instret >> 32) as u32,
            0xF14 => 0, // mhartid
            0x300 => self.mstatus,
            0x301 => self.isa.misa(),
            0x001 if self.fpu_on() => self.fcsr & 0x1f,
            0x002 if self.fpu_on() => (self.fcsr >> 5) & 7,
            0x003 if self.fpu_on() => self.fcsr & 0xff,
            _ => return None,
        })
    }

    /// Write a CSR. Counters, mhartid and misa ignore writes; of mstatus only FS is implemented.
    fn csr_write(&mut self, csr: u32, v: u32) {
        match csr {
            0x300 => {
                if self.isa.f {
                    self.mstatus = v & MSTATUS_FS;
                }
            }
            0x001 => {
                self.fcsr = (self.fcsr & !0x1f) | (v & 0x1f);
                self.mstatus |= MSTATUS_FS;
            }
            0x002 => {
                self.fcsr = (self.fcsr & 0x1f) | ((v & 7) << 5);
                self.mstatus |= MSTATUS_FS;
            }
            0x003 => {
                self.fcsr = v & 0xff;
                self.mstatus |= MSTATUS_FS;
            }
            _ => {}
        }
    }

    /// Effective rounding mode of an FP instruction, or None if invalid.
    fn rm(&self, f3: u32) -> Option<u32> {
        let rm = if f3 == 7 { (self.fcsr >> 5) & 7 } else { f3 };
        if rm <= 4 {
            Some(rm)
        } else {
            None
        }
    }

    /// Box an arithmetic result: canonical NaN, and NV if the operation was
    /// invalid (NaN out of non-NaN inputs) or an input was signalling.
    fn farith(&mut self, inputs: &[u32], v: f32) -> u32 {
        if inputs.iter().any(|&b| is_snan(b)) || (v.is_nan() && !inputs.iter().any(|&b| is_nan(b))) {
            self.fcsr |= NV;
        }
        if v.is_nan() {
            CANONICAL_NAN
        } else {
            v.to_bits()
        }
    }

    fn fminmax(&mut self, a: u32, b: u32, max: bool) -> u32 {
        if is_snan(a) || is_snan(b) {
            self.fcsr |= NV;
        }
        match (is_nan(a), is_nan(b)) {
            (true, true) => CANONICAL_NAN,
            (true, false) => b,
            (false, true) => a,
            _ => {
                let (x, y) = (f32::from_bits(a), f32::from_bits(b));
                if x == y {
                    // ±0 (or identical values): −0 < +0
                    let a_neg = a >> 31 != 0;
                    if a_neg != max {
                        a
                    } else {
                        b
                    }
                } else if (x < y) != max {
                    a
                } else {
                    b
                }
            }
        }
    }

    /// fcvt.w.s / fcvt.wu.s
    fn fcvt_to_int(&mut self, a: u32, rm: u32, unsigned: bool) -> u32 {
        if is_nan(a) {
            self.fcsr |= NV;
            return if unsigned { u32::MAX } else { i32::MAX as u32 };
        }
        let v = round_rm(f32::from_bits(a) as f64, rm);
        let (lo, hi) = if unsigned { (0.0, u32::MAX as f64) } else { (i32::MIN as f64, i32::MAX as f64) };
        if v < lo {
            self.fcsr |= NV;
            if unsigned {
                0
            } else {
                i32::MIN as u32
            }
        } else if v > hi {
            self.fcsr |= NV;
            if unsigned {
                u32::MAX
            } else {
                i32::MAX as u32
            }
        } else if unsigned {
            v as u32
        } else {
            v as i32 as u32
        }
    }

    /// Execute one instruction.
    pub fn step(&mut self, bus: &mut Soc) -> Result<(), Trap> {
        let pc = self.pc;
        let lo = bus.fetch16(pc).ok_or(Trap::BusFault { pc, addr: pc })?;
        let (inst, len) = if lo & 3 != 3 {
            if !self.isa.c {
                return Err(Trap::IllegalInstruction { pc, inst: lo });
            }
            (expand_compressed(lo).ok_or(Trap::IllegalInstruction { pc, inst: lo })?, 2)
        } else {
            if !self.isa.c && pc & 3 != 0 {
                return Err(Trap::BusFault { pc, addr: pc });
            }
            let hi = bus.fetch16(pc.wrapping_add(2)).ok_or(Trap::BusFault { pc, addr: pc })?;
            (lo | (hi << 16), 4)
        };
        self.execute(bus, pc, inst, len)
    }

    fn execute(&mut self, bus: &mut Soc, pc: u32, inst: u32, len: u32) -> Result<(), Trap> {
        let opcode = inst & 0x7f;
        let rd = ((inst >> 7) & 31) as usize;
        let f3 = (inst >> 12) & 7;
        let rs1 = ((inst >> 15) & 31) as usize;
        let rs2 = ((inst >> 20) & 31) as usize;
        let f7 = inst >> 25;
        let a = self.x[rs1];
        let b = self.x[rs2];
        let imm_i = sext(inst >> 20, 12);
        let mut next = pc.wrapping_add(len);
        let mut cost = 1u64;
        let illegal = Trap::IllegalInstruction { pc, inst };

        match opcode {
            0x37 => self.wr(rd, inst & 0xffff_f000), // LUI
            0x17 => self.wr(rd, pc.wrapping_add(inst & 0xffff_f000)), // AUIPC
            0x6f => {
                // JAL
                let imm = ((inst >> 31) << 20) | (inst & 0x000f_f000) | (((inst >> 20) & 1) << 11) | (((inst >> 21) & 0x3ff) << 1);
                self.wr(rd, next);
                next = pc.wrapping_add(sext(imm, 21));
                cost += 2;
            }
            0x67 => {
                // JALR
                if f3 != 0 {
                    return Err(illegal);
                }
                let target = a.wrapping_add(imm_i) & !1;
                self.wr(rd, next);
                next = target;
                cost += 2;
            }
            0x63 => {
                // BRANCH
                let imm = ((inst >> 31) << 12) | (((inst >> 7) & 1) << 11) | (((inst >> 25) & 0x3f) << 5) | (((inst >> 8) & 0xf) << 1);
                let taken = match f3 {
                    0 => a == b,
                    1 => a != b,
                    4 => (a as i32) < (b as i32),
                    5 => (a as i32) >= (b as i32),
                    6 => a < b,
                    7 => a >= b,
                    _ => return Err(illegal),
                };
                if taken {
                    next = pc.wrapping_add(sext(imm, 13));
                    cost += 2;
                }
            }
            0x03 => {
                // LOAD
                let addr = a.wrapping_add(imm_i);
                let (size, signed) = match f3 {
                    0 => (1, true),
                    1 => (2, true),
                    2 => (4, false),
                    4 => (1, false),
                    5 => (2, false),
                    _ => return Err(illegal),
                };
                let v = bus.load(addr, size, self.cycles).ok_or(Trap::BusFault { pc, addr })?;
                let v = if signed { sext(v, size * 8) } else { v };
                self.wr(rd, v);
                cost += 1;
            }
            0x23 => {
                // STORE
                let imm = sext(((inst >> 25) << 5) | ((inst >> 7) & 0x1f), 12);
                let addr = a.wrapping_add(imm);
                let size = match f3 {
                    0 => 1,
                    1 => 2,
                    2 => 4,
                    _ => return Err(illegal),
                };
                bus.store(addr, size, b, self.cycles).map_err(|e| match e {
                    crate::soc::StoreError::Fault => Trap::BusFault { pc, addr },
                    crate::soc::StoreError::Exit(c) => Trap::Exit(c),
                })?;
            }
            0x13 => {
                // OP-IMM
                let shamt = (inst >> 20) & 31;
                let v = match f3 {
                    0 => a.wrapping_add(imm_i),
                    2 => ((a as i32) < (imm_i as i32)) as u32,
                    3 => (a < imm_i) as u32,
                    4 => a ^ imm_i,
                    6 => a | imm_i,
                    7 => a & imm_i,
                    1 if f7 == 0 => a << shamt,
                    5 if f7 == 0 => a >> shamt,
                    5 if f7 == 0x20 => ((a as i32) >> shamt) as u32,
                    _ => return Err(illegal),
                };
                self.wr(rd, v);
            }
            0x33 => {
                // OP
                let v = match (f7, f3) {
                    (0, 0) => a.wrapping_add(b),
                    (0x20, 0) => a.wrapping_sub(b),
                    (0, 1) => a << (b & 31),
                    (0, 2) => ((a as i32) < (b as i32)) as u32,
                    (0, 3) => (a < b) as u32,
                    (0, 4) => a ^ b,
                    (0, 5) => a >> (b & 31),
                    (0x20, 5) => ((a as i32) >> (b & 31)) as u32,
                    (0, 6) => a | b,
                    (0, 7) => a & b,
                    (1, f) => {
                        // M extension
                        cost += if f < 4 { 2 } else { 33 };
                        match f {
                            0 => a.wrapping_mul(b),
                            1 => ((a as i32 as i64 * b as i32 as i64) >> 32) as u32,
                            2 => ((a as i32 as i128 * b as u128 as i128) >> 32) as u32,
                            3 => ((a as u64 * b as u64) >> 32) as u32,
                            4 => {
                                let (x, y) = (a as i32, b as i32);
                                if y == 0 {
                                    u32::MAX
                                } else {
                                    x.wrapping_div(y) as u32
                                }
                            }
                            5 => {
                                if b == 0 {
                                    u32::MAX
                                } else {
                                    a / b
                                }
                            }
                            6 => {
                                let (x, y) = (a as i32, b as i32);
                                if y == 0 {
                                    a
                                } else {
                                    x.wrapping_rem(y) as u32
                                }
                            }
                            _ => {
                                if b == 0 {
                                    a
                                } else {
                                    a % b
                                }
                            }
                        }
                    }
                    _ => return Err(illegal),
                };
                self.wr(rd, v);
            }
            0x2f => {
                // A extension (single hart: LR/SC succeed unless the reservation was lost)
                if !self.isa.a || f3 != 2 {
                    return Err(illegal);
                }
                if a & 3 != 0 {
                    return Err(Trap::BusFault { pc, addr: a });
                }
                let store = |bus: &mut Soc, v: u32, cycles: u64| {
                    bus.store(a, 4, v, cycles).map_err(|e| match e {
                        crate::soc::StoreError::Fault => Trap::BusFault { pc, addr: a },
                        crate::soc::StoreError::Exit(c) => Trap::Exit(c),
                    })
                };
                cost += 1;
                match inst >> 27 {
                    0x02 => {
                        // LR.W
                        if rs2 != 0 {
                            return Err(illegal);
                        }
                        let v = bus.load(a, 4, self.cycles).ok_or(Trap::BusFault { pc, addr: a })?;
                        self.reservation = Some(a);
                        self.wr(rd, v);
                    }
                    0x03 => {
                        // SC.W
                        if self.reservation == Some(a) {
                            store(bus, b, self.cycles)?;
                            self.wr(rd, 0);
                        } else {
                            self.wr(rd, 1);
                        }
                        self.reservation = None;
                    }
                    op => {
                        let old = bus.load(a, 4, self.cycles).ok_or(Trap::BusFault { pc, addr: a })?;
                        let new = match op {
                            0x01 => b,
                            0x00 => old.wrapping_add(b),
                            0x04 => old ^ b,
                            0x0c => old & b,
                            0x08 => old | b,
                            0x10 => (old as i32).min(b as i32) as u32,
                            0x14 => (old as i32).max(b as i32) as u32,
                            0x18 => old.min(b),
                            0x1c => old.max(b),
                            _ => return Err(illegal),
                        };
                        store(bus, new, self.cycles)?;
                        self.wr(rd, old);
                    }
                }
            }
            0x07 | 0x27 | 0x43 | 0x47 | 0x4b | 0x4f | 0x53 => {
                if !self.fpu_on() {
                    return Err(illegal);
                }
                cost = self.execute_fp(bus, pc, inst)?;
            }
            0x0f => {} // FENCE / FENCE.I: no caches, nothing to do
            0x73 => {
                // SYSTEM
                if f3 == 0 {
                    return match inst {
                        0x0000_0073 => Err(Trap::Ecall { pc }),
                        0x0010_0073 => Err(Trap::Ebreak { pc }),
                        _ => Err(illegal),
                    };
                }
                if f3 == 4 {
                    return Err(illegal);
                }
                // Zicsr
                let csr = inst >> 20;
                let old = self.csr_read(csr).ok_or(illegal.clone())?;
                let src = if f3 >= 5 { rs1 as u32 } else { a }; // zimm or rs1
                let new = match f3 & 3 {
                    1 => Some(src),
                    2 if rs1 != 0 => Some(old | src),
                    3 if rs1 != 0 => Some(old & !src),
                    _ => None,
                };
                if let Some(v) = new {
                    self.csr_write(csr, v);
                }
                self.wr(rd, old);
            }
            _ => return Err(illegal),
        }

        self.pc = next;
        self.cycles += cost;
        self.instret += 1;
        Ok(())
    }

    /// F extension. Returns the instruction's cycle cost.
    fn execute_fp(&mut self, bus: &mut Soc, pc: u32, inst: u32) -> Result<u64, Trap> {
        let opcode = inst & 0x7f;
        let rd = ((inst >> 7) & 31) as usize;
        let f3 = (inst >> 12) & 7;
        let rs1 = ((inst >> 15) & 31) as usize;
        let rs2 = ((inst >> 20) & 31) as usize;
        let rs3 = (inst >> 27) as usize;
        let illegal = Trap::IllegalInstruction { pc, inst };
        let (fa, fb, fc) = (self.f[rs1], self.f[rs2], self.f[rs3]);
        let (xa, xb, xc) = (f32::from_bits(fa), f32::from_bits(fb), f32::from_bits(fc));
        // Arithmetic is implemented for round-to-nearest-even only.
        let rne = |cpu: &Cpu| -> Result<(), Trap> {
            match cpu.rm(f3) {
                Some(0) => Ok(()),
                _ => Err(Trap::IllegalInstruction { pc, inst }),
            }
        };
        match opcode {
            0x07 => {
                // FLW
                if f3 != 2 {
                    return Err(illegal);
                }
                let addr = self.x[rs1].wrapping_add(sext(inst >> 20, 12));
                let v = bus.load(addr, 4, self.cycles).ok_or(Trap::BusFault { pc, addr })?;
                self.fwr(rd, v);
                Ok(2)
            }
            0x27 => {
                // FSW
                if f3 != 2 {
                    return Err(illegal);
                }
                let imm = sext(((inst >> 25) << 5) | ((inst >> 7) & 0x1f), 12);
                let addr = self.x[rs1].wrapping_add(imm);
                bus.store(addr, 4, fb, self.cycles).map_err(|e| match e {
                    crate::soc::StoreError::Fault => Trap::BusFault { pc, addr },
                    crate::soc::StoreError::Exit(c) => Trap::Exit(c),
                })?;
                Ok(1)
            }
            0x43 | 0x47 | 0x4b | 0x4f => {
                if (inst >> 25) & 3 != 0 {
                    return Err(illegal); // only fmt = S
                }
                rne(self)?;
                let v = match opcode {
                    0x43 => xa.mul_add(xb, xc),    // fmadd
                    0x47 => xa.mul_add(xb, -xc),   // fmsub
                    0x4b => (-xa).mul_add(xb, xc), // fnmsub
                    _ => (-xa).mul_add(xb, -xc),   // fnmadd
                };
                let r = self.farith(&[fa, fb, fc], v);
                self.fwr(rd, r);
                Ok(3)
            }
            _ => {
                // OP-FP
                let f7 = inst >> 25;
                let mut cost = 1;
                match f7 {
                    0x00 | 0x04 | 0x08 | 0x0c => {
                        rne(self)?;
                        let v = match f7 {
                            0x00 => xa + xb,
                            0x04 => xa - xb,
                            0x08 => xa * xb,
                            _ => {
                                cost = 14;
                                if xb == 0.0 && xa.is_finite() && xa != 0.0 {
                                    self.fcsr |= DZ;
                                }
                                xa / xb
                            }
                        };
                        let r = self.farith(&[fa, fb], v);
                        self.fwr(rd, r);
                    }
                    0x2c if rs2 == 0 => {
                        rne(self)?;
                        cost = 14;
                        let r = self.farith(&[fa], xa.sqrt());
                        self.fwr(rd, r);
                    }
                    0x10 => {
                        let sign = match f3 {
                            0 => fb & 0x8000_0000,
                            1 => !fb & 0x8000_0000,
                            2 => (fa ^ fb) & 0x8000_0000,
                            _ => return Err(illegal),
                        };
                        self.fwr(rd, (fa & 0x7fff_ffff) | sign);
                    }
                    0x14 if f3 <= 1 => {
                        let r = self.fminmax(fa, fb, f3 == 1);
                        self.fwr(rd, r);
                    }
                    0x60 if rs2 <= 1 => {
                        let rm = self.rm(f3).ok_or(illegal.clone())?;
                        let v = self.fcvt_to_int(fa, rm, rs2 == 1);
                        self.wr(rd, v);
                    }
                    0x70 if rs2 == 0 && f3 == 0 => self.wr(rd, fa), // fmv.x.w
                    0x70 if rs2 == 0 && f3 == 1 => self.wr(rd, fclass(fa)),
                    0x50 => {
                        let any_nan = is_nan(fa) || is_nan(fb);
                        let v = match f3 {
                            2 => {
                                if is_snan(fa) || is_snan(fb) {
                                    self.fcsr |= NV;
                                }
                                !any_nan && xa == xb
                            }
                            1 | 0 => {
                                if any_nan {
                                    self.fcsr |= NV;
                                }
                                !any_nan && if f3 == 1 { xa < xb } else { xa <= xb }
                            }
                            _ => return Err(illegal),
                        };
                        self.wr(rd, v as u32);
                    }
                    0x68 if rs2 <= 1 => {
                        rne(self)?;
                        let x = self.x[rs1];
                        let v = if rs2 == 0 { x as i32 as f32 } else { x as f32 };
                        self.fwr(rd, v.to_bits());
                    }
                    0x78 if rs2 == 0 && f3 == 0 => {
                        let x = self.x[rs1];
                        self.fwr(rd, x); // fmv.w.x
                    }
                    _ => return Err(illegal),
                }
                Ok(cost)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::soc::{Afe, DeviceModel};
    use crate::tissue::Subject;
    use tcb_core::hw::map;

    fn r(f7: u32, rs2: u32, rs1: u32, f3: u32, rd: u32, op: u32) -> u32 {
        (f7 << 25) | (rs2 << 20) | (rs1 << 15) | (f3 << 12) | (rd << 7) | op
    }
    fn i(imm: i32, rs1: u32, f3: u32, rd: u32, op: u32) -> u32 {
        ((imm as u32 & 0xfff) << 20) | (rs1 << 15) | (f3 << 12) | (rd << 7) | op
    }
    fn addi(rd: u32, rs1: u32, imm: i32) -> u32 {
        i(imm, rs1, 0, rd, 0x13)
    }
    fn lui(rd: u32, v: u32) -> u32 {
        (v & 0xffff_f000) | (rd << 7) | 0x37
    }
    /// x[rd] = v (two instructions)
    fn li(rd: u32, v: u32) -> [u32; 2] {
        let lo = sext(v & 0xfff, 12);
        [lui(rd, v.wrapping_sub(lo)), addi(rd, rd, lo as i32)]
    }
    fn fmv_w_x(fd: u32, rs1: u32) -> u32 {
        r(0x78, 0, rs1, 0, fd, 0x53)
    }
    fn fmv_x_w(rd: u32, fs1: u32) -> u32 {
        r(0x70, 0, fs1, 0, rd, 0x53)
    }
    /// csrrs x0, mstatus, x[rs] (enable the FPU when x[rs] = 1 << 13)
    fn csrs_mstatus(rs: u32) -> u32 {
        i(0x300, rs, 2, 0, 0x73)
    }

    /// Run `prog` (32-bit words) from RAM_BASE until it falls off the end (illegal all-zero word).
    fn exec_isa(prog: &[u32], isa: Isa) -> Cpu {
        let mut ram = vec![0u8; map::RAM_SIZE as usize];
        for (k, w) in prog.iter().enumerate() {
            ram[4 * k..4 * k + 4].copy_from_slice(&w.to_le_bytes());
        }
        let afe = Afe::new(Subject::default(), DeviceModel::ideal(), 0, &crate::tissue::Truth::Diffusion);
        let mut soc = Soc::new(ram, afe, [0; map::NVM_WORDS]);
        let mut cpu = Cpu::with_isa(map::RAM_BASE, isa);
        while cpu.step(&mut soc).is_ok() {}
        cpu
    }

    fn exec(prog: &[u32]) -> Cpu {
        exec_isa(prog, Isa::RV32IM)
    }

    #[test]
    fn m_extension_edge_cases_follow_the_spec() {
        let cpu = exec(&[
            addi(1, 0, -7),
            addi(2, 0, 2),
            r(1, 2, 1, 4, 3, 0x33), // div  x3 = -7 / 2   = -3
            r(1, 2, 1, 6, 4, 0x33), // rem  x4 = -7 % 2   = -1
            r(1, 0, 1, 5, 5, 0x33), // divu x5 = x1 / 0   = 0xffffffff
            r(1, 0, 1, 7, 6, 0x33), // remu x6 = x1 % 0   = x1
            0x8000_03b7,            // lui  x7 = 0x80000000 (i32::MIN)
            addi(8, 0, -1),
            r(1, 8, 7, 4, 9, 0x33),  // div  x9  = MIN / -1 = MIN (overflow)
            r(1, 8, 7, 6, 10, 0x33), // rem  x10 = MIN % -1 = 0
            r(1, 1, 1, 1, 11, 0x33), // mulh x11 = hi(-7 * -7) = 0
            r(1, 1, 7, 3, 12, 0x33), // mulhu x12 = hi(0x80000000 * 0xfffffff9)
        ]);
        assert_eq!(cpu.x[3] as i32, -3);
        assert_eq!(cpu.x[4] as i32, -1);
        assert_eq!(cpu.x[5], u32::MAX);
        assert_eq!(cpu.x[6], (-7i32) as u32);
        assert_eq!(cpu.x[9], 0x8000_0000);
        assert_eq!(cpu.x[10], 0);
        assert_eq!(cpu.x[11], 0);
        assert_eq!(cpu.x[12], ((0x8000_0000u64 * 0xffff_fff9u64) >> 32) as u32);
    }

    #[test]
    fn x0_is_hardwired_and_shifts_work() {
        let cpu = exec(&[
            addi(0, 0, 5),               // write to x0 is ignored
            addi(1, 0, -16),             // x1 = 0xfffffff0
            i(2, 1, 5, 2, 0x13),         // srli x2 = x1 >> 2
            i(0x400 | 2, 1, 5, 3, 0x13), // srai x3 = x1 >> 2 (arith)
            i(-1, 1, 3, 4, 0x13),        // sltiu x4 = x1 < 0xffffffff = 1
        ]);
        assert_eq!(cpu.x[0], 0);
        assert_eq!(cpu.x[2], 0x3fff_fffc);
        assert_eq!(cpu.x[3] as i32, -4);
        assert_eq!(cpu.x[4], 1);
    }

    /// Enable the FPU, load f1, f2, ... from bit patterns, run `ops`.
    fn fp_prog(vals: &[u32], ops: &[u32]) -> Cpu {
        let mut p = Vec::new();
        p.extend(li(5, 1 << 13));
        p.push(csrs_mstatus(5));
        for (k, &v) in vals.iter().enumerate() {
            p.extend(li(6, v));
            p.push(fmv_w_x(k as u32 + 1, 6));
        }
        p.extend_from_slice(ops);
        exec_isa(&p, Isa::RV32IMAFC)
    }

    #[test]
    fn fpu_is_off_until_mstatus_fs_is_set() {
        let cpu = exec_isa(&[addi(1, 0, 1), fmv_w_x(1, 1), addi(2, 0, 7)], Isa::RV32IMAFC);
        assert_eq!(cpu.x[2], 0, "FP instruction must trap while mstatus.FS = Off");
        let cpu = exec_isa(&[addi(1, 0, 1), fmv_w_x(1, 1), addi(2, 0, 7)], Isa::RV32IM);
        assert_eq!(cpu.x[2], 0, "no F on an RV32IM core");
    }

    #[test]
    fn fp_conversions_saturate_and_round_per_mode() {
        let nan = 0x7fc0_0000;
        let big = 3.0e9f32.to_bits();
        let m25 = (-2.5f32).to_bits();
        let cpu = fp_prog(
            &[nan, big, m25],
            &[
                r(0x60, 0, 1, 1, 10, 0x53), // fcvt.w.s  x10 = NaN  (rtz) → i32::MAX
                r(0x60, 0, 2, 1, 11, 0x53), // fcvt.w.s  x11 = 3e9  → i32::MAX
                r(0x60, 1, 3, 1, 12, 0x53), // fcvt.wu.s x12 = -2.5 → 0
                r(0x60, 0, 3, 0, 13, 0x53), // fcvt.w.s  x13 = -2.5 rne → -2
                r(0x60, 0, 3, 4, 14, 0x53), // fcvt.w.s  x14 = -2.5 rmm → -3
                r(0x60, 0, 3, 2, 15, 0x53), // fcvt.w.s  x15 = -2.5 rdn → -3
                r(0x60, 0, 3, 3, 16, 0x53), // fcvt.w.s  x16 = -2.5 rup → -2
                i(0x001, 0, 2, 17, 0x73),   // csrr x17, fflags
            ],
        );
        assert_eq!(cpu.x[10], i32::MAX as u32);
        assert_eq!(cpu.x[11], i32::MAX as u32);
        assert_eq!(cpu.x[12], 0);
        assert_eq!(cpu.x[13] as i32, -2);
        assert_eq!(cpu.x[14] as i32, -3);
        assert_eq!(cpu.x[15] as i32, -3);
        assert_eq!(cpu.x[16] as i32, -2);
        assert_eq!(cpu.x[17] & NV, NV);
    }

    #[test]
    fn fp_min_max_nan_and_signed_zero() {
        let pz = 0.0f32.to_bits();
        let nz = (-0.0f32).to_bits();
        let qnan = 0x7fc0_0001; // non-canonical quiet NaN
        let cpu = fp_prog(
            &[pz, nz, qnan],
            &[
                r(0x14, 2, 1, 0, 4, 0x53), // fmin f4 = min(+0, -0) = -0
                r(0x14, 2, 1, 1, 5, 0x53), // fmax f5 = max(+0, -0) = +0
                r(0x14, 1, 3, 0, 6, 0x53), // fmin f6 = min(NaN, +0) = +0
                r(0x00, 3, 1, 7, 7, 0x53), // fadd f7 = +0 + NaN = canonical NaN
                fmv_x_w(10, 4),
                fmv_x_w(11, 5),
                fmv_x_w(12, 6),
                fmv_x_w(13, 7),
                r(0x70, 0, 2, 1, 14, 0x53), // fclass(-0) = bit 3
                r(0x50, 1, 3, 2, 15, 0x53), // feq(NaN, +0) = 0
            ],
        );
        assert_eq!(cpu.x[10], nz);
        assert_eq!(cpu.x[11], pz);
        assert_eq!(cpu.x[12], pz);
        assert_eq!(cpu.x[13], CANONICAL_NAN);
        assert_eq!(cpu.x[14], 1 << 3);
        assert_eq!(cpu.x[15], 0);
    }

    #[test]
    fn fused_multiply_add_rounds_once() {
        // a·b + c with a = b = 1 + 2^-12, c = -(1 + 2^-11): exact result 2^-24,
        // which a separately rounded multiply would lose (a·b rounds to 1 + 2^-11).
        let a = (1.0f32 + 2f32.powi(-12)).to_bits();
        let c = (-(1.0f32 + 2f32.powi(-11))).to_bits();
        let fmadd = (3 << 27) | (2 << 20) | (1 << 15) | (7 << 12) | (4 << 7) | 0x43; // fmadd.s f4, f1, f2, f3
        let cpu = fp_prog(&[a, a, c], &[fmadd, fmv_x_w(10, 4)]);
        assert_eq!(f32::from_bits(cpu.x[10]), 2f32.powi(-24));
    }

    #[test]
    fn compressed_expansions_of_hand_encoded_examples() {
        // Encodings from the RISC-V ISA manual's compressed tables, checked by hand.
        assert_eq!(expand_compressed(0x4501), Some(addi(10, 0, 0))); // c.li a0, 0
        assert_eq!(expand_compressed(0x0505), Some(addi(10, 10, 1))); // c.addi a0, 1
        assert_eq!(expand_compressed(0x8082), Some(i(0, 1, 0, 0, 0x67))); // c.jr ra (ret)
        assert_eq!(expand_compressed(0x852e), Some(r(0, 11, 0, 0, 10, 0x33))); // c.mv a0, a1
        assert_eq!(expand_compressed(0x1141), Some(addi(2, 2, -16))); // c.addi sp, -16
        assert_eq!(expand_compressed(0x0000), None); // defined illegal
    }

    #[test]
    fn misa_reports_the_extensions() {
        let cpu = exec_isa(&[i(0x301, 0, 2, 10, 0x73)], Isa::RV32IMAFC);
        assert_eq!(cpu.x[10], (1 << 30) | (1 << 8) | (1 << 12) | 1 | (1 << 2) | (1 << 5));
    }
}
