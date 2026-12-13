//! RV32IM interpreter (+ the cycle/instret counter CSRs).
//!
//! Cycle model (rough, in-order single-issue core, ASSUMED): 1 cycle per
//! instruction, +1 for loads, +2 for taken branches and jumps, +2 for
//! multiplies, +33 for divides.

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

pub struct Cpu {
    pub x: [u32; 32],
    pub pc: u32,
    pub cycles: u64,
    pub instret: u64,
}

#[inline]
fn sext(v: u32, bits: u32) -> u32 {
    let s = 32 - bits;
    (((v << s) as i32) >> s) as u32
}

impl Cpu {
    pub fn new(pc: u32) -> Self {
        Cpu { x: [0; 32], pc, cycles: 0, instret: 0 }
    }

    #[inline]
    fn wr(&mut self, rd: usize, v: u32) {
        if rd != 0 {
            self.x[rd] = v;
        }
    }

    fn csr_read(&self, csr: u32) -> Option<u32> {
        Some(match csr {
            0xC00 | 0xC01 | 0xB00 => self.cycles as u32, // cycle, time, mcycle
            0xC80 | 0xC81 | 0xB80 => (self.cycles >> 32) as u32,
            0xC02 | 0xB02 => self.instret as u32,
            0xC82 | 0xB82 => (self.instret >> 32) as u32,
            0xF14 => 0, // mhartid
            _ => return None,
        })
    }

    /// Execute one instruction.
    pub fn step(&mut self, bus: &mut Soc) -> Result<(), Trap> {
        let pc = self.pc;
        let inst = bus.fetch(pc).ok_or(Trap::BusFault { pc, addr: pc })?;
        let opcode = inst & 0x7f;
        let rd = ((inst >> 7) & 31) as usize;
        let f3 = (inst >> 12) & 7;
        let rs1 = ((inst >> 15) & 31) as usize;
        let rs2 = ((inst >> 20) & 31) as usize;
        let f7 = inst >> 25;
        let a = self.x[rs1];
        let b = self.x[rs2];
        let imm_i = sext(inst >> 20, 12);
        let mut next = pc.wrapping_add(4);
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
                // Zicsr: only the read-only counters are implemented; writes are ignored.
                let csr = inst >> 20;
                let old = self.csr_read(csr).ok_or(illegal)?;
                self.wr(rd, old);
            }
            _ => return Err(illegal),
        }

        self.pc = next;
        self.cycles += cost;
        self.instret += 1;
        Ok(())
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

    /// Run `prog` from RAM_BASE until it falls off the end (illegal all-zero word).
    fn exec(prog: &[u32]) -> Cpu {
        let mut ram = vec![0u8; map::RAM_SIZE as usize];
        for (k, w) in prog.iter().enumerate() {
            ram[4 * k..4 * k + 4].copy_from_slice(&w.to_le_bytes());
        }
        let afe = Afe::new(Subject::default(), DeviceModel::ideal(), 0, &crate::tissue::Truth::Diffusion);
        let mut soc = Soc::new(ram, afe, [0; map::NVM_WORDS]);
        let mut cpu = Cpu::new(map::RAM_BASE);
        while cpu.step(&mut soc).is_ok() {}
        cpu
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
            addi(0, 0, 5),             // write to x0 is ignored
            addi(1, 0, -16),           // x1 = 0xfffffff0
            i(2, 1, 5, 2, 0x13),       // srli x2 = x1 >> 2
            i(0x400 | 2, 1, 5, 3, 0x13), // srai x3 = x1 >> 2 (arith)
            i(-1, 1, 3, 4, 0x13),      // sltiu x4 = x1 < 0xffffffff = 1
        ]);
        assert_eq!(cpu.x[0], 0);
        assert_eq!(cpu.x[2], 0x3fff_fffc);
        assert_eq!(cpu.x[3] as i32, -4);
        assert_eq!(cpu.x[4], 1);
    }
}
