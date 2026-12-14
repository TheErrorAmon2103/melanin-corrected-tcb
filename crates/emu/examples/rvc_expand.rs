//! Read 16-bit compressed instructions (hex, one per line) on stdin and print
//! their 32-bit expansions (hex). Used to cross-check `cpu::expand_compressed`
//! against LLVM's disassembler (see docs/verification.md).
use std::io::BufRead;
fn main() {
    for line in std::io::stdin().lock().lines() {
        let h = u32::from_str_radix(line.unwrap().trim(), 16).unwrap();
        match tcb_emu::cpu::expand_compressed(h) {
            Some(w) => println!("{w:08x}"),
            None => println!("none"),
        }
    }
}
