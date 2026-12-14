//! Cycle profile of the firmware by function (PC histogram + symbol table).
//! Usage: profile [mc-b|diffusion|...] [melanin] [tsb] [im|fpu|path]
use tcb_emu::cpu::Cpu;
use tcb_emu::soc::{Afe, DeviceModel, Soc};
use tcb_emu::tissue::Subject;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let truth = tcb_emu::parse_truth(a.get(1).map(|s| s.as_str()).unwrap_or("mc-b")).unwrap();
    let s = Subject { f_mel: a.get(2).map(|v| v.parse().unwrap()).unwrap_or(0.2), tsb_mg_dl: a.get(3).map(|v| v.parse().unwrap()).unwrap_or(15.0), ..Subject::default() };
    let fw = tcb_emu::firmware_path(a.get(4).map(|s| s.as_str()).unwrap_or("im"));
    let image = tcb_emu::elf::load_file(fw).unwrap();
    let afe = Afe::new(s, DeviceModel::ideal(), 1, &truth);
    let mut soc = Soc::new(image.ram.clone(), afe, [0xffff_ffff; 16]);
    let mut cpu = Cpu::with_isa(image.entry, tcb_emu::cpu::Isa::from_elf_flags(image.flags));
    let mut hist = std::collections::HashMap::<u32, u64>::new();
    let mut entries = std::collections::HashMap::<u32, u64>::new();
    let mut last = 0u32;
    loop {
        let pc = cpu.pc;
        let c0 = cpu.cycles;
        if cpu.step(&mut soc).is_err() { break; }
        *hist.entry(pc).or_default() += cpu.cycles - c0;
        if pc.wrapping_sub(last) > 8 { *entries.entry(pc).or_default() += 1; }
        last = pc;
    }
    // symbols
    let out = std::process::Command::new("sh").arg("-c").arg(format!("nm -n -C {fw}")).output().unwrap();
    let syms: Vec<(u32, String)> = String::from_utf8_lossy(&out.stdout).lines().filter_map(|l| {
        let mut it = l.splitn(3, ' ');
        let addr = u32::from_str_radix(it.next()?, 16).ok()?;
        let kind = it.next()?;
        if !"tTwW".contains(kind) { return None; }
        let name = it.next()?.to_string();
        if name.starts_with(".L") || name.starts_with('$') { return None; }
        Some((addr, name))
    }).collect();
    let mut by = std::collections::HashMap::<String, u64>::new();
    for (pc, c) in hist {
        let i = syms.partition_point(|(a, _)| *a <= pc);
        let name = if i > 0 { syms[i - 1].1.clone() } else { "?".into() };
        *by.entry(name).or_default() += c;
    }
    for (pc, n) in &entries {
        let i = syms.partition_point(|(a, _)| *a <= *pc);
        if i > 0 && syms[i - 1].0 == *pc && *n > 1000 { println!("calls {:>9}  {}", n, &syms[i - 1].1[..syms[i - 1].1.len().min(90)]); }
    }
    let total: u64 = by.values().sum();
    let mut v: Vec<_> = by.into_iter().collect();
    v.sort_by(|a, b| b.1.cmp(&a.1));
    println!("total {total} cycles");
    for (n, c) in v.iter().take(25) { println!("{:5.1}%  {:>11}  {}", 100.0 * *c as f64 / total as f64, c, &n[..n.len().min(110)]); }
}
