//! Minimal ELF32 little-endian RISC-V loader (PT_LOAD segments into RAM).

use tcb_core::hw::map;

pub struct Image {
    pub entry: u32,
    /// ELF `e_flags` (RVC and float ABI bits select the core, see `cpu::Isa::from_elf_flags`).
    pub flags: u32,
    /// Full RAM contents at reset (RAM_SIZE bytes).
    pub ram: Vec<u8>,
}

fn u16_at(b: &[u8], o: usize) -> Result<u16, String> {
    b.get(o..o + 2).map(|s| u16::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| "truncated ELF".into())
}

fn u32_at(b: &[u8], o: usize) -> Result<u32, String> {
    b.get(o..o + 4).map(|s| u32::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| "truncated ELF".into())
}

pub fn load(bytes: &[u8]) -> Result<Image, String> {
    if bytes.len() < 52 || &bytes[0..4] != b"\x7fELF" {
        return Err("not an ELF file".into());
    }
    if bytes[4] != 1 || bytes[5] != 1 {
        return Err("expected ELF32 little-endian".into());
    }
    if u16_at(bytes, 18)? != 243 {
        return Err("not a RISC-V ELF (e_machine != 243)".into());
    }
    let entry = u32_at(bytes, 24)?;
    let flags = u32_at(bytes, 36)?;
    let phoff = u32_at(bytes, 28)? as usize;
    let phentsize = u16_at(bytes, 42)? as usize;
    let phnum = u16_at(bytes, 44)? as usize;

    let mut ram = vec![0u8; map::RAM_SIZE as usize];
    for i in 0..phnum {
        let ph = phoff + i * phentsize;
        if u32_at(bytes, ph)? != 1 {
            continue; // not PT_LOAD
        }
        let offset = u32_at(bytes, ph + 4)? as usize;
        let paddr = u32_at(bytes, ph + 12)?;
        let filesz = u32_at(bytes, ph + 16)? as usize;
        let memsz = u32_at(bytes, ph + 20)?;
        let start = paddr.wrapping_sub(map::RAM_BASE);
        if start >= map::RAM_SIZE || start + memsz > map::RAM_SIZE {
            return Err(format!("segment at {paddr:#x} (+{memsz:#x}) is outside RAM"));
        }
        let src = bytes.get(offset..offset + filesz).ok_or("segment data outside file")?;
        ram[start as usize..start as usize + filesz].copy_from_slice(src);
    }
    Ok(Image { entry, flags, ram })
}

pub fn load_file(path: &str) -> Result<Image, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e} (build it with: cd firmware && cargo build --release)"))?;
    load(&bytes)
}
