//! Build the firmware's MC lookup table from the cached "mc" library (seed A).
//! Usage: build_lut [OUT]   (default firmware/lut/skin_lut.bin)
fn main() {
    let out = std::env::args().nth(1).unwrap_or_else(|| tcb_emu::mc_lut::LUT_PATH.into());
    tcb_emu::mc_lut::check_axes();
    let t0 = std::time::Instant::now();
    let lib = tcb_emu::mc_skin::load_library("mc").unwrap();
    let b = tcb_emu::mc_lut::build_lut(&lib);
    if let Some(d) = std::path::Path::new(&out).parent() {
        std::fs::create_dir_all(d).unwrap();
    }
    std::fs::write(&out, &b).unwrap();
    let lut = tcb_core::lut::Lut::parse(&b).expect("parse");
    println!("wrote {out}: {} bytes\n  t {:?}\n  s {:?}\n  e {:?} (offset {})\n  d {:?}\n  f {:?}\n  reference cap R {:?}\n  {:.1} s",
        b.len(), lut.t, lut.s, lut.e, lut.e_off, lut.d, lut.f, lut.reference, t0.elapsed().as_secs_f64());
}
