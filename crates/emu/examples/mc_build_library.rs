//! Build (or load) the cached MC skin library and print a summary.
fn main() {
    let t0 = std::time::Instant::now();
    let lib = tcb_emu::mc_skin::SkinLibrary::load_or_build(
        std::path::Path::new(tcb_emu::mc_skin::DEFAULT_LIBRARY),
        tcb_emu::mc_skin::DEFAULT_PHOTONS,
    );
    let n: usize = lib.nodes.iter().map(|n| n.det.iter().map(|d| d.w.len()).sum::<usize>()).sum();
    println!("{} nodes, {n} detected photons stored, reference R = {:?}, {:.0} s", lib.nodes.len(), lib.reference, t0.elapsed().as_secs_f64());
}
