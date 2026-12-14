//! Build (or load) a cached MC skin library and print a summary.
//! Usage: mc_build_library [mc|mc-b|mc-alt]   (default mc)
fn main() {
    let name = std::env::args().nth(1).unwrap_or_else(|| "mc".into());
    let t0 = std::time::Instant::now();
    let lib = tcb_emu::mc_skin::load_library(&name).unwrap_or_else(|| panic!("unknown library {name:?}"));
    let n: usize = lib.nodes.iter().map(|n| n.det.iter().map(|d| d.w.len()).sum::<usize>()).sum();
    println!("{name}: {:?}, seed {}, {} nodes, {n} detected photons stored, reference R = {:?}, {:.0} s",
        lib.params, lib.seed, lib.nodes.len(), lib.reference, t0.elapsed().as_secs_f64());
}
