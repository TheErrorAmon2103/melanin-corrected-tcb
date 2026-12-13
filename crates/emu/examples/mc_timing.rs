use tcb_emu::mc::*;
fn main() {
    let s = 3.5f64; // musp mm^-1
    let g = 0.8;
    let m = Medium { n_above: 1.0, n_below: 1.0, layers: vec![
        Layer { n: 1.4, mua: 0.02, mus: s / (1.0 - g), g, d: 0.07 },
        Layer { n: 1.4, mua: 0.02, mus: s / (1.0 - g), g, d: 1.2 },
        Layer { n: 1.4, mua: 0.01, mus: 0.4 * s / (1.0 - g), g, d: f64::INFINITY },
    ]};
    let opt = Options { r_max: 10.0, detectors: vec![(0.7, 0.9), (1.9, 2.1)], ..Options::default() };
    let n = 1_000_000;
    let t0 = std::time::Instant::now();
    let t = simulate_parallel(&m, &opt, n, 1);
    let dt = t0.elapsed().as_secs_f64();
    let near = t.detected.iter().filter(|d| d.det == 0).count();
    println!("{n} photons in {dt:.2}s ({:.1} us/photon/4 cores); detected near {near}, far {}; lost {:.4}", dt * 1e6 * 4.0 / n as f64, t.detected.len() - near, t.lost / n as f64);
}
