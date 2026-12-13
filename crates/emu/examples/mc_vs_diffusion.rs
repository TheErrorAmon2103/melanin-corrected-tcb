//! Print MC vs Farrell diffusion R(ρ) for a semi-infinite medium.
use tcb_emu::mc::*;
fn main() {
    let args: Vec<f64> = std::env::args().skip(1).map(|a| a.parse().unwrap()).collect();
    let (mua, musp, g, n_tissue, n_above) = (args[0], args[1], args[2], args[3], args[4]);
    let mus = musp / (1.0 - g);
    let m = Medium { n_above, n_below: 1.0, layers: vec![Layer { n: n_tissue, mua, mus, g, d: f64::INFINITY }] };
    let dr = 0.1 / musp;
    let opt = Options { radial: Some((dr, 200)), r_max: 40.0 / musp, ..Options::default() };
    let t = simulate_parallel(&m, &opt, 4_000_000, 9);
    println!("mua {mua} musp {musp} g {g} n {n_tissue}/{n_above}: Rd total {:.4}", t.rd());
    for rho_t in [0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0] {
        let i = (rho_t / musp / dr) as usize;
        let (lo, hi) = (i as f64 * dr, (i + 1) as f64 * dr);
        let mc = t.radial[i] / (t.n_photons as f64 * std::f64::consts::PI * (hi * hi - lo * lo));
        let d = tcb_core::optics::farrell(((lo + hi) / 2.0) as f32, mua as f32, musp as f32) as f64;
        println!("  rho*musp {rho_t:>5}: MC {mc:.4e} diffusion {d:.4e} ratio {:.3}", mc / d);
    }
}
