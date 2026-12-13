//! Monte Carlo photon transport in layered turbid media.
//!
//! Follows the MCML algorithm of L. Wang, S. L. Jacques and L. Zheng,
//! Comput. Methods Programs Biomed. 47 (1995) 131–146 (photon packets,
//! Henyey–Greenstein scattering, Fresnel reflection/refraction at every
//! boundary, Russian roulette), with one difference: absorption is applied
//! as Beer–Lambert weight decay along each step (`w *= exp(-μa·s)`) instead
//! of a fraction at each interaction. Both are unbiased. This one stores
//! each detected photon's path length per layer, so detected weights can be
//! re-scaled exactly to any other absorption ("white Monte Carlo"):
//!
//! `w(μa') = w(μa) · exp(-Σ_layers (μa'_i − μa_i) · L_i)`
//!
//! Units are whatever the caller uses consistently (mm for skin, cm for the
//! literature benchmarks). z points into the tissue; the surface is z = 0.
//!
//! Verification: `crates/emu/tests/mc_verification.rs` (exact analytic
//! results and published benchmarks).

use crate::rng::Rng;

pub const MAX_LAYERS: usize = 4;

#[derive(Clone, Copy, Debug)]
pub struct Layer {
    pub n: f64,
    pub mua: f64,
    pub mus: f64,
    pub g: f64,
    /// Thickness; `f64::INFINITY` for a semi-infinite last layer.
    pub d: f64,
}

#[derive(Clone, Debug)]
pub struct Medium {
    pub n_above: f64,
    pub n_below: f64,
    pub layers: Vec<Layer>,
}

impl Medium {
    fn boundaries(&self) -> Vec<f64> {
        let mut z = vec![0.0];
        for l in &self.layers {
            z.push(z.last().unwrap() + l.d);
        }
        z
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Launch {
    /// Normally incident pencil beam at the origin (specular loss taken at entry, as in MCML).
    Pencil,
    /// Diffuse (Lambertian, cosine-weighted) illumination at the origin.
    /// Requires `n_above == layers[0].n` (no refraction at entry).
    Lambertian,
}

#[derive(Clone, Debug)]
pub struct Options {
    pub launch: Launch,
    /// Photons whose radial distance exceeds this are discarded (counted in `lost`).
    pub r_max: f64,
    pub w_threshold: f64,
    pub roulette_chance: f64,
    /// Annular detectors `[r_lo, r_hi)` on the top surface; photons exiting
    /// there are stored with their per-layer path lengths.
    pub detectors: Vec<(f64, f64)>,
    /// Radial histogram of diffuse reflectance: (bin width, number of bins).
    pub radial: Option<(f64, usize)>,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            launch: Launch::Pencil,
            r_max: f64::INFINITY,
            w_threshold: 1e-4,
            roulette_chance: 0.1,
            detectors: Vec::new(),
            radial: None,
        }
    }
}

/// One detected photon packet.
#[derive(Clone, Copy, Debug)]
pub struct Detected {
    pub det: u8,
    pub w: f32,
    pub path: [f32; MAX_LAYERS],
}

/// Accumulated results (raw sums of weight; divide by `n_photons`).
#[derive(Clone, Debug, Default)]
pub struct Tally {
    pub n_photons: u64,
    pub specular: f64,
    pub diffuse_reflect: f64,
    pub transmit: f64,
    pub transmit_unscattered: f64,
    pub absorbed: f64,
    pub lost: f64,
    /// Σ total path length over all photons (for the invariance test).
    pub path_sum: f64,
    pub radial: Vec<f64>,
    pub detected: Vec<Detected>,
}

impl Tally {
    pub fn rd(&self) -> f64 {
        self.diffuse_reflect / self.n_photons as f64
    }
    pub fn tt(&self) -> f64 {
        self.transmit / self.n_photons as f64
    }
    pub fn rsp(&self) -> f64 {
        self.specular / self.n_photons as f64
    }
    pub fn absorbed_fraction(&self) -> f64 {
        self.absorbed / self.n_photons as f64
    }
    pub fn mean_path(&self) -> f64 {
        self.path_sum / self.n_photons as f64
    }

    fn merge(&mut self, o: Tally) {
        self.n_photons += o.n_photons;
        self.specular += o.specular;
        self.diffuse_reflect += o.diffuse_reflect;
        self.transmit += o.transmit;
        self.transmit_unscattered += o.transmit_unscattered;
        self.absorbed += o.absorbed;
        self.lost += o.lost;
        self.path_sum += o.path_sum;
        if self.radial.len() < o.radial.len() {
            self.radial.resize(o.radial.len(), 0.0);
        }
        for (a, b) in self.radial.iter_mut().zip(o.radial) {
            *a += b;
        }
        self.detected.extend(o.detected);
    }
}

/// Unpolarised Fresnel reflectance from medium n1 into n2 at incidence cosine `ci`.
/// Returns (R, cos of the transmitted angle).
pub fn fresnel(n1: f64, n2: f64, ci: f64) -> (f64, f64) {
    if n1 == n2 {
        return (0.0, ci);
    }
    let si = (1.0 - ci * ci).max(0.0).sqrt();
    let st = n1 / n2 * si;
    if st >= 1.0 {
        return (1.0, 0.0);
    }
    let ct = (1.0 - st * st).sqrt();
    let rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct);
    let rp = (n1 * ct - n2 * ci) / (n1 * ct + n2 * ci);
    (0.5 * (rs * rs + rp * rp), ct)
}

/// Sample cos θ from the Henyey–Greenstein phase function.
pub fn sample_hg(g: f64, xi: f64) -> f64 {
    if g.abs() < 1e-9 {
        return 2.0 * xi - 1.0;
    }
    let t = (1.0 - g * g) / (1.0 - g + 2.0 * g * xi);
    ((1.0 + g * g - t * t) / (2.0 * g)).clamp(-1.0, 1.0)
}

/// Rotate direction `u` by polar cosine `ct` and azimuth `psi` (MCML "Spin").
fn spin(u: [f64; 3], ct: f64, psi: f64) -> [f64; 3] {
    let st = (1.0 - ct * ct).max(0.0).sqrt();
    let (sp, cp) = psi.sin_cos();
    let [ux, uy, uz] = u;
    if uz.abs() > 1.0 - 1e-12 {
        [st * cp, st * sp, ct * uz.signum()]
    } else {
        let tmp = (1.0 - uz * uz).sqrt();
        [
            st * (ux * uz * cp - uy * sp) / tmp + ux * ct,
            st * (uy * uz * cp + ux * sp) / tmp + uy * ct,
            -st * cp * tmp + uz * ct,
        ]
    }
}

fn xi(rng: &mut Rng) -> f64 {
    // (0, 1]: safe for ln.
    1.0 - rng.f64()
}

/// Trace `n` photon packets on one thread.
pub fn simulate(medium: &Medium, opt: &Options, n: u64, seed: u64) -> Tally {
    assert!(!medium.layers.is_empty() && medium.layers.len() <= MAX_LAYERS);
    if opt.launch == Launch::Lambertian {
        assert_eq!(medium.n_above, medium.layers[0].n, "Lambertian launch needs a matched top boundary");
    }
    let zb = medium.boundaries();
    let nl = medium.layers.len();
    let mut rng = Rng::new(seed);
    let mut t = Tally { radial: opt.radial.map(|(_, k)| vec![0.0; k]).unwrap_or_default(), ..Default::default() };
    let r_max2 = opt.r_max * opt.r_max;

    let rsp = {
        let n1 = medium.n_above;
        let n2 = medium.layers[0].n;
        ((n1 - n2) / (n1 + n2)).powi(2)
    };

    for _ in 0..n {
        t.n_photons += 1;
        let mut pos = [0.0f64; 3];
        let mut u = match opt.launch {
            Launch::Pencil => [0.0, 0.0, 1.0],
            Launch::Lambertian => {
                let ct = xi(&mut rng).sqrt();
                let st = (1.0 - ct * ct).sqrt();
                let psi = 2.0 * std::f64::consts::PI * rng.f64();
                [st * psi.cos(), st * psi.sin(), ct]
            }
        };
        let mut w = 1.0;
        if opt.launch == Launch::Pencil {
            t.specular += rsp;
            w -= rsp;
        }
        let mut layer = 0usize;
        let mut path = [0.0f64; MAX_LAYERS];
        let mut scattered = false;

        'photon: loop {
            // Dimensionless scattering depth to the next interaction.
            let mut tau = -xi(&mut rng).ln();
            loop {
                let l = &medium.layers[layer];
                let db = if u[2] > 0.0 {
                    (zb[layer + 1] - pos[2]) / u[2]
                } else if u[2] < 0.0 {
                    (zb[layer] - pos[2]) / u[2]
                } else {
                    f64::INFINITY
                };
                let s = if l.mus > 0.0 { tau / l.mus } else { f64::INFINITY };
                let step = s.min(db);
                if !step.is_finite() {
                    // Travelling parallel to the layers in a non-scattering layer: never returns.
                    t.lost += w;
                    break 'photon;
                }
                for k in 0..3 {
                    pos[k] += step * u[k];
                }
                let decay = (-l.mua * step).exp();
                t.absorbed += w * (1.0 - decay);
                w *= decay;
                path[layer] += step;

                if pos[0] * pos[0] + pos[1] * pos[1] > r_max2 {
                    t.lost += w;
                    break 'photon;
                }

                if s <= db {
                    break; // interaction inside the layer
                }

                // Hit a boundary.
                tau -= db * l.mus;
                let up = u[2] < 0.0;
                pos[2] = if up { zb[layer] } else { zb[layer + 1] };
                let n2 = if up {
                    if layer == 0 { medium.n_above } else { medium.layers[layer - 1].n }
                } else if layer + 1 == nl {
                    medium.n_below
                } else {
                    medium.layers[layer + 1].n
                };
                let (r, ct) = fresnel(l.n, n2, u[2].abs());
                if rng.f64() < r {
                    u[2] = -u[2];
                    continue;
                }
                // Transmit (refract).
                let ratio = l.n / n2;
                u[0] *= ratio;
                u[1] *= ratio;
                u[2] = if up { -ct } else { ct };
                if up && layer == 0 {
                    // Escaped through the top surface.
                    t.diffuse_reflect += w;
                    let r = (pos[0] * pos[0] + pos[1] * pos[1]).sqrt();
                    if let Some((dr, k)) = opt.radial {
                        let i = (r / dr) as usize;
                        if i < k {
                            t.radial[i] += w;
                        }
                    }
                    for (d, &(lo, hi)) in opt.detectors.iter().enumerate() {
                        if r >= lo && r < hi {
                            let mut p = [0.0f32; MAX_LAYERS];
                            for k in 0..nl {
                                p[k] = path[k] as f32;
                            }
                            t.detected.push(Detected { det: d as u8, w: w as f32, path: p });
                        }
                    }
                    break 'photon;
                }
                if !up && layer + 1 == nl {
                    t.transmit += w;
                    if !scattered {
                        t.transmit_unscattered += w;
                    }
                    break 'photon;
                }
                layer = if up { layer - 1 } else { layer + 1 };
            }

            // Scatter.
            scattered = true;
            let ct = sample_hg(medium.layers[layer].g, rng.f64());
            u = spin(u, ct, 2.0 * std::f64::consts::PI * rng.f64());

            // Russian roulette.
            if w < opt.w_threshold {
                if rng.f64() < opt.roulette_chance {
                    w /= opt.roulette_chance;
                } else {
                    break 'photon;
                }
            }
        }
        t.path_sum += path[..nl].iter().sum::<f64>();
    }
    t
}

/// Trace `n` photons on all cores. Results are deterministic for a given `seed`
/// and thread count.
pub fn simulate_parallel(medium: &Medium, opt: &Options, n: u64, seed: u64) -> Tally {
    let threads = std::thread::available_parallelism().map(|v| v.get()).unwrap_or(1) as u64;
    let per = n / threads;
    let parts: Vec<Tally> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|i| {
                let count = if i == threads - 1 { n - per * (threads - 1) } else { per };
                sc.spawn(move || simulate(medium, opt, count, seed.wrapping_mul(1_000_003).wrapping_add(i)))
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut total = Tally::default();
    for p in parts {
        total.merge(p);
    }
    total
}

/// Mean and standard error of a quantity over independent batches.
pub fn batch_stats(n_batches: usize, photons_per_batch: u64, seed: u64, f: impl Fn(u64, u64) -> f64) -> (f64, f64) {
    let v: Vec<f64> = (0..n_batches).map(|b| f(photons_per_batch, seed + 7919 * b as u64)).collect();
    let mean = v.iter().sum::<f64>() / v.len() as f64;
    let var = v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (v.len() as f64 - 1.0);
    (mean, (var / v.len() as f64).sqrt())
}
