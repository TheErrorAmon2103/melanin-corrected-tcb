//! Host benchmark of algorithm D's solver: noisy reflectances from an MC
//! library (default the independent "mc-b"), fitted with the firmware's code.
//! Prints iterations, model evaluations and bilirubin error, to compare
//! solver variants quickly (the emulator measures cycles; this measures work).
//! Usage: fit_bench [library] [n]
use tcb_core::fit::fit_spectrum_lut;
use tcb_core::hw::{N_CH, N_DET, RHO_MM};
use tcb_core::lut::Lut;
use tcb_core::optics::reference_reflectance;
use tcb_emu::mc_skin::*;
use tcb_emu::rng::Rng;
use tcb_emu::tissue::Subject;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let name = a.get(1).map(|s| s.as_str()).unwrap_or("mc-b");
    let n: usize = a.get(2).map(|v| v.parse().unwrap()).unwrap_or(200);
    let lib = load_library(name).unwrap();
    let bytes = std::fs::read(tcb_emu::mc_lut::LUT_PATH).unwrap();
    let lut = Lut::parse(&bytes).unwrap();
    // Inputs are cached (generating them re-weights the MC photons and is the slow part).
    let cache = format!("target/fit-bench-{name}-{n}.txt");
    let cases: Vec<(Subject, [f32; N_CH])> = match std::fs::read_to_string(&cache) {
        Ok(t) => t
            .lines()
            .map(|l| {
                let v: Vec<f32> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
                let s = Subject { f_mel: v[0], tsb_mg_dl: v[1], t_epi_mm: v[2], f_blood: v[3], s_o2: v[4], a_scat: v[5], b_scat: 1.4, ..Subject::default() };
                (s, core::array::from_fn(|k| v[6 + k]))
            })
            .collect(),
        Err(_) => {
            let c = generate(&lib, n);
            let mut t = String::new();
            for (s, r) in &c {
                t += &format!("{} {} {} {} {} {}", s.f_mel, s.tsb_mg_dl, s.t_epi_mm, s.f_blood, s.s_o2, s.a_scat);
                for v in r {
                    t += &format!(" {v:e}");
                }
                t += "\n";
            }
            std::fs::write(&cache, t).unwrap();
            c
        }
    };
    let (mut iters, mut evals, mut err2, mut worst, mut fails) = (0u64, 0u64, 0f64, 0f32, 0);
    for (s, r) in &cases {
        let (s, r) = (*s, *r);
        let f = fit_spectrum_lut(&r, &lut);
        iters += f.iters as u64;
        evals += f.evals as u64;
        if !f.ok {
            fails += 1;
            continue;
        }
        let e = f.params.c_bili_um - s.tissue_bili_um();
        if let Ok(path) = std::env::var("FIT_BENCH_OUT") {
            use std::io::Write;
            let mut fh = std::fs::OpenOptions::new().create(true).append(true).open(path).unwrap();
            writeln!(fh, "{} {} {}", s.f_mel, f.params.c_bili_um, s.tissue_bili_um()).unwrap();
        }
        err2 += (e * e) as f64;
        worst = worst.max(e.abs());
    }
    println!(
        "{name}, {n} fits: mean iters {:.1}, mean evals {:.1} (+ {:.1} Jacobians), bilirubin RMS error {:.3} umol/L, worst {:.2}, failed {fails}",
        iters as f64 / n as f64, evals as f64 / n as f64, iters as f64 / n as f64, (err2 / (n - fails) as f64).sqrt(), worst
    );
}

fn generate(lib: &SkinLibrary, n: usize) -> Vec<(Subject, [f32; N_CH])> {
    let mut rng = Rng::new(5);
    let subjects: Vec<Subject> = (0..n)
        .map(|_| Subject {
            f_mel: rng.uniform32(0.013, 0.43),
            tsb_mg_dl: rng.uniform32(0.5, 25.0),
            t_epi_mm: rng.uniform32(0.045, 0.095),
            f_blood: rng.uniform32(0.01, 0.04),
            s_o2: rng.uniform32(0.6, 0.95),
            a_scat: rng.uniform32(2.5, 5.0),
            b_scat: 1.4,
            ..Subject::default()
        })
        .collect();
    let threads = std::thread::available_parallelism().map(|v| v.get()).unwrap_or(1);
    std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|t| {
                let subjects = &subjects;
                sc.spawn(move || {
                    (t..n)
                        .step_by(threads)
                        .map(|i| {
                            let s = subjects[i];
                            // 1 % multiplicative noise per channel (ASSUMED; not the emulator's AFE model).
                            let mut noise = Rng::new(1000 + i as u64);
                            let r: [f32; N_CH] = core::array::from_fn(|k| {
                                let (led, det) = (k / N_DET, k % N_DET);
                                let v = subject_reflectance(lib, &s, led, det) / lib.reference[det] * reference_reflectance(RHO_MM[det]) as f64;
                                (v * (1.0 + 0.01 * noise.normal())) as f32
                            });
                            (i, (s, r))
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        let mut all: Vec<(usize, (Subject, [f32; N_CH]))> = hs.into_iter().flat_map(|h| h.join().unwrap()).collect();
        all.sort_by_key(|x| x.0);
        all.into_iter().map(|x| x.1).collect()
    })
}
