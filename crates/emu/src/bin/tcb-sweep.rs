//! Population experiments on the emulated meter.
//!
//! ```text
//! tcb-sweep calibrate [--n N] [--out cal/factory.cal] [--seed S] [--k vary|K] [--truth diffusion|mc|mc-b|mc-alt]
//!     Factory calibration on LIGHT-SKINNED virtual babies only.
//! tcb-sweep evaluate  [--n N_PER_GROUP] [--cal cal/factory.cal] [--csv results/sweep.csv] [--seed S] [--k vary|K]
//!                     [--truth diffusion|mc|mc-b|mc-alt]
//!     Error of algorithms A, B, C, D per skin-tone group.
//! ```
//! Every virtual baby is a full boot of the RISC-V firmware in the emulator.

use std::sync::atomic::{AtomicUsize, Ordering};
use tcb_core::algo::{Calibration, Linear};
use tcb_core::fit::{fit_spectrum, fit_spectrum_lut};
use tcb_core::lut::Lut;
use tcb_core::hw::res;
use tcb_emu::rng::Rng;
use tcb_emu::soc::DeviceModel;
use tcb_emu::tissue::{Subject, Truth};
use tcb_emu::{elf, load_calibration, run, save_calibration, RunConfig, RunOutput, DEFAULT_FIRMWARE};

/// Melanosome volume-fraction bands. Ranges follow Jacques' skin-optics
/// summary (light 1.3–6.3 %, moderately pigmented 11–16 %, darkly pigmented
/// 18–43 %); the in-between bands fill the gaps. No Fitzpatrick mapping is implied.
const GROUPS: [(&str, f32, f32); 5] = [
    ("light      1.3- 6.3%", 0.013, 0.063),
    ("light-med  6.3-11%  ", 0.063, 0.11),
    ("moderate   11-16%   ", 0.11, 0.16),
    ("dark       18-30%   ", 0.18, 0.30),
    ("very dark  30-43%   ", 0.30, 0.43),
];

/// Draw one virtual baby. All nuisance ranges are ASSUMPTIONS.
/// `fixed_k`: if set, every baby has the same tissue/serum bilirubin ratio
/// (removes the physiological accuracy floor to expose device error alone).
fn sample(rng: &mut Rng, f_mel: (f32, f32), fixed_k: Option<f32>) -> Subject {
    let s = Subject {
        f_mel: rng.uniform32(f_mel.0, f_mel.1),
        t_epi_mm: rng.uniform32(0.04, 0.10),
        f_blood: rng.uniform32(0.01, 0.04),
        s_o2: rng.uniform32(0.6, 0.95),
        tsb_mg_dl: rng.uniform32(2.0, 25.0),
        k_partition: rng.uniform32(0.09, 0.15),
        a_scat: rng.uniform32(2.5, 5.0),
        b_scat: rng.uniform32(1.2, 1.6),
        path: [rng.uniform32(1.2, 1.4), rng.uniform32(1.0, 1.2)],
    };
    match fixed_k {
        Some(k) => Subject { k_partition: k, ..s },
        None => s,
    }
}

fn parse_k(v: &str) -> Option<f32> {
    if v == "vary" { None } else { Some(v.parse().expect("--k must be 'vary' or a number")) }
}

struct Job {
    group: usize,
    subject: Subject,
    seed: u64,
}

fn run_all(image: &elf::Image, jobs: &[Job], cal: Option<Calibration>, truth: &Truth) -> Vec<RunOutput> {
    let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    let mut out: Vec<Option<RunOutput>> = vec![None; jobs.len()];
    let slots: Vec<std::sync::Mutex<&mut Option<RunOutput>>> = out.iter_mut().map(std::sync::Mutex::new).collect();
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= jobs.len() {
                    break;
                }
                let j = &jobs[i];
                let device = DeviceModel::random(&mut Rng::new(j.seed ^ 0xDE11CE));
                let r = run(image, &RunConfig {
                    subject: j.subject,
                    truth: truth.clone(),
                    device,
                    noise_seed: j.seed,
                    calibration: cal,
                    echo_uart: false,
                    max_instructions: 8_000_000_000,
                });
                **slots[i].lock().unwrap() = Some(r);
                let d = done.fetch_add(1, Ordering::Relaxed) + 1;
                if d % 50 == 0 || d == jobs.len() {
                    eprint!("\r  {d}/{} virtual babies measured", jobs.len());
                }
            });
        }
    });
    eprintln!();
    drop(slots);
    out.into_iter().map(Option::unwrap).collect()
}

/// Raw index and calibrated TSB of each algorithm in the result mailbox.
const RAW: [usize; 4] = [res::IDX_A, res::IDX_B, res::C_BILI_UM, res::C_BILI_D];
const TSB: [usize; 4] = [res::TSB_A, res::TSB_B, res::TSB_C, res::TSB_D];

/// Did algorithm `alg` (0 = A … 3 = D) produce a reading?
fn valid(o: &RunOutput, alg: usize) -> bool {
    let st = o.status();
    o.ok() && match alg {
        0 => st & res::ST_A_INVALID == 0,
        1 => st & res::ST_B_INVALID == 0,
        2 => st & res::ST_FIT_FAILED == 0,
        _ => st & res::ST_FIT_D_FAILED == 0,
    }
}

fn linfit(x: &[f64], y: &[f64]) -> Linear {
    let n = x.len() as f64;
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let sxy: f64 = x.iter().zip(y).map(|(a, b)| (a - mx) * (b - my)).sum();
    let sxx: f64 = x.iter().map(|a| (a - mx).powi(2)).sum();
    let slope = sxy / sxx;
    Linear { slope: slope as f32, intercept: (my - slope * mx) as f32 }
}

/// Lock-step check: re-run both spectral fits natively on the host from the
/// firmware's own reflectances. Returns max |firmware − host| in µmol/L.
fn lockstep_diff(o: &RunOutput, lut: &Lut) -> f32 {
    let c = fit_spectrum(&o.r_meas());
    let d = fit_spectrum_lut(&o.r_meas(), lut);
    (c.params.c_bili_um - o.f(res::C_BILI_UM)).abs().max((d.params.c_bili_um - o.f(res::C_BILI_D)).abs())
}

fn parse_args(defaults: &[(&str, &str)]) -> std::collections::HashMap<String, String> {
    let mut m: std::collections::HashMap<String, String> = defaults.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect();
    let mut it = std::env::args().skip(2);
    while let Some(k) = it.next() {
        let key = k.trim_start_matches("--").to_string();
        if !m.contains_key(&key) {
            eprintln!("unknown option {k}");
            std::process::exit(2);
        }
        m.insert(key, it.next().expect("missing value"));
    }
    m
}

fn calibrate() {
    let a = parse_args(&[("n", "300"), ("out", "cal/factory.cal"), ("seed", "1000"), ("fw", DEFAULT_FIRMWARE), ("k", "vary"), ("truth", "diffusion")]);
    let fixed_k = parse_k(&a["k"]);
    let truth = tcb_emu::parse_truth(&a["truth"]).unwrap_or_else(|e| panic!("{e}"));
    let n: usize = a["n"].parse().unwrap();
    let image = elf::load_file(tcb_emu::firmware_path(&a["fw"])).unwrap_or_else(|e| panic!("{e}"));
    let mut rng = Rng::new(a["seed"].parse().unwrap());
    let jobs: Vec<Job> = (0..n).map(|i| Job { group: 0, subject: sample(&mut rng, (GROUPS[0].1, GROUPS[0].2), fixed_k), seed: 10_000 + i as u64 }).collect();
    eprintln!("factory calibration on {n} light-skinned virtual babies (melanosome {}–{})", GROUPS[0].1, GROUPS[0].2);
    let outs = run_all(&image, &jobs, None, &truth);

    let mut x: [Vec<f64>; 4] = Default::default();
    let mut y: [Vec<f64>; 4] = Default::default();
    for (j, o) in jobs.iter().zip(&outs) {
        for (alg, idx) in RAW.into_iter().enumerate() {
            if valid(o, alg) {
                x[alg].push(o.f(idx) as f64);
                y[alg].push(j.subject.tsb_mg_dl as f64);
            }
        }
    }
    let cal = Calibration { a: linfit(&x[0], &y[0]), b: linfit(&x[1], &y[1]), c: linfit(&x[2], &y[2]), d: linfit(&x[3], &y[3]) };
    let header = format!("factory calibration ({} truth): {n} light-skinned virtual babies, seed {}; valid readings used A/B/C/D = {}/{}/{}/{}",
        truth.name(), a["seed"], y[0].len(), y[1].len(), y[2].len(), y[3].len());
    if let Some(dir) = std::path::Path::new(&a["out"]).parent() {
        std::fs::create_dir_all(dir).ok();
    }
    save_calibration(&a["out"], &cal, &header).expect("write calibration");
    println!("{header}\nwrote {}\n{cal:#?}", a["out"]);
}

fn stats(err: &[f64]) -> (f64, f64, f64) {
    if err.len() < 2 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let n = err.len() as f64;
    let mean = err.iter().sum::<f64>() / n;
    let sd = (err.iter().map(|e| (e - mean).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
    let over3 = err.iter().filter(|e| e.abs() > 3.0).count() as f64 / n * 100.0;
    (mean, sd, over3)
}

fn evaluate() {
    let a = parse_args(&[("n", "200"), ("cal", "cal/factory.cal"), ("csv", "results/sweep.csv"), ("seed", "2000"), ("fw", DEFAULT_FIRMWARE), ("k", "vary"), ("truth", "diffusion")]);
    let fixed_k = parse_k(&a["k"]);
    let truth = tcb_emu::parse_truth(&a["truth"]).unwrap_or_else(|e| panic!("{e}"));
    let n: usize = a["n"].parse().unwrap();
    let image = elf::load_file(tcb_emu::firmware_path(&a["fw"])).unwrap_or_else(|e| panic!("{e}"));
    let cal = load_calibration(&a["cal"]).unwrap_or_else(|e| panic!("{e} (run `tcb-sweep calibrate` first)"));
    let mut rng = Rng::new(a["seed"].parse().unwrap());
    let mut jobs = Vec::new();
    for (g, &(_, lo, hi)) in GROUPS.iter().enumerate() {
        for i in 0..n {
            jobs.push(Job { group: g, subject: sample(&mut rng, (lo, hi), fixed_k), seed: 1_000_000 + (g * n + i) as u64 });
        }
    }
    eprintln!("evaluating {} virtual babies ({n} per skin-tone group)", jobs.len());
    let t0 = std::time::Instant::now();
    let outs = run_all(&image, &jobs, Some(cal), &truth);
    let secs = t0.elapsed().as_secs_f64();

    // CSV
    if let Some(dir) = std::path::Path::new(&a["csv"]).parent() {
        std::fs::create_dir_all(dir).ok();
    }
    let mut csv = String::from("group,f_mel,t_epi_mm,f_blood,s_o2,a_scat,b_scat,k_partition,tsb_true,tsb_a,tsb_b,tsb_c,tsb_d,\
a_ok,b_ok,fit_m_mel,fit_rms,fit_ok,fit_cycles,fit_d_m_mel,fit_d_t_epi,fit_d_rms,fit_d_ok,fit_d_cycles,total_cycles\n");
    for (j, o) in jobs.iter().zip(&outs) {
        let s = &j.subject;
        csv += &format!("{},{:.4},{:.4},{:.4},{:.3},{:.3},{:.3},{:.4},{:.2},{:.2},{:.2},{:.2},{:.2},{},{},{:.5},{:.4},{},{},{:.5},{:.4},{:.4},{},{},{}\n",
            j.group, s.f_mel, s.t_epi_mm, s.f_blood, s.s_o2, s.a_scat, s.b_scat, s.k_partition, s.tsb_mg_dl,
            o.f(res::TSB_A), o.f(res::TSB_B), o.f(res::TSB_C), o.f(res::TSB_D), valid(o, 0) as u8, valid(o, 1) as u8,
            o.f(res::M_MEL), o.f(res::FIT_RMS), valid(o, 2) as u8, o.result[res::FIT_CYCLES],
            o.f(res::M_MEL_D), o.f(res::T_EPI_D), o.f(res::FIT_D_RMS), valid(o, 3) as u8, o.result[res::FIT_D_CYCLES],
            o.result[res::TOTAL_CYCLES]);
    }
    std::fs::write(&a["csv"], csv).expect("write csv");

    let crashed = outs.iter().filter(|o| !o.ok()).count();
    let fit_failed = outs.iter().filter(|o| o.status() & res::ST_FIT_FAILED != 0).count();
    let fit_d_failed = outs.iter().filter(|o| o.status() & res::ST_FIT_D_FAILED != 0).count();
    let lut_bytes = std::fs::read(tcb_emu::mc_lut::LUT_PATH).expect("lookup table");
    let lut = Lut::parse(&lut_bytes).expect("lookup table");
    let low_signal = outs.iter().filter(|o| o.status() & res::ST_LOW_SIGNAL != 0).count();
    let saturated = outs.iter().filter(|o| o.status() & res::ST_SATURATED != 0).count();
    let max_lock = outs.iter().filter(|o| o.ok()).map(|o| lockstep_diff(o, &lut)).fold(0.0f32, f32::max);
    let median = |idx: usize| {
        let mut v: Vec<u32> = outs.iter().map(|o| o.result[idx]).collect();
        v.sort_unstable();
        v[v.len() / 2]
    };
    let (med_c, med_d) = (median(res::FIT_CYCLES), median(res::FIT_D_CYCLES));
    let ms = |c: u32| c as f64 / tcb_core::hw::CORE_HZ as f64 * 1e3;
    let instr: u64 = outs.iter().map(|o| o.instret).sum();

    println!("\nTcB error (device − true TSB, mg/dL) by skin-tone group. Calibrated on light skin only.");
    println!("Statistics use only runs where the algorithm gave a reading; 'none' = share of babies with no reading.\n");
    println!("{:<22}| {:^29} | {:^29} | {:^29} | {:^29} |", "melanosome fraction", "A  1-path 2-lambda", "B  2-path 2-lambda", "C  diffusion fit", "D  MC-table fit");
    let sub = format!("{:>6} {:>5} {:>7} {:>6}", "bias", "SD", ">3mg/dL", "none");
    println!("{:<22}| {sub} | {sub} | {sub} | {sub} |", "");
    println!("{}", "-".repeat(22 + 4 * 32 + 1));
    let mut md = String::from("| melanosome fraction | A bias | A SD | A >3 | A none | B bias | B SD | B >3 | B none | C bias | C SD | C >3 | C none | D bias | D SD | D >3 | D none | C bias, TSB≥15 | D bias, TSB≥15 |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n");
    for (g, &(name, _, _)) in GROUPS.iter().enumerate() {
        let sel: Vec<(&Job, &RunOutput)> = jobs.iter().zip(&outs).filter(|(j, _)| j.group == g).collect();
        let mut line = format!("{name:<22}|");
        let mut mdl = format!("| {} |", name.trim());
        for (alg, idx) in TSB.into_iter().enumerate() {
            let e: Vec<f64> = sel.iter().filter(|(_, o)| valid(o, alg)).map(|(j, o)| (o.f(idx) - j.subject.tsb_mg_dl) as f64).collect();
            let none = 100.0 * (sel.len() - e.len()) as f64 / sel.len() as f64;
            let (b, sd, o3) = stats(&e);
            line += &format!(" {b:>+6.2} {sd:>5.2} {o3:>6.1}% {none:>5.1}% |");
            mdl += &format!(" {b:+.2} | {sd:.2} | {o3:.1}% | {none:.1}% |");
        }
        let high = |alg: usize| -> f64 {
            let e: Vec<f64> = sel.iter().filter(|(j, o)| valid(o, alg) && j.subject.tsb_mg_dl >= 15.0).map(|(j, o)| (o.f(TSB[alg]) - j.subject.tsb_mg_dl) as f64).collect();
            stats(&e).0
        };
        mdl += &format!(" {:+.2} | {:+.2} |\n", high(2), high(3));
        println!("{line}");
        md += &mdl;
    }
    let core = tcb_emu::cpu::Isa::from_elf_flags(image.flags).name();
    println!("\nruns: {}  crashed: {crashed}  fit C flagged: {fit_failed}  fit D flagged: {fit_d_failed}  ADC saturated: {saturated}  weak channel dropped: {low_signal}", outs.len());
    println!("firmware vs host lock-step (tissue bilirubin, C and D): max |diff| = {max_lock:.2e} umol/L");
    println!("spectral fits on the MCU: median C {med_c} cycles = {:.0} ms, D {med_d} cycles = {:.0} ms at 64 MHz ({core}, cycle model ASSUMED)", ms(med_c), ms(med_d));
    println!("emulated {:.2e} RISC-V instructions in {secs:.1} s ({:.0} MIPS)", instr as f64, instr as f64 / secs / 1e6);
    println!("wrote {}", a["csv"]);

    let summary = format!(
        "# Sweep summary\n\nGenerated by `tcb-sweep evaluate --n {n} --seed {} --k {} --truth {}` with calibration `{}`.\n\
Error = device reading − true TSB (mg/dL), over runs where the algorithm gave a reading. \">3\" = share with |error| > 3 mg/dL; \"none\" = share with no reading.\n\n{md}\n\
runs: {}, crashed: {crashed}, fit C flagged: {fit_failed}, fit D flagged: {fit_d_failed}, ADC saturated: {saturated}, weak channel dropped: {low_signal}  \n\
firmware/host lock-step max |diff| (C and D): {max_lock:.2e} µmol/L  \n\
median fit time on the emulated MCU ({core}, 64 MHz, assumed cycle model): C {med_c} cycles ({:.0} ms), D {med_d} cycles ({:.0} ms)\n",
        a["seed"], a["k"], truth.name(), a["cal"], outs.len(), ms(med_c), ms(med_d));
    let md_path = std::path::Path::new(&a["csv"]).with_file_name("summary.md");
    std::fs::write(&md_path, summary).expect("write summary");
    println!("wrote {}", md_path.display());
}

fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("calibrate") => calibrate(),
        Some("evaluate") => evaluate(),
        _ => {
            eprintln!("usage: tcb-sweep calibrate [--n N] [--out PATH] [--seed S] [--k vary|K] [--truth diffusion|mc|mc-b|mc-alt]\n       tcb-sweep evaluate [--n N_PER_GROUP] [--cal PATH] [--csv PATH] [--seed S] [--k vary|K] [--truth diffusion|mc|mc-b|mc-alt]");
            std::process::exit(2);
        }
    }
}
