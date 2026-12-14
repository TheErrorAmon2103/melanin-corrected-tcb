//! Run the firmware once against one simulated baby.
//!
//! ```text
//! tcb-emu [--fw PATH|im|fpu] [--cal PATH] [--melanin F] [--tsb MG_DL] [--t-epi MM]
//!         [--blood F] [--so2 F] [--scat MM^-1] [--scat-power B] [--path-near P]
//!         [--path-far P] [--k K] [--seed N] [--ideal] [--quiet] [--no-cal]
//!         [--truth diffusion|mc]
//! ```

use tcb_core::hw::{res, CORE_HZ};
use tcb_emu::soc::DeviceModel;
use tcb_emu::tissue::Subject;
use tcb_emu::{elf, load_calibration, rng::Rng, run, RunConfig, DEFAULT_FIRMWARE};

fn usage() -> ! {
    eprintln!(
        "usage: tcb-emu [--fw PATH|im|fpu] [--cal PATH] [--melanin F(0.01-0.43)] [--tsb MG_DL] \
[--t-epi MM] [--blood F] [--so2 F] [--scat MM^-1] [--scat-power B] [--path-near P] [--path-far P] [--k K] \
[--seed N] [--ideal] [--quiet] [--no-cal] [--truth diffusion|mc|mc-b|mc-alt]"
    );
    std::process::exit(2)
}

fn main() {
    let mut fw = DEFAULT_FIRMWARE.to_string(); // or --fw fpu
    // Default: the factory calibration made by `make sweep` for the chosen truth model.
    let mut cal_path: Option<Option<String>> = None;
    let mut s = Subject::default();
    let mut seed = 1u64;
    let mut ideal = false;
    let mut quiet = false;
    let mut truth_name = "diffusion".to_string();

    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        let mut val = || args.next().unwrap_or_else(|| usage());
        let num = |v: String| v.parse::<f32>().unwrap_or_else(|_| usage());
        match a.as_str() {
            "--fw" => fw = tcb_emu::firmware_path(&val()).to_string(),
            "--cal" => cal_path = Some(Some(val())),
            "--no-cal" => cal_path = Some(None),
            "--melanin" => s.f_mel = num(val()),
            "--tsb" => s.tsb_mg_dl = num(val()),
            "--t-epi" => s.t_epi_mm = num(val()),
            "--blood" => s.f_blood = num(val()),
            "--so2" => s.s_o2 = num(val()),
            "--scat" => s.a_scat = num(val()),
            "--scat-power" => s.b_scat = num(val()),
            "--path-near" => s.path[0] = num(val()),
            "--path-far" => s.path[1] = num(val()),
            "--k" => s.k_partition = num(val()),
            "--seed" => seed = val().parse().unwrap_or_else(|_| usage()),
            "--ideal" => ideal = true,
            "--quiet" => quiet = true,
            "--truth" => truth_name = val(),
            _ => usage(),
        }
    }

    let image = elf::load_file(&fw).unwrap_or_else(|e| {
        eprintln!("error: {e}");
        std::process::exit(1)
    });
    let cal_path = cal_path.unwrap_or_else(|| Some(format!("results/{}/factory.cal", if truth_name == "monte-carlo" { "mc" } else { truth_name.as_str() })));
    let calibration = match &cal_path {
        Some(p) if std::path::Path::new(p).exists() => Some(load_calibration(p).unwrap_or_else(|e| {
            eprintln!("error: {e}");
            std::process::exit(1)
        })),
        Some(p) => {
            eprintln!("note: {p} not found, running without factory calibration (run `make sweep`)");
            None
        }
        None => None,
    };
    let device = if ideal { DeviceModel::ideal() } else { DeviceModel::random(&mut Rng::new(seed ^ 0xD5)) };

    let truth = tcb_emu::parse_truth(&truth_name).unwrap_or_else(|e| {
        eprintln!("error: {e}");
        std::process::exit(2)
    });
    println!("== truth optics: {}", truth.name());
    println!("== virtual baby: melanosome fraction {:.3}, epidermis {:.3} mm, TSB {:.1} mg/dL (tissue {:.1} umol/L)",
        s.f_mel, s.t_epi_mm, s.tsb_mg_dl, s.tissue_bili_um());
    println!("== booting firmware {fw}\n");
    let out = run(&image, &RunConfig { subject: s, truth, device, noise_seed: seed, calibration, echo_uart: !quiet, max_instructions: 8_000_000_000 });

    println!("\n== exit {:?} after {} instructions / {} cycles ({:.1} ms @ {} MHz), {} ADC conversions",
        out.exit, out.instret, out.cycles, out.cycles as f64 / CORE_HZ as f64 * 1e3, CORE_HZ / 1_000_000, out.conversions);
    if out.ok() && out.status() & res::ST_CAL_PRESENT != 0 {
        let t = s.tsb_mg_dl;
        for (name, idx) in [("A", res::TSB_A), ("B", res::TSB_B), ("C", res::TSB_C), ("D", res::TSB_D)] {
            let v = out.f(idx);
            println!("== algorithm {name}: {:5.1} mg/dL   error {:+5.1}", v, v - t);
        }
    }
    if !out.ok() {
        std::process::exit(1);
    }
}
