# Melanin-Corrected TcB: a virtual bilirubinometer

A software-only transcutaneous bilirubin (TcB) meter for newborn jaundice
screening, built so it can be tested for **skin-tone bias** before any hardware
exists.

Real firmware runs on an emulated RISC-V microcontroller. The microcontroller's
light-sensing front end looks at a *simulated newborn*. You can boot the
firmware on thousands of virtual babies with light to very dark skin and see
how far each algorithm's reading is from the true serum bilirubin.

> **Status: simulation study.** Every number below comes from simulated optics,
> using tabulated spectra (OMLC), a verified Monte Carlo skin model and
> *assumed* neonatal tissue parameters. It shows how the algorithms behave,
> not how accurate a real device would be.
> See [Limitations](#limitations).
> Background and literature: [docs/background.md](docs/background.md).
> Model verification: [docs/verification.md](docs/verification.md).
> Comparison with public measurements (NIST skin spectra, clinical TcB
> studies): [Validation against public data](#validation-against-public-data).

```text
                ┌──────────────── emulator (host, Rust) ─────────────────┐
 firmware ELF ─►│ RV32IM / RV32IMAFC CPU ◄─► SoC bus ─► UART · SYSCON    │
 (no_std Rust,  │                              │        NVM · RESULT     │
  soft-float or │                              └─► optical AFE ─►        │
  hardware FPU) │                     LEDs, PGA, 22-bit ADC, virtual baby│
                │                     noise, unit-to-unit spread         │
                └────────────────────────────────────────────────────────┘
```

## Quick start

Needs Rust and both RISC-V targets (soft-float RV32IM and RV32IMAFC with a
hardware FPU):

```bash
rustup target add riscv32im-unknown-none-elf riscv32imafc-unknown-none-elf
```

```bash
make test
```

```bash
make run ARGS="--melanin 0.35 --tsb 18"
```

```bash
make sweep
```

```bash
make sweep TRUTH=mc-b
```

```bash
make run ARGS="--fw fpu --melanin 0.35 --tsb 18"
```

`--fw im` (default) runs the soft-float build, `--fw fpu` the FPU build; the
emulator picks the matching core from the ELF header. `make sweep CORE=fpu`
writes to `results/<truth>-fpu/`.

`make run` boots the firmware once and prints its UART output. Example
(`--truth mc-b --no-cal --melanin 0.35 --tsb 18`: independent Monte Carlo skin, very dark,
true tissue bilirubin 36.9 µmol/L):

```text
TcB-RV v0.2  (6 LEDs x 2 detectors)
 LED   rho  gain   signal   R [1/mm^2]
 450  0.8   x64     87676   3.0238e-5
 450  2.0   x64       892   3.9168e-8
 ...
 850  2.0   x1     846052   2.0091e-3
fit: tissue bilirubin 14.3 umol/L, rms 0.1998, 38 iters, 202991857 cycles (3171 ms @ 64 MHz)
fit D (MC table): melanin OD-thickness 0.0203 mm, epidermis 0.084 mm, blood 0.021, SO2 0.80, mus'500 3.40/mm
fit D (MC table): tissue bilirubin 38.4 umol/L, rms 0.0062, 6 iters, 31868630 cycles (497 ms)
```

With `--fw fpu` the readings are identical, and the fits take 16.2 M (C) and
16.5 M (D) cycles.

One baby, not a statistic: see [Results](#results) for populations.

`tcb-emu --help`-style options: `--melanin` (melanosome volume fraction, 0.013–0.43),
`--tsb`, `--t-epi`, `--blood`, `--so2`, `--scat`, `--scat-power`, `--path-near`,
`--path-far`, `--k`, `--seed`, `--ideal` (noise-free device), `--no-cal`,
`--truth diffusion|mc|mc-b|mc-alt` (the first run of each MC truth builds a cached
library, 5–8 minutes; `make mc-library` builds all three).

## What is in the box

| Path | What |
|---|---|
| `crates/tcb-core` | `no_std` library shared by firmware and host: memory map, spectra, optics models, Levenberg–Marquardt fit, MC lookup-table interpolation, algorithms |
| `firmware/` | Bare-metal firmware, built for RV32IM (soft-float) and RV32IMAFC (FPU): drivers, auto-gain acquisition, calibration, report |
| `firmware/lut/skin_lut.bin` | Monte Carlo lookup table compiled into the firmware (599 KB, `make lut`) |
| `crates/emu` | RV32IM / RV32IMAFC interpreter (F, A, C extensions), ELF loader, SoC peripherals, simulated-newborn optics |
| `crates/emu/src/bin/tcb-emu.rs` | Measure one virtual baby |
| `crates/emu/src/bin/tcb-sweep.rs` | Factory calibration and population evaluation |
| `crates/emu/src/mc.rs` | Layered-tissue Monte Carlo (MCML-style), verified in `tests/mc_verification.rs` |
| `crates/emu/src/mc_skin.rs` | 3-layer neonatal skin MC libraries used as "truth" (`mc`, `mc-b`, `mc-alt`) |
| `crates/emu/src/mc_lut.rs` | Builds the firmware's lookup table from the `mc` library |
| `crates/emu/examples/profile.rs` | Cycle profile of the firmware by function |
| `crates/emu/examples/fit_bench.rs` | Fit D accuracy and iteration counts on 1,000 noisy MC babies (solver changes are measured with it) |
| `crates/emu/examples/nist_fit.rs` | Fits the MC skin model to the NIST measured skin spectra |
| `tools/check_rvc.py`, `crates/emu/examples/rvc_expand.rs` | Compressed-instruction decoder vs LLVM (`make check-rvc`) |
| `validation/` | Public-data validation: download script, ITA° from NIST spectra, fit outputs |
| `data/`, `tools/gen_spectra.py` | Source spectra (OMLC haemoglobin, PhotochemCAD bilirubin) and the table generator |
| `docs/verification.md` | Every verification check and its measured result |
| `results/` | Sweep output (CSV + summary) per truth model |
| `tools/results_tables.py` | Prints the README result tables from `results/*/summary.md` |

### The virtual device

* **Optics:** 6 LEDs (450, 470, 500, 550, 660, 850 nm) and 2 photodiodes at
  0.8 mm and 2.0 mm from the source.
* **MCU:** RV32IM at an assumed 64 MHz without FPU, or RV32IMAFC with a
  single-precision FPU (cycle costs ASSUMED, Cortex-M4F-like); 2 MB memory
  (the lookup table would sit in flash on a real meter).
* **Front end:** 22-bit ADC, programmable gain ×1/×4/×16/×64, dark and white
  reference-cap modes.
* **Firmware sequence:** dark → reference cap → skin preview → auto-gain → skin,
  16-sample averaging, then calibrated reflectance
  `R = (skin − dark) / (G · (ref − dark)) · R_ref`.
* **Weak channels:** a channel still below 200 counts at ×64 gain is dropped.
  An algorithm that needs it reports "no reading" and does not guess.
* **Factory calibration:** stored in emulated NVM and read at boot.

### The four algorithms

| | Method | Melanin handling |
|---|---|---|
| **A** | OD₄₅₀ − OD₅₅₀ at the far detector | none |
| **B** | the same, minus the near-detector OD (dual optical path) | assumes the epidermis cancels between paths |
| **C** | Model fit, 6 wavelengths × 2 distances, 6 parameters; two-layer **diffusion** forward model | fits melanin (anchored by 660/850 nm) and the near/far epidermal path ratio |
| **D** | Same measurement and solver; forward model is a **Monte Carlo lookup table** of three-layer skin | fits melanin and epidermal thickness; oblique paths through the epidermis come from the photons |

All four map their raw output to TSB with a linear factory calibration fitted
**on light-skinned virtual babies only**. That copies a device developed
on a cohort without dark-skinned newborns.

Algorithm C's forward model: epidermis attenuation `exp(-2·path·OD_epi)` on top of the
Farrell–Patterson–Wilson diffusion dipole for the dermis.

Algorithm D's forward model: ln R tabulated from the Monte Carlo skin library
over epidermal thickness, μs′, epidermal optical depth, dermal μa and fat μa,
per detector (599 KB of i16), and interpolated in fixed point on the MCU. It
assumes the nominal MC skin's dermal thickness, g and fat composition. Details
and checks: [docs/verification.md §4](docs/verification.md#4-monte-carlo-lookup-table-in-the-firmware-algorithm-d).

In both, each LED is a Gaussian spectrum integrated by quadrature, and the fit
runs in `f32` on the MCU, soft-float or on the FPU, with bit-identical results.
D uses an analytic Jacobian (derivatives of the table interpolation) and one
Levenberg–Marquardt run from the best of three melanin starts; C uses finite
differences and three runs.

### The virtual baby (emulator "truth")

Interchangeable truth models (`--truth`):

* **Monte Carlo** three-layer skin (epidermis / dermis / fat), simulated photon
  by photon, checked against exact results and published benchmarks
  ([docs/verification.md](docs/verification.md)). Three libraries:
  * **`mc-b`**: nominal skin (1.2 mm dermis, g = 0.8), **independent photons** from
    the ones D's table was built from. The fair test of D.
  * **`mc-alt`**: a **different skin** (0.9 mm dermis, g = 0.85, different fat).
    Tests D when its structural assumptions are wrong.
  * **`mc`**: the library D's table was built from. In-sample for D, so it only
    checks the table and band integration; it is a fair test of A, B and C.
* **`diffusion`:** the same model family as C, plus hand-made nuisances. Fast,
  but it partly tests C against itself.

Both use the same spectra and include effects the firmware does **not** model, or only partly models:

* **LED bandwidth:** the emulator integrates at 1 nm steps; the firmware uses a coarser quadrature.
* **Epidermal thickness and melanin vary separately.** The firmware only sees their product.
* **Near/far detector path factors differ** (diffusion truth only: 1.2–1.4 near vs 1.0–1.2 far; MC simulates the paths).
* **The scattering power varies** (1.2–1.6); the firmware assumes 1.4.
* **The tissue/serum bilirubin ratio `k` varies** between babies (0.09–0.15).
* **Device:** shot and read noise, dark offset, ±20% per-channel gain spread,
  ±0.5% PGA gain error.

## Results

Each virtual baby is a full firmware boot in the emulator. The factory
calibration comes from 300 *light-skinned* babies, and each table is an
evaluation on 1,000 more (200 per skin-tone band).

Error = device reading − true serum bilirubin (mg/dL). Bias is the mean error,
SD its standard deviation. "none" is the share of babies with no reading; ">3"
is the share off by more than 3 mg/dL. "TSB ≥ 15" is the bias among babies
whose true bilirubin is at least 15 mg/dL, the range where treatment decisions
are made.

The headline truth is **`mc-b`**: the verified 3-layer MC skin, built with a
*different random seed* from the library that algorithm D's table was made
from, so D never saw these photons. **`mc-alt`** also changes the skin's
structure (g, dermis thickness, fat), which D's table does not know about.

### Monte Carlo truth, independent seed (headline)

`make sweep TRUTH=mc-b` → [results/mc-b/summary.md](results/mc-b/summary.md)

| Melanosome fraction | A bias | A none | B bias | B none | C bias | C SD | C none | D bias | D SD | D >3 | D none | C bias, TSB ≥ 15 | D bias, TSB ≥ 15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| light 1.3–6.3% | −0.70 | 0.0% | −0.84 | 0.0% | +0.05 | 3.46 | 1.5% | −0.32 | 2.71 | 30.5% | 0.0% | −1.16 | −1.55 |
| light-med 6.3–11% | +2.26 | 0.0% | −1.03 | 0.0% | −1.06 | 3.14 | 1.0% | −0.37 | 2.55 | 26.5% | 0.0% | −2.08 | −1.67 |
| moderate 11–16% | +4.97 | 0.5% | −1.17 | 0.5% | −1.49 | 2.74 | 1.0% | +0.03 | 2.37 | 18.5% | 0.0% | −2.49 | −1.30 |
| dark 18–30% | +8.78 | 10.0% | −2.02 | 10.0% | −1.94 | 3.77 | 1.0% | −0.13 | 2.45 | 20.5% | 0.0% | −3.08 | −1.11 |
| very dark 30–43% | +12.49 | 44.5% | −2.58 | 44.5% | −3.17 | 4.48 | 4.0% | −0.14 | 2.53 | 22.0% | 0.0% | −4.01 | −1.13 |

### Device error only (tissue/serum ratio `k` fixed at 0.12), same truth

`make sweep-device TRUTH=mc-b` → [results/mc-b-device-only/summary.md](results/mc-b-device-only/summary.md)

| Melanosome fraction | A bias | B bias | C bias | C SD | D bias | D SD | D >3 | C bias, TSB ≥ 15 | D bias, TSB ≥ 15 |
|---|---|---|---|---|---|---|---|---|---|
| light 1.3–6.3% | −0.45 | −0.58 | +0.42 | 2.94 | +0.07 | 1.81 | 11.0% | −0.05 | −0.20 |
| light-med 6.3–11% | +2.76 | −0.85 | −0.82 | 2.54 | −0.05 | 1.48 | 4.0% | −1.19 | −0.54 |
| moderate 11–16% | +5.58 | −1.17 | −1.52 | 2.62 | +0.16 | 1.48 | 4.0% | −1.92 | −0.43 |
| dark 18–30% | +9.73 | −2.23 | −2.08 | 3.65 | −0.11 | 1.41 | 3.0% | −2.61 | −0.39 |
| very dark 30–43% | +13.79 | −2.69 | −3.17 | 4.50 | +0.22 | 1.63 | 8.0% | −3.31 | +0.03 |

### Monte Carlo truth, altered skin structure

`make sweep TRUTH=mc-alt` → [results/mc-alt/summary.md](results/mc-alt/summary.md)

| Melanosome fraction | A bias | A none | B bias | B none | C bias | C SD | C none | D bias | D SD | D >3 | D none | C bias, TSB ≥ 15 | D bias, TSB ≥ 15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| light 1.3–6.3% | −0.68 | 0.0% | −0.80 | 0.0% | −0.20 | 3.18 | 4.5% | −0.31 | 2.73 | 30.5% | 0.0% | −1.82 | −1.55 |
| light-med 6.3–11% | +2.25 | 0.0% | −0.97 | 0.0% | −0.99 | 3.23 | 0.5% | −0.49 | 2.63 | 26.0% | 0.0% | −2.41 | −1.93 |
| moderate 11–16% | +4.97 | 0.5% | −1.05 | 0.5% | −1.13 | 3.22 | 2.5% | −0.05 | 2.45 | 21.0% | 0.0% | −2.06 | −1.40 |
| dark 18–30% | +8.69 | 10.0% | −1.97 | 10.0% | −1.72 | 3.94 | 2.0% | −0.33 | 2.47 | 19.5% | 0.0% | −2.95 | −1.45 |
| very dark 30–43% | +12.40 | 41.5% | −2.66 | 41.5% | −2.61 | 4.62 | 10.5% | −0.48 | 2.57 | 22.0% | 0.0% | −3.48 | −1.62 |

### Other runs

`mc` is the library D's table was built from, so D is tested on its own photons
there ([results/mc/summary.md](results/mc/summary.md)):

| Melanosome fraction | A bias | A none | B bias | B none | C bias | C SD | C none | D bias | D SD | D >3 | D none | C bias, TSB ≥ 15 | D bias, TSB ≥ 15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| light 1.3–6.3% | −0.69 | 0.0% | −0.81 | 0.0% | +0.07 | 3.45 | 1.0% | −0.31 | 2.69 | 29.5% | 0.0% | −1.10 | −1.53 |
| light-med 6.3–11% | +2.32 | 0.0% | −0.96 | 0.0% | −1.01 | 3.14 | 0.5% | −0.28 | 2.53 | 28.0% | 0.0% | −2.02 | −1.54 |
| moderate 11–16% | +5.03 | 0.5% | −1.11 | 0.5% | −1.47 | 2.76 | 0.5% | +0.12 | 2.35 | 20.0% | 0.0% | −2.42 | −1.15 |
| dark 18–30% | +8.86 | 10.0% | −1.98 | 10.0% | −1.93 | 3.80 | 1.5% | −0.05 | 2.43 | 18.0% | 0.0% | −3.07 | −0.97 |
| very dark 30–43% | +12.65 | 44.0% | −2.49 | 44.0% | −3.13 | 4.55 | 6.0% | −0.05 | 2.54 | 22.0% | 0.0% | −3.98 | −0.98 |

Diffusion truth (the model family C's forward model comes from), `make sweep` →
[results/diffusion/summary.md](results/diffusion/summary.md). D refuses most of
these babies; see below.

| Melanosome fraction | A bias | A none | B bias | B none | C bias | C SD | C none | D bias | D SD | D >3 | D none | C bias, TSB ≥ 15 | D bias, TSB ≥ 15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| light 1.3–6.3% | −0.75 | 0.0% | −0.99 | 0.0% | −0.44 | 2.33 | 0.0% | −0.29 | 2.41 | 24.0% | 39.5% | −1.45 | −1.34 |
| light-med 6.3–11% | +1.44 | 0.0% | −1.34 | 0.0% | −0.22 | 2.21 | 0.0% | −0.80 | 3.07 | 25.0% | 94.0% | −1.01 | −2.51 |
| moderate 11–16% | +3.93 | 0.0% | −1.78 | 0.0% | +0.14 | 2.18 | 0.0% | — | — | — | 99.5% | −0.77 | — |
| dark 18–30% | +7.79 | 5.0% | −3.44 | 5.0% | +0.04 | 2.22 | 0.0% | — | — | — | 100.0% | −0.38 | — |
| very dark 30–43% | +12.09 | 30.5% | −4.92 | 30.5% | −0.14 | 2.33 | 0.0% | — | — | — | 100.0% | −0.65 | — |

Device-only runs for `mc` and diffusion are in `results/mc-device-only/` and
`results/diffusion-device-only/`.

### What this shows, in this simulation

* **D removes C's skin-tone bias on photons it never saw.** On `mc-b`, C's
  bias goes from +0.05 (light) to −3.17 mg/dL (very dark), and −4.01 at
  TSB ≥ 15. D's bias stays between −0.37 and +0.03 in every band, and every
  baby gets a reading (C: 4% none in the very dark band).
* **With `k` fixed, D is close to the device floor.** D's SD is 1.4–1.8 mg/dL
  in every band against 2.5–4.5 for C, and its bias at TSB ≥ 15 is
  between −0.54 and +0.03 (C: −0.05 to −3.31, worse with darker skin).
* **A wrong skin structure costs D a little.** On `mc-alt`, D's band biases
  run from −0.49 to −0.05, against −2.61 for C in the very dark band, and C
  now has no reading for 10.5% of very dark babies. D still has none missing.
* **The high-bilirubin under-read with `k` varying is not skin tone.** D reads
  about 1.1–1.9 mg/dL low at TSB ≥ 15 in *every* band, light included. It
  shrinks to near zero when `k` is fixed, so it comes from the light-skin
  calibration regressing across the physiological scatter in `k`, not from
  melanin.
* **The physiological floor stays.** With `k` varying, every algorithm has
  SD ≳ 2.3 mg/dL even on light skin, and 18–31% of D's readings are off by
  more than 3 mg/dL.
* **A over-reads and B under-reads dark skin** under every truth. Under MC
  truth both give no reading for 41.5–44.5% of very dark babies.
* **Each forward model fits only its own physics.** The fits' median residual
  (RMS in ln R) shows it plainly:

  | Truth | C residual | D residual |
  |---|---|---|
  | `mc-b` (MC) | 0.09–0.17 | 0.013–0.014 |
  | `mc-alt` (MC, other structure) | 0.10–0.18 | 0.015–0.016 |
  | diffusion | 0.014–0.042 | 0.19–0.38 |

  (Ranges are over the five skin-tone bands.) D's residual limit is 0.2, so
  under diffusion truth it flags 866 of 1,000 babies and gives no reading for
  all of the dark ones. This is the residual check working: D says "no
  reading" instead of a wrong one. It is also a reminder that the diffusion and
  MC skins differ by far more than the measurement noise. Only the MC skin is
  verified against published results, but neither is verified against real
  neonatal skin.
* **The cost.** D's median fit takes 0.77–0.86 s at 64 MHz soft-float
  (49–55 M cycles, first version 7.6–7.9 s), about a quarter of C's 2.9 s, and
  needs a 599 KB table. With an FPU both take about 0.25 s.

Other numbers from the same runs: 0 crashes, the firmware/host lock-step
difference is exactly 0 for C and D in all seven sweeps, and fit D was never
flagged as failed under MC truth (C: 17–40 per 1,000). Under diffusion
truth, where most of D's fits do not converge, D's median fit takes 318 M cycles
(5.0 s; first version 1,947 M). An MC-truth sweep (300 calibration + 1,000
evaluation babies) now takes about 20 minutes on 4 cores, mostly in C.

## Verification

| Check | Result |
|---|---|
| RV32IM edge cases (div/rem by zero, overflow, `mulh*`, shifts, `x0`) | unit tests pass |
| Firmware boots, measures, exits cleanly | e2e test passes |
| Soft-float firmware vs native host fit, same reflectances | **bit-identical** (3 skin tones in tests; every run in sweeps) |
| Fit on noiseless self-generated data, nuisances at prior means | bilirubin within 0.5 µmol/L (proves the solver, **not** the physics) |
| Same, nuisances away from the priors | worst 3.02 µmol/L (≈1.5 mg/dL): weak identifiability, see below |
| Spectra vs OMLC source tables | exact at spot-checked wavelengths |
| Monte Carlo engine: 9 exact checks + 3 published benchmarks (van de Hulst, Giovanelli, MCML 3-layer) | all pass, see [docs/verification.md](docs/verification.md) |
| MC skin library: re-weighting, radial cutoff, interpolation | all within MC standard errors |
| Firmware model vs emulator truth at matched parameters, nuisances off | max \|ln(truth/model)\| = 0.023 (450 nm far; LED quadrature) |
| MC lookup table (D) rebuilt from the library | byte-identical to the committed `firmware/lut/skin_lut.bin` |
| Table interpolation in absorption, 600 random points (ln R > −20) | \|error in ln R\|: median 0.0006, p95 0.0029, max 0.018 |
| Table interpolation in scattering and epidermal thickness, vs fresh MC runs off the nodes | 29/30 and all within 3 SE; worst +1.5% and +1.8% (see [verification §4](docs/verification.md)) |
| Fit D on noiseless MC reflectances, own library / independent seed | worst 1.44 / 2.47 µmol/L |
| Soft-float fit D vs native host fit | **bit-identical** (tests and every sweep run) |
| FPU core: F-extension edge cases (NaN, ±0, saturating conversions, rounding modes, fused multiply-add) | unit tests pass |
| FPU core: compressed-instruction decoder vs LLVM, all 2,659 distinct 16-bit instructions in the firmware | **0 mismatches** (`make check-rvc`) |
| FPU firmware vs host, and vs the soft-float build | **bit-identical** (C and D) |
| Fit D analytic Jacobian vs finite differences, 3,600 entries | relative difference median 6.3e-5, max 4.9e-3 |

Mistakes found and fixed while building this (kept here on purpose):

1. **Wrong band averaging.** The first LED model averaged μa over each LED's spectrum.
   The detector sums *reflectance*, which falls off exponentially with μa. At
   450 nm the LED tail reaches the haemoglobin Soret band, so the model was off
   by e^1.77 ≈ 6× at the far detector. It now integrates R by quadrature.
2. **Far detector too far.** It was first at 3 mm, where blue light barely
   returns even on light skin. It moved to 2 mm and got auto-gain.
3. **Fit failures on dark skin.** A 5-parameter fit (no path ratio) was rejected
   for 25% of very dark babies because its residual was too large. Adding the
   near/far path ratio as a sixth parameter, with a prior centred on "no
   difference", removed those failures (under diffusion truth; under MC truth 6% of very dark babies still get no reading from C).
4. **Hand-copied spectra.** The first haemoglobin table was off by up to 30% at
   420–430 nm, in the 450 nm LED's tail. It was replaced with the OMLC data.
5. **A diffusion model tested against diffusion truth.** The first results said
   algorithm C was unbiased on every skin tone. The verified MC skin shows it
   under-reads dark skin (see Results).
6. **Epidermal thickness assumed to scale out.** The first lookup table had
   one epidermal thickness and treated melanin as optical depth μa·t. Against
   MC runs at 0.04 and 0.10 mm the error reached 0.67 in ln R. Thickness is now
   a table axis and a fit parameter.
7. **Linear interpolation in the table.** It gave p95 error 0.058 in ln R
   (max 0.091). Catmull–Rom on the melanin and dermal-absorption axes brought
   it to p95 0.0029.
8. **Prior on thickness too tight.** With a prior σ of 0.3 (and even 1.0) on
   ln thickness, the fit stayed at 0.07 mm and missed bilirubin by up to
   2.6 µmol/L on noiseless data. The prior is now effectively flat (σ = 100).

## Validation against public data

Details: [docs/verification.md §6](docs/verification.md#6-validation-against-public-data);
scripts: [validation/](validation/README.md).

**Measured skin spectra.** The MC skin model was fitted to the NIST
reflectance spectra of 100 adult forearms (Cooksey et al.,
[J. Res. NIST 2017](https://doi.org/10.6028/jres.122.026); data
[doi:10.18434/M38597](https://doi.org/10.18434/M38597)), 450–850 nm, skin tone
from each spectrum's ITA°:

| ITA group | n | fit RMS (ln R) | subjects' repeat RMS | fitted melanosome fraction | residual 450–500 nm | residual 700–850 nm |
|---|---|---|---|---|---|---|
| very light | 13 | 0.024 | 0.014 | 0.016 | −0.020 | −0.013 |
| light | 64 | 0.023 | 0.016 | 0.020 | −0.016 | −0.010 |
| intermediate | 13 | 0.019 | 0.024 | 0.029 | −0.016 | −0.008 |
| tan | 4 | 0.035 | 0.019 | 0.048 | −0.027 | +0.016 |
| brown | 6 | 0.047 | 0.019 | 0.079 | −0.045 | +0.050 |
| dark | **0** | | | | | |

* The fitted melanin follows the measured skin tone (r = −0.94 against ITA°).
* The fit is 2–5% in reflectance, larger than the measurement's own repeat
  scatter, and worst for the darkest skin. In brown skin the real skin is
  darker than the model in the blue (where bilirubin is read) and brighter in
  the near-infrared: the model's melanin spectrum is too flat. A meter that
  corrects melanin with this model would read part of that blue absorption as
  bilirubin.
* With published adult parameters (no fitting) the model is 15–43% too dark.
  The fit reaches the data only with scattering and blood at their bounds
  (μs′(500) up to 25 mm⁻¹, against about 2–5 in the literature). **The skin
  model reproduces the spectral shapes, but its parameter values are not
  validated, and it is not validated at all for the darkest skin**, which
  the NIST set does not contain.

**Clinical studies.** No public data set pairs newborn skin spectra with serum
bilirubin, so the meter's accuracy cannot be checked on public data. Published
comparisons give the **direction** of real meters' error in dark skin: TcB
over-reads ([Maisels 2004](https://pubmed.ncbi.nlm.nih.gov/15173483/), JM-103;
[Olusanya 2016](https://pubmed.ncbi.nlm.nih.gov/27577578/), BiliChek and JM-103;
[Maya-Enero 2021](https://pubmed.ncbi.nlm.nih.gov/33409587/);
[Plaza 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12109768/)).

| Simulated algorithm | bias, very dark band (mg/dL) | vs clinic |
|---|---|---|
| A (single path) | +12.49 | same direction, larger |
| B (dual path, JM-103/105 principle) | −2.58 | **opposite** |

The simulated dual-path meter under-reads dark skin; the real ones over-read.
The simulation misses something real dark skin does, possibly the melanin
spectrum above, and its absolute bias numbers, for B and for C and D,
should not be taken as predictions for real devices.

## Limitations

* **Skin parameters are assumed.** Layer thicknesses, scattering (a, b, g),
  fat composition, refractive index, the tissue/serum bilirubin ratio `k`, noise
  and gains are not neonatal measurements. The MC engine is verified; the skin
  it simulates is not.
* **Spectra.** Bilirubin was measured in chloroform (peak ≈ 451–454 nm); in skin,
  albumin-bound bilirubin peaks nearer 460 nm. Melanin is a power law.
* **Probe.** The model assumes air above the skin, 0.2 mm ring detectors and no
  fibre numerical aperture.
* **Identifiability.** Bilirubin trades off against melanin, blood and the path
  ratio. The weak priors shift it by up to ≈1.5 mg/dL even on noiseless data.
* **Melanin and scattering are not right for real pigmented skin.** Against
  adult NIST spectra the melanin power law is too flat in brown skin, and the
  model needs non-physiological scattering to match real brightness (see
  [Validation](#validation-against-public-data)). The simulated dual-path
  algorithm B errs in the opposite direction to real dual-path meters.
* **Compute.** The cycle model is rough. Fit D takes about 0.4–0.6 s on the
  64 MHz soft-float core and 0.2–0.3 s with an FPU; C takes 3.2 s soft-float and
  0.25 s with an FPU. D also needs 599 KB of flash for its table.
* **D is only as good as the MC skin.** Its table and the `mc`, `mc-b` and
  `mc-alt` truths share the same engine, spectra and layer model; `mc-alt`
  changes the structure (g, dermis, fat) but not the physics. D assumes a
  fixed fat absorption.
* **No clinical claims.** Real accuracy needs phantoms and then a clinical study
  against serum bilirubin.

## Next steps

- [x] Replace spectra with tabulated OMLC data
- [x] Monte Carlo truth model, verified against exact and published results
- [x] MC-derived forward model in the firmware (lookup table, algorithm D), re-tested on an independent MC library and an altered skin structure
- [ ] Albumin-bound bilirubin spectrum; contact-probe interface (glass, fibre NA)
- [ ] Phantom recipe, matching the Twente 2024 method, then a bench prototype
- [x] Hardware-FPU target (RV32IMAFC) and analytic Jacobian for D
- [x] Compare the skin model with public measurements (NIST adult spectra, clinical TcB studies)
- [ ] Fix the melanin spectrum and scattering against measured pigmented skin (see validation), then re-run
- [ ] Find out why the simulated dual-path algorithm B under-reads dark skin when real dual-path meters over-read
- [ ] Prior-art and patent search before choosing a license

## License

TBD (not chosen yet, pending a patent decision).
