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

```text
                ┌──────────────── emulator (host, Rust) ────────────────┐
 firmware ELF ─►│ RV32IM CPU ◄─► SoC bus ─► UART · SYSCON · NVM · RESULT │
 (no_std Rust,  │                      └──► optical AFE ──► virtual baby │
  soft-float)   │                           LEDs, PGA, 22-bit ADC,       │
                │                           noise, unit-to-unit spread   │
                └────────────────────────────────────────────────────────┘
```

## Quick start

Needs Rust and the RV32IM target:

```bash
rustup target add riscv32im-unknown-none-elf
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
make sweep TRUTH=mc
```

`make run` boots the firmware once and prints its UART output. Example
(diffusion truth, very dark skin, true TSB 12 mg/dL):

```text
TcB-RV v0.1  (6 LEDs x 2 detectors)
 LED   rho  gain   signal   R [1/mm^2]
 450  0.8   x64     38805   1.0162e-5
 450  2.0   x64      1584   8.3457e-8
 ...
 850  2.0   x1    1254597   3.5725e-3
fit: melanin OD-thickness 0.0282 mm, blood 0.020, SO2 0.79, mus'500 2.93/mm, near/far path 1.12
fit: tissue bilirubin 25.4 umol/L, rms 0.0422, 48 iters, ...
```

`tcb-emu --help`-style options: `--melanin` (melanosome volume fraction, 0.013–0.43),
`--tsb`, `--t-epi`, `--blood`, `--so2`, `--scat`, `--scat-power`, `--path-near`,
`--path-far`, `--k`, `--seed`, `--ideal` (noise-free device), `--no-cal`,
`--truth diffusion|mc` (the first MC run builds a cached library, about 5 minutes).

## What is in the box

| Path | What |
|---|---|
| `crates/tcb-core` | `no_std` library shared by firmware and host: memory map, spectra, optics model, Levenberg–Marquardt fit, algorithms |
| `firmware/` | Bare-metal RV32IM firmware: drivers, auto-gain acquisition, calibration, report |
| `crates/emu` | RV32IM interpreter, ELF loader, SoC peripherals, simulated-newborn optics |
| `crates/emu/src/bin/tcb-emu.rs` | Measure one virtual baby |
| `crates/emu/src/bin/tcb-sweep.rs` | Factory calibration and population evaluation |
| `crates/emu/src/mc.rs` | Layered-tissue Monte Carlo (MCML-style), verified in `tests/mc_verification.rs` |
| `crates/emu/src/mc_skin.rs` | 3-layer neonatal skin MC library used as "truth" with `--truth mc` |
| `data/`, `tools/gen_spectra.py` | Source spectra (OMLC haemoglobin, PhotochemCAD bilirubin) and the table generator |
| `docs/verification.md` | Every verification check and its measured result |
| `results/` | Sweep output (CSV + summary) per truth model |

### The virtual device

* **Optics:** 6 LEDs (450, 470, 500, 550, 660, 850 nm) and 2 photodiodes at
  0.8 mm and 2.0 mm from the source.
* **Front end:** 22-bit ADC, programmable gain ×1/×4/×16/×64, dark and white
  reference-cap modes.
* **Firmware sequence:** dark → reference cap → skin preview → auto-gain → skin,
  16-sample averaging, then calibrated reflectance
  `R = (skin − dark) / (G · (ref − dark)) · R_ref`.
* **Weak channels:** a channel still below 200 counts at ×64 gain is dropped.
  An algorithm that needs it reports "no reading" and does not guess.
* **Factory calibration:** stored in emulated NVM and read at boot.

### The three algorithms

| | Method | Melanin handling |
|---|---|---|
| **A** | OD₄₅₀ − OD₅₅₀ at the far detector | none |
| **B** | the same, minus the near-detector OD (dual optical path) | assumes the epidermis cancels between paths |
| **C** | Two-layer model fit: 6 wavelengths × 2 distances, 6 parameters | fits melanin (anchored by 660/850 nm) and the near/far epidermal path ratio |

All three map their raw output to TSB with a linear factory calibration fitted
**on light-skinned virtual babies only**. That copies a device developed
on a cohort without dark-skinned newborns.

Algorithm C's forward model: epidermis attenuation `exp(-2·path·OD_epi)` on top of the
Farrell–Patterson–Wilson diffusion dipole for the dermis. Each LED is treated as
a Gaussian spectrum and integrated by quadrature. The fit runs in `f32`
soft-float on the MCU.

### The virtual baby (emulator "truth")

There are two interchangeable truth models (`--truth`):

* **`mc`: Monte Carlo** three-layer skin (epidermis / 1.2 mm dermis / fat),
  simulated photon by photon. It is checked against exact results and
  published benchmarks; see [docs/verification.md](docs/verification.md).
  Light paths through the epidermis come out of the simulation instead of
  being assumed.
* **`diffusion`:** the same model family as the firmware, plus hand-made
  nuisances. Fast, but it partly tests the firmware against itself.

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
evaluation on 1,000 more (200 per skin-tone band). Every run is done twice:

* **Diffusion truth:** the simulated skin uses the same model family as the firmware.
* **Monte Carlo truth:** the verified 3-layer MC skin ([docs/verification.md](docs/verification.md)).

Error = device reading − true serum bilirubin (mg/dL). Bias is the mean error.
"none" is the share of babies with no reading; ">3" is the share off by more
than 3 mg/dL.

### Monte Carlo truth (the more realistic test)

`make sweep TRUTH=mc` → [results/mc/summary.md](results/mc/summary.md)

| Melanosome fraction | A bias | A SD | A none | B bias | B SD | B none | C bias | C SD | C >3 | C none | C bias at TSB≥15 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| light 1.3–6.3% | −0.69 | 3.46 | 0.0% | −0.81 | 3.41 | 0.0% | +0.07 | 3.45 | 31.8% | 1.0% | −1.10 |
| light-med 6.3–11% | +2.32 | 3.42 | 0.0% | −0.96 | 3.17 | 0.0% | −1.01 | 3.14 | 29.1% | 0.5% | −2.02 |
| moderate 11–16% | +5.03 | 3.88 | 0.5% | −1.11 | 3.09 | 0.5% | −1.47 | 2.76 | 29.1% | 0.5% | −2.42 |
| dark 18–30% | +8.86 | 4.71 | 10.0% | −1.98 | 3.14 | 10.0% | −1.93 | 3.80 | 47.2% | 1.5% | −3.07 |
| very dark 30–43% | +12.65 | 4.96 | 44.0% | −2.49 | 2.93 | 44.0% | −3.13 | 4.55 | 56.4% | 6.0% | −3.98 |

### Diffusion truth

`make sweep` → [results/diffusion/summary.md](results/diffusion/summary.md)

| Melanosome fraction | A bias | A SD | A none | B bias | B SD | B none | C bias | C SD | C >3 | C none | C bias at TSB≥15 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| light 1.3–6.3% | −0.75 | 2.96 | 0.0% | −0.99 | 3.59 | 0.0% | −0.44 | 2.33 | 21.5% | 0.0% | −1.45 |
| light-med 6.3–11% | +1.44 | 3.04 | 0.0% | −1.34 | 3.38 | 0.0% | −0.22 | 2.21 | 18.5% | 0.0% | −1.01 |
| moderate 11–16% | +3.93 | 3.31 | 0.0% | −1.78 | 3.30 | 0.0% | +0.14 | 2.18 | 17.0% | 0.0% | −0.77 |
| dark 18–30% | +7.79 | 4.37 | 5.0% | −3.44 | 3.50 | 5.0% | +0.04 | 2.22 | 15.0% | 0.0% | −0.38 |
| very dark 30–43% | +12.09 | 4.67 | 30.5% | −4.92 | 3.46 | 30.5% | −0.14 | 2.33 | 19.5% | 0.0% | −0.65 |

### Device error only (tissue/serum ratio `k` fixed at 0.12)

`make sweep-device` / `make sweep-device TRUTH=mc` → `results/*-device-only/`

Diffusion truth:

| Melanosome fraction | A bias | B bias | C bias | C SD | C >3 | C bias at TSB≥15 |
|---|---|---|---|---|---|---|
| light 1.3–6.3% | −0.47 | −0.75 | −0.05 | 0.77 | 0.0% | −0.13 |
| light-med 6.3–11% | +1.90 | −1.19 | +0.12 | 0.86 | 0.0% | +0.16 |
| moderate 11–16% | +4.47 | −1.85 | +0.28 | 0.94 | 0.0% | +0.11 |
| dark 18–30% | +8.75 | −3.83 | +0.07 | 1.09 | 0.0% | +0.36 |
| very dark 30–43% | +13.71 | −5.22 | +0.25 | 1.29 | 2.0% | +0.53 |

Monte Carlo truth:

| Melanosome fraction | A bias | B bias | C bias | C SD | C >3 | C bias at TSB≥15 |
|---|---|---|---|---|---|---|
| light 1.3–6.3% | −0.43 | −0.55 | +0.45 | 2.92 | 20.2% | +0.01 |
| light-med 6.3–11% | +2.83 | −0.76 | −0.79 | 2.54 | 16.1% | −1.12 |
| moderate 11–16% | +5.65 | −1.10 | −1.51 | 2.61 | 30.8% | −1.85 |
| dark 18–30% | +9.82 | −2.15 | −2.07 | 3.71 | 54.8% | −2.61 |
| very dark 30–43% | +13.93 | −2.53 | −3.07 | 4.52 | 64.9% | −3.20 |

### What this shows, in this simulation

* **The verified MC skin overturns the earlier headline.** With diffusion
  truth, algorithm C was unbiased in every band. With MC truth it
  **under-reads darker skin**: about −3.1 mg/dL in the very dark band, −4 at
  TSB ≥ 15, and 6% with no reading. Most of C's apparent fairness came from
  testing a diffusion model against diffusion data. Under-reading is the
  dangerous direction.
* **Why.** In MC, light crosses the epidermis obliquely, so melanin attenuates
  more than the firmware's two-layer diffusion model assumes, more strongly
  than its near/far path-ratio parameter can absorb (see verification §3). The
  fit then mistakes extra blue loss for something else and lands on too little
  bilirubin.
* **Same direction under both truths.** A over-reads dark skin (+12 to +13
  mg/dL at the very dark end) and B under-reads it. Under MC truth, at the
  very dark end B's bias (−2.5) is smaller than C's (−3.1), but B gives no
  reading for 44% of those babies.
* **The physiological floor stays.** With `k` varying, every algorithm has
  SD ≳ 2.2 mg/dL even on light skin.
* **Next step this points to.** Replace the firmware's diffusion forward model
  with one derived from the MC library (a compressed lookup table), then re-test
  on MC truth with an independent library seed.

Other numbers from the same runs: 0 crashes, and the firmware/host lock-step
difference is exactly 0 in all four sweeps. The median spectral fit takes 2.8–2.9 s
at 64 MHz soft-float (rough cycle model). The MC truth sweeps take about 10 minutes
on 4 cores, compared with about 4 minutes for diffusion truth.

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
* **Compute.** The median fit takes 2.8–2.9 s on a 64 MHz soft-float core
  (rough cycle model). An MCU with an FPU would be much faster.
* **No clinical claims.** Real accuracy needs phantoms and then a clinical study
  against serum bilirubin.

## Next steps

- [x] Replace spectra with tabulated OMLC data
- [x] Monte Carlo truth model, verified against exact and published results
- [ ] MC-derived forward model in the firmware (compressed lookup table), re-tested on an independent MC library
- [ ] Albumin-bound bilirubin spectrum; contact-probe interface (glass, fibre NA)
- [ ] Phantom recipe, matching the Twente 2024 method, then a bench prototype
- [ ] Hardware-FPU target (RV32IMF) and fit-time budget
- [ ] Prior-art and patent search before choosing a license

## License

TBD (not chosen yet, pending a patent decision).
