# Melanin-Corrected TcB: a virtual bilirubinometer

A software-only transcutaneous bilirubin (TcB) meter for newborn jaundice
screening, built so it can be tested for **skin-tone bias** before any hardware
exists.

Real firmware runs on an emulated RISC-V microcontroller. The microcontroller's
light-sensing front end looks at a *simulated newborn*. You can boot the
firmware on thousands of virtual babies with light to very dark skin and see
how far each algorithm's reading is from the true serum bilirubin.

> **Status: simulation study.** Every number below comes from simulated optics,
> using approximate spectra and assumed tissue parameters. It shows how the
> algorithms behave, not how accurate a real device would be.
> See [Limitations](#limitations).
> Background and literature: [docs/background.md](docs/background.md).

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

`make run` boots the firmware once and prints its UART output. Example
(very dark skin, true TSB 12 mg/dL):

```text
TcB-RV v0.1  (6 LEDs x 2 detectors)
 LED   rho  gain   signal   R [1/mm^2]
 450  0.8   x64     37093   9.7137e-6
 450  2.0   x64      1405   7.3997e-8
 ...
 850  2.0   x1    1254086   3.5710e-3
fit: melanin OD-thickness 0.0284 mm, blood 0.020, SO2 0.80, mus'500 2.98/mm, near/far path 1.11
fit: tissue bilirubin 24.2 umol/L, rms 0.0426, 45 iters, ...
```

`tcb-emu --help`-style options: `--melanin` (melanosome volume fraction, 0.013–0.43),
`--tsb`, `--t-epi`, `--blood`, `--so2`, `--scat`, `--scat-power`, `--path-near`,
`--path-far`, `--k`, `--seed`, `--ideal` (noise-free device), `--no-cal`.

## What is in the box

| Path | What |
|---|---|
| `crates/tcb-core` | `no_std` library shared by firmware and host: memory map, spectra, optics model, Levenberg–Marquardt fit, algorithms |
| `firmware/` | Bare-metal RV32IM firmware: drivers, auto-gain acquisition, calibration, report |
| `crates/emu` | RV32IM interpreter, ELF loader, SoC peripherals, simulated-newborn optics |
| `crates/emu/src/bin/tcb-emu.rs` | Measure one virtual baby |
| `crates/emu/src/bin/tcb-sweep.rs` | Factory calibration and population evaluation |
| `results/` | Sweep output (CSV + summary) |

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

It uses the same spectra, plus effects the firmware does **not** model or only
partly models:

* **LED bandwidth:** the emulator integrates at 1 nm steps; the firmware uses a coarser quadrature.
* **Epidermal thickness and melanin vary separately.** The firmware only sees their product.
* **Near/far detector path factors differ** (1.2–1.4 near vs 1.0–1.2 far).
* **The scattering power varies** (1.2–1.6); the firmware assumes 1.4.
* **The tissue/serum bilirubin ratio `k` varies** between babies (0.09–0.15).
* **Device:** shot and read noise, dark offset, ±20% per-channel gain spread,
  ±0.5% PGA gain error.

## Results

Run `make sweep` to produce `results/summary.md` (results table to follow).

## Verification

| Check | Result |
|---|---|
| RV32IM edge cases (div/rem by zero, overflow, `mulh*`, shifts, `x0`) | unit tests pass |
| Firmware boots, measures, exits cleanly | e2e test passes |
| Soft-float firmware vs native host fit, same reflectances | **bit-identical** (3 skin tones in tests; every run in sweeps) |
| Fit on noiseless self-generated data, nuisances at prior means | bilirubin within 0.5 µmol/L (proves the solver, **not** the physics) |
| Same, nuisances away from the priors | worst 2.78 µmol/L (≈1.4 mg/dL): weak identifiability, see below |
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
   difference", removed those failures.

## Limitations

* **Not a validation of the physics.** The emulator truth uses the same
  diffusion-model family as the firmware. It cannot reveal where diffusion
  theory itself fails, which is near the source and where μa is not ≪ μs′ in
  the blue. A Monte Carlo truth model is the next step.
* **Approximate spectra.** Haemoglobin and bilirubin tables are hand-transcribed
  approximations at 10 nm. Replace them with the OMLC (Prahl) data before any
  quantitative use.
* **Assumed ranges.** Every parameter range (melanin, epidermis, blood,
  scattering, path factors, `k`, noise, gains) is an assumption, not neonatal
  data. The bias of A and B depends strongly on the path-factor assumption.
* **Identifiability.** Bilirubin trades off against melanin, blood and the path
  ratio. The weak priors shift it by up to ≈1.4 mg/dL even on noiseless data.
* **Compute.** The fit takes about 2.5–4 s on a 64 MHz soft-float core
  (rough cycle model). An MCU with an FPU would be much faster.
* **No clinical claims.** Real accuracy needs phantoms and then a clinical study
  against serum bilirubin.

## Next steps

- [ ] Replace spectra with tabulated OMLC data
- [ ] Monte Carlo two-layer truth model (independent of the fit model)
- [ ] Phantom recipe, matching the Twente 2024 method, then a bench prototype
- [ ] Hardware-FPU target (RV32IMF) and fit-time budget
- [ ] Prior-art and patent search before choosing a license

## License

TBD (not chosen yet, pending a patent decision).
