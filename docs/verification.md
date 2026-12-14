# Verification of the optical models

Every number on this page was produced by the tests or examples named next to
it. Re-run them with `make test`, or a single file with
`cargo test --release -p tcb-emu --test <name> -- --nocapture`.

## 1. Spectra: tabulated data instead of hand-copied values

The haemoglobin and bilirubin tables now come from downloaded source files in `data/`:

| File | Source |
|---|---|
| `data/hemoglobin_prahl.tsv` | S. Prahl (OMLC), compiled from W. B. Gratzer and N. Kollias, 250–1000 nm, 2 nm |
| `data/bilirubin_chloroform_photochemcad.txt` | PhotochemCAD (Du et al. 1998; Dixon et al. 2005) via OMLC, scaled to 55 000 cm⁻¹/M at 450.8 nm |

`tools/gen_spectra.py` turns them into `crates/tcb-core/src/spectra_data.rs`
(400–900 nm, 2 nm). Test: `spectra::tests::tables_match_omlc_source_values`.

The earlier hand-copied haemoglobin table was mostly exact, but it had large
errors exactly where the 450 nm LED's tail sits:

| λ | Species | Old (hand-copied) | OMLC | Error |
|---|---|---|---|---|
| 430 nm | HbO₂ | 320 000 | 246 072 | +30 % |
| 420 nm | Hb | 325 000 | 407 560 | −20 % |
| 740 nm | Hb | 1 240 | 1 115.88 | +11 % |
| 730 nm | Hb | 1 200 | 1 102.2 | +9 % |

The old bilirubin table was an invented shape peaking at 460 nm. The real
spectrum (in chloroform) peaks at 454 nm on the 2 nm grid. Albumin-bound
bilirubin in skin peaks closer to 460 nm; that shift is **not** modelled.
Above 560 nm the source file holds only instrument baseline noise (about 0.2% of
the peak, sometimes negative), so it is set to 0 there.

Melanin and the melanin-free skin baseline still use the Jacques power laws
(Phys. Med. Biol. 58 (2013) R37). They are published fits, not tabulated data.

## 2. Monte Carlo engine (`crates/emu/src/mc.rs`)

MCML-style photon packets (Wang, Jacques & Zheng 1995): Henyey–Greenstein
scattering, Fresnel reflection and refraction at every boundary, and Russian
roulette. Absorption is applied as Beer–Lambert decay along each step, so the
path length in each layer can be stored and re-weighted.

`tests/mc_verification.rs` (each MC value ± 1 standard error):

| Check | Kind | Reference | MC | Pass |
|---|---|---|---|---|
| HG ⟨cos θ⟩, g = −0.3…0.9 | exact | g | all within 3 SE | ✓ |
| Non-scattering slab, Beer–Lambert | exact | e⁻² | identical to 1e-12 | ✓ |
| Clear slab n = 1.5, multiple Fresnel reflections: R | exact | 0.05357 | 0.05360 ± 0.00002 | ✓ |
| … T | exact | 0.55931 | 0.55930 ± 0.00009 | ✓ |
| Energy balance, 3-layer stack | exact | 1 | 1.00000 | ✓ |
| Mean-path invariance ⟨L⟩ = 2d, 4 (μs, g) pairs | exact (Blanco & Fournier 2003; Martelli et al. 2021) | 2.000 | 2.0006–2.0047, all within 3 SE | ✓ |
| Semi-infinite isotropic albedo, ϖ = 0.5 | exact (Chandrasekhar H-function) | 0.11523 | 0.11526 ± 0.00012 | ✓ |
| … ϖ = 0.9 | exact | 0.41495 | 0.41523 ± 0.00027 | ✓ |
| B1: van de Hulst slab, Rd | published | 0.09739 | 0.09718 ± 0.00015 | ✓ |
| B1: van de Hulst slab, Tt | published | 0.66096 | 0.66083 ± 0.00015 | ✓ |
| B2: Giovanelli semi-infinite n = 1.5 | published | 0.2600 | 0.25993 ± 0.00014 (specular + diffuse) | ✓ |
| B3: MCML 3-layer, Rd | published MC | 0.2375 (Gardner 0.2381) | 0.23816 ± 0.00023 | ✓ |
| B3: MCML 3-layer, Tt | published MC | 0.0965 (Gardner 0.0974) | 0.09615 ± 0.00010 | ✓ |
| Radial histogram integrates to Rd | exact | 0.60378 | 0.60372 (+6e-5 beyond 40 mm) | ✓ |
| Far field vs diffusion, ρμs′ = 12 / 15 | approximate | 1 | 0.998 / 0.956 | ✓ |

Benchmark values are quoted from the MCML manual (Wang & Jacques), Tables 6.1, 6.2 and 6.7.

**Interpretation note (B2).** The manual does not say whether Giovanelli's
0.2600 includes the specular reflection. Our diffuse part alone is 0.2199; adding
the analytic specular 0.0400 gives 0.2599. The same code matches B3, which is
diffuse-only, and the exact Fresnel slab, so we read 0.2600 as total
reflectance. The first version of the test compared diffuse-only and failed.

**Diffusion theory is not accurate at the meter's distances.**
`examples/mc_vs_diffusion.rs`, semi-infinite medium, n = 1.4, μa = 0.01, μs′ = 1, g = 0.9:

| ρ·μs′ | 0.5 | 1 | 2 | 3 | 5 | 8 | 12 |
|---|---|---|---|---|---|---|---|
| MC / Farrell | 0.63 | 0.71 | 1.05 | 1.21 | 1.20 | 1.07 | 0.99 |

The meter's detectors sit at ρ·μs′ ≈ 1–13 (0.8 mm at 850 nm on low-scattering
skin, up to 2.0 mm at 450 nm on high-scattering skin). In this homogeneous
test, that is where the firmware's diffusion model is off by up to about 30%.

## 3. Monte Carlo neonatal skin (`crates/emu/src/mc_skin.rs`)

Three layers under air (n = 1.4, g = 0.8):

* **Epidermis:** melanin + baseline, thickness 0.04–0.10 mm.
* **Dermis:** 1.2 mm; blood, baseline, bilirubin.
* **Fat:** semi-infinite; 0.01 mm⁻¹ + 0.5% blood + bilirubin, μs′ = 0.4 × dermis.

Each layer's thickness and composition, g, and n are **assumptions**.
Detectors are 0.2 mm-wide rings at 0.8 and 2.0 mm.

A library of 3 epidermal thicknesses × 8 μs′ values (0.9–7.5 mm⁻¹),
2 million photons each, stores every detected photon's path length per layer.
That is 3.48 million photons, 56 MB, about 5 minutes on 4 cores, cached in `target/mc-cache/`.

`tests/mc_skin.rs`:

| Check | Result |
|---|---|
| Re-weighting stored paths vs a direct simulation at the target absorption (850 nm light, 450 nm light, 450 nm very dark; both detectors) | all within 2.6 SE |
| Discarding photons beyond 10 mm vs 30 mm | ≤ 0.4% change (far detector, weakest absorption) |
| Interpolation, quadratic in ln μs′ and linear in t_epi, at node midpoints | all errors within 3 combined SE (worst: −4.8% ± 4.1% at 450 nm, very dark, far, 1 M-photon test tables) |

The first interpolation scheme, linear in ln μs′, showed a consistent −1.5 to
−2% bias on low-noise channels and was replaced.

**What the MC skin changes** (`examples/truth_compare.rs`, path factors 1, TSB 15).
These are ln(R_MC / R_diffusion), after reference-cap calibration:

| | 450 nm far | 550 nm far | 850 nm far |
|---|---|---|---|
| light (3%) | +0.04 | +0.06 | −0.24 |
| moderate (13%) | −0.68 | −0.48 | −0.46 |
| very dark (38%) | −1.15 | −0.84 | −0.73 |

In MC, diffuse light crosses the epidermis obliquely: its mean path through a
thin layer is longer than the straight down-and-up path the two-layer
diffusion model assumes. So melanin attenuates more than that model predicts,
and the effect grows with melanin. The diffusion truth's "path factors" were a
hand-made stand-in for this; the MC simulates it directly.

## 4. Monte Carlo lookup table in the firmware (algorithm D)

Algorithm D runs the same Levenberg–Marquardt fit as C, but its forward model
is a table of ln R computed from the Monte Carlo skin library instead of the
diffusion dipole (`crates/tcb-core/src/lut.rs`, built by
`crates/emu/src/mc_lut.rs`, `make lut`).

**Table.** For each detector, ln R over:

| Axis | Nodes | Interpolation |
|---|---|---|
| epidermal thickness | 0.04, 0.07, 0.10 mm (the library's) | linear |
| μs′ | the library's 8 values, 0.9–7.5 mm⁻¹ | Catmull–Rom in ln μs′ |
| epidermal optical depth | 24, uniform in ln(OD + 0.1), 0.002–8 | Catmull–Rom |
| dermal μa | 26, log-spaced 0.02–30 mm⁻¹ | Catmull–Rom |
| fat μa | 10, log-spaced 0.01–5 mm⁻¹ | linear |

That is 299 520 entries stored as i16 (ln R × 500): 599 KB, compiled into the
firmware with `include_bytes!` (on a real meter it would sit in flash). Each entry is the exact
re-weighting of the stored photons of one library node. The virtual MCU's
memory was raised from 512 KB to 2 MB to hold it.

The firmware interpolates in fixed point: Q24 weights and i32 × i32 → i64
products, because the RV32IM core has no FPU. Integer arithmetic gives the same
answer on host and MCU, and the sweeps' lock-step check confirms
bit-identical results for both C and D.

The fitted parameters are melanin, blood, SO₂, bilirubin, scattering and
**epidermal thickness**, which replaces C's near/far path ratio. The fat
layer's absorption (0.01 mm⁻¹ + 0.5% blood + bilirubin) and the dermal thickness, g and n are those
of the nominal MC skin: the firmware has to assume them.

`tests/mc_lut.rs`:

| Check | Result |
|---|---|
| Committed table equals a rebuild from the library | byte-identical |
| Interpolation over the absorption axes vs exact re-weighting of the same photons (600 random points with ln R > −20, i.e. above the ADC floor) | \|Δ ln R\| median 0.0006, 95th percentile 0.0029, max 0.018 |
| Interpolation in μs′, vs nodes simulated directly halfway between table nodes (independent photons; 5 μs′ × 3 absorption cases × 2 detectors) | 29 of 30 within 3 SE; worst +1.5 % (3.2 SE, 850 nm light, near detector) |
| Interpolation in thickness, vs direct nodes at 0.055 and 0.085 mm (36 cases) | all within 3 SE; worst +1.8 % (2.6 SE) |
| Weakest channel in both tests (450 nm, dark skin, far detector, R ≈ 10⁻⁷–10⁻⁸ mm⁻², 11 cases) | 9 of 11 errors negative, −19 % at worst (2.2 SE): probably a small under-estimate where the MC data are noisiest |
| Noiseless round trip, the table's own photons (library "mc"), 12 subjects: melanosome 3–43 %, thickness 0.05–0.09 mm, TSB 5–25 | worst tissue-bilirubin error 1.44 µmol/L |
| Same, **independent photons** (library "mc-b") | worst 2.47 µmol/L (≈ 1.2 mg/dL serum at k = 0.12) |
| Firmware vs host, both fits, 3 skin tones | bit-identical |

The truth library also interpolates linearly in thickness, so the sweeps
cannot see the thickness-interpolation error; the direct-node test above is
its only check.

**Three things that went wrong on the way:**

1. **Fixed epidermal thickness.** The first table held only the 0.07 mm nodes
   and used any thickness through its optical depth μa·t. Measured against the
   library's 0.04 and 0.10 mm nodes, that assumption was off by up to
   **0.67 in ln R** (a factor of 2; 450 nm, light skin, far detector, 0.04 mm).
   Same optical depth in a thinner layer is not the same skin: diffuse
   photons travel sideways through the top tenth of a millimetre, and a thin
   epidermis puts dermis there instead. Thickness became a table axis and a fit
   parameter. This is also why the two-layer diffusion model's "epidermis = attenuator"
   picture fails under MC truth.
2. **Linear interpolation was too coarse.** With linear steps in optical
   depth (0.5) and dermal ln μa (0.38), the 95th-percentile error was 0.058
   and the maximum 0.091. A first μs′ test also failed (+4 %), and that turned
   out to be optical-depth interpolation at light skin, not μs′. Catmull–Rom on
   both axes cut the errors to the values in the table above.
3. **A thickness prior that the data could not overrule.** With a prior of
   σ = 0.3 (and even σ = 1) in ln t, the fit stayed at 0.070 mm whatever the
   true thickness, because the data constrain it only weakly. The noiseless
   error was up to 2.6 µmol/L. Without the prior (the table's range bounds it),
   fitted thicknesses follow the truth (0.042–0.099 for 0.05–0.09) and the worst error was 1.4 µmol/L.

**Independent truths for the sweeps.** Grading D on the photons its table came
from would test the arithmetic, not the model. The sweeps therefore also use:

* `mc-b`: same skin structure, **independent seed** (77 000 001 vs 20 261 213).
* `mc-alt`: **different structure**: dermis 0.9 mm (not 1.2), g = 0.85 (not 0.8),
  fat μs′ ratio 0.5 (not 0.4), fat μa 0.02 + 1% blood (not 0.01 + 0.5%). D's
  table does not know about any of this.

**Diffusion truth.** D's table cannot fit reflectances from the diffusion
truth: median residual 0.19–0.38 in ln R (C fits them at 0.014–0.042), above
D's 0.2 limit, so 866 of 1,000 babies are flagged with no reading. The reverse
also holds: C's residual on MC truth is 0.09–0.18 against D's 0.013–0.016.
This measures how far the two physics models are apart. It does not say which
one is closer to real skin.

**Compute, first version.** Fit D cost roughly 0.3–0.9 billion cycles, 4–14 s
on the assumed 64 MHz soft-float core (median over the MC sweeps 485–505
million cycles, 7.6–7.9 s; C about 188 million, 2.9 s). About 85% of D's time
went to table interpolation; each finite-difference Jacobian needs 6 extra
forward evaluations.

### 4.1 Faster fit D

Three changes, each measured:

1. **Analytic Jacobian.** `Lut::point_grad` / `Lut::ln_r_grad` return ln R and
   its derivatives along the table's five axes from one pass over the same
   table entries: the derivatives of the linear and Catmull–Rom weights, divided
   by the axis steps. `fit::jacobian_lut` applies the chain rule to the six fit
   parameters. Check against central finite differences (`tests/mc_lut.rs`,
   `analytic_jacobian_matches_finite_differences`): over 3,600 Jacobian entries
   the relative difference is median 6.3e-5, p99 2.1e-3 and max 4.9e-3.
   C keeps its finite-difference Jacobian, so C's results are unchanged
   bit for bit: all 7,000 C readings in the seven sweeps are identical to the
   previous run (as are A and B); C's cycle counts moved by +0.012% to +0.023%
   because shared code was recompiled.
2. **Step-size stop.** D also stops when every parameter step is below 1e-4.
   On noisy `mc-b` babies (`examples/fit_bench.rs`, 1% noise, ASSUMED) the
   mean went from 51.1 iterations (analytic Jacobian alone, first 200 babies;
   RMS error 2.25 µmol/L) to 33.8 (all 1,000; RMS error 2.21 µmol/L).
3. **One LM run instead of three.** D evaluates the cost at its three melanin
   starts and runs LM only from the lowest. Mean iterations: 33.8 → 9.0;
   forward-plus-Jacobian evaluations 67.4 → 21.5. RMS error 2.205 → 2.198 µmol/L,
   worst 7.62 in both. 62 of the 1,000 readings move by more than 0.5 µmol/L.
   Mean bias by melanosome band changes by at most 0.12 µmol/L, at 0.30–0.50
   (+0.446 → +0.566); SDs are unchanged. One run in the README example moved
   from 36.8 to 38.4 µmol/L (truth 36.9).

Cycles for fit D, the same five `mc-b` babies (TSB 15 mg/dL, melanosome
fraction 0.03–0.40, `tcb-emu --no-cal`):

| Build | Cycles | Time at 64 MHz |
|---|---|---|
| first version, soft-float | 332–612 M | 5.2–9.6 s |
| now, soft-float (RV32IM) | 28–40 M | 0.43–0.63 s |
| now, FPU (RV32IMAFC) | 14–21 M | 0.22–0.32 s |

Readings are identical between the two cores. C on the FPU core takes 16 M cycles
(soft-float 203 M) for the same result. Over the sweeps (1,000 babies each), D's median
fit is 49–55 M cycles (0.77–0.86 s soft-float) under MC truth, against 484–505 M
for the first version. Under diffusion truth, where most of D's fits do not
converge, the median is 318 M (first version 1,947 M).

## 5. FPU core (RV32IMAFC)

The same firmware is also built for `riscv32imafc-unknown-none-elf`: a core
with single-precision hardware floating point, atomics and compressed
(16-bit) instructions. The emulator picks the core from the ELF header
(`cpu::Isa::from_elf_flags`).

| Check | Result |
|---|---|
| F-extension edge cases (NaN-boxing to canonical NaN, `fmin`/`fmax` with ±0 and NaN, saturating `fcvt.w[u].s` in all five rounding modes, `fclass`, single rounding of `fmadd.s`) | unit tests pass (`cpu.rs`) |
| FP instructions trap while `mstatus.FS` = Off; F on an RV32IM core traps | unit test passes; the firmware sets FS in `_start` |
| Compressed decoder vs LLVM: every distinct 16-bit instruction in the FPU firmware (2,659), expanded by the emulator and disassembled by `llvm-objdump`, against LLVM's disassembly of the compressed form | **0 mismatches** (`make check-rvc`; `c.mv` compared as `add rd, x0, rs2` ≡ `mv`) |
| FPU firmware vs native host fit, same reflectances | **bit-identical** for C and D (3 skin tones in the e2e tests) |
| FPU build vs soft-float build, same baby | identical result words (C, D, both TSB readings) |

Bit-identity holds because the firmware only uses IEEE-exact operations that
Rust does not contract into fused multiply-adds, and the elementary functions
(`exp`, `ln`, `pow`) are the same `libm` code on both cores. Only
round-to-nearest-even arithmetic is implemented; a static rounding mode other
than RNE traps as illegal, so it cannot silently give wrong numbers. The FPU
cycle costs (FMA 3, divide and square root 14, everything else 1) are
ASSUMED, like the rest of the cycle model.

## 6. Validation against public data

Sections 1–5 check the code against exact results and against itself. This
section compares the model with measurements made by other people. Scripts
and data sources: [validation/README.md](../validation/README.md).

### 6.1 Adult skin reflectance (NIST)

Data: NIST reference data set of human skin reflectance (Cooksey, Allen &
Tsai, [J. Res. NIST 122:26, 2017](https://doi.org/10.6028/jres.122.026);
data [doi:10.18434/M38597](https://doi.org/10.18434/M38597)). It covers 100
adults, inner forearm, 8°/hemispherical reflectance factor, three repeats per
subject. Skin tone is the ITA° computed from each measured spectrum
(`validation/nist_ita.py`, D65 / CIE 1964 10°, no model involved):

| ITA group | very light | light | intermediate | tan | brown | dark |
|---|---|---|---|---|---|---|
| subjects | 13 | 64 | 13 | 4 | 6 | **0** |

The set has no subject in the darkest ITA group (ITA < −30°; range −23.1° to
61.8°), and only 10 subjects are below 28° (tan or brown), 6 of them below 10°. It cannot test the model on the skin tones
where the meter's bias matters most.

**What is compared.** The skin model of the emulator and of algorithm D:
three layers, the same spectra (melanosome power law, OMLC haemoglobin,
Jacques baseline) and the nominal structure (`mc_skin::NOMINAL`), with the
epidermis fixed at 0.07 mm or 0.10 mm. Photons are tallied in 0.5 mm rings to
25 mm, weighted by the chance that light leaving at that distance from a point
of the 14 × 6 mm beam enters the 25 mm sample port, plus specular reflection.
The model is an adult-skin *instrument* model, not the neonatal probe; the
skin parameters are the variables under test. Script:
`crates/emu/examples/nist_fit.rs`. The ln R grid it interpolates agrees with
the exact photon sum within 0.0020 in ln R (400 random points).

**Forward prediction, no fitting.** Published adult values (μs′(500) =
4.6 mm⁻¹ with power 1.42, skin average from Jacques,
[Phys. Med. Biol. 58:R37, 2013](https://doi.org/10.1088/0031-9155/58/11/R37);
blood 2%, SO₂ 0.7, melanosome fraction 0.02) against the median of the 64
"light" subjects:

| nm | 451 | 499 | 541 | 577 | 601 | 649 | 700 | 751 | 799 | 850 |
|---|---|---|---|---|---|---|---|---|---|---|
| measured | 0.274 | 0.348 | 0.335 | 0.345 | 0.480 | 0.583 | 0.622 | 0.615 | 0.625 | 0.608 |
| model | 0.163 | 0.240 | 0.194 | 0.197 | 0.352 | 0.435 | 0.476 | 0.496 | 0.511 | 0.518 |
| ln(measured/model) | +0.52 | +0.37 | +0.55 | +0.56 | +0.31 | +0.29 | +0.27 | +0.22 | +0.20 | +0.16 |

With literature parameters the model is 15–43% too dark at every wavelength.
At 800 nm this is not the geometry: with no radial cutoff, the port collects
98% of the diffuse light, and replacing the dermis/fat structure by a
homogeneous dermis changes R by 1.6%.

**Free fit.** Five parameters per subject (melanosome fraction, blood
fraction, SO₂, μs′(500) and its power b), 134 points from 450 to 850 nm:

| ITA group | n | RMS ln R (median) | repeat RMS (median) | melanosome fraction, median (range) | 450–500 nm mean residual | 700–850 nm mean residual |
|---|---|---|---|---|---|---|
| very light | 13 | 0.024 | 0.014 | 0.016 (0.009–0.020) | −0.020 | −0.013 |
| light | 64 | 0.023 | 0.016 | 0.020 (0.007–0.028) | −0.016 | −0.010 |
| intermediate | 13 | 0.019 | 0.024 | 0.029 (0.022–0.041) | −0.016 | −0.008 |
| tan | 4 | 0.035 | 0.019 | 0.048 (0.029–0.065) | −0.027 | +0.016 |
| brown | 6 | 0.047 | 0.019 | 0.079 (0.057–0.092) | −0.045 | +0.050 |

(epidermis 0.07 mm; residual = ln measured − ln model. With 0.10 mm: RMS
0.020 overall, brown 0.054; brown residuals −0.056 at 450–500 nm and +0.059
at 700–850 nm.)

What this shows:

* **Ordering of skin tone: yes.** The fitted melanosome fraction follows the
  colorimetric ITA (Pearson r = −0.94), from about 0.016 (very light) to 0.079
  (brown). There is no independent melanin measurement, so the absolute values
  are not validated.
* **Spectral shape: within 2–5%, not within the measurement.** The median misfit
  (0.023 in ln R) is above the subjects' own repeat-to-repeat scatter
  (0.016), and it grows with pigmentation: 0.047 for brown skin.
* **The misfit in darker skin sits where bilirubin is measured.** For brown
  skin the real skin is 4.5% darker than the fitted model at 450–500 nm and
  5% brighter at 700–850 nm. The λ⁻³·³³ melanin power law is too flat for
  these subjects: real pigmented skin absorbs more in the blue, relative to
  the near-infrared, than the model's melanin does. A meter that removes
  melanin with this power law would leave that extra blue absorption in place,
  where the fit would read it as bilirubin. That is an over-read in darker
  skin (inference from adult forearm data, not tested on neonates).
* **The parameters are not physiological.** To fit, the model takes
  μs′(500) at the upper bound of 25 mm⁻¹ for 33 subjects (median 23 mm⁻¹;
  adult literature about 2–5 mm⁻¹), blood fraction at the 0.20 bound for 15,
  and SO₂ at the 0.98 bound for 64. Adding a free scale factor on the
  baseline absorption does not change this (median factor 0.995; started
  from the five-parameter optimum, `--free-baseline`). The cost function also
  has a more physiological minimum: the same six-parameter fit started from the
  default point (not from the five-parameter optimum) ended at median
  μs′(500) 3.2 mm⁻¹ and blood 0.6%, with a worse median RMS of 0.036. So the skin
  model is flexible enough to reproduce adult spectra, but only by trading
  blood against scattering. **The NIST data do not validate the model's
  parameter values, and they say the model's skin is too absorbing for its
  scattering.**
* **The unfitted 410–448 nm band:** measured light skin is 0.21–0.23 darker in
  ln R than the fitted model predicts there, and brown skin 0.08 brighter. The model has no
  carotenoid absorber, and the fitted blood/SO₂ values are at their bounds, so
  this band is not interpreted further.

Files: `validation/nist_fit.csv` (per subject), `validation/nist_residuals.csv`
(mean residual spectrum per ITA group), `validation/nist_fit_log.txt`, plus
`_t100` (0.10 mm epidermis) and `_kb` (free baseline) variants.

### 6.2 Clinical TcB studies (direction of the bias)

No public data set pairs neonatal skin reflectance spectra with serum
bilirubin (searched PubMed, PMC, NIST and data.gov, December 2026). The
published clinical comparisons can still be compared with the simulated
*conventional* algorithms, for the **direction** of the bias in dark skin.
The numbers below are taken from the papers' abstracts.

| Study | Meter | Infants | Dark-skin finding |
|---|---|---|---|
| Maisels et al., [Pediatrics 113:1628 (2004)](https://pubmed.ncbi.nlm.nih.gov/15173483/) | JM-103 (dual optical path) | 849 (253 Black), 3 US hospitals | TcB and TSB differ by ≥ 3 mg/dL in 17.4% of Black infants vs 2% of white; in those Black infants TcB was always **higher** than TSB |
| Olusanya et al., [Pediatrics 138:e20160907 (2016)](https://pubmed.ncbi.nlm.nih.gov/27577578/) | BiliChek and JM-103 | 1,553 infants, 2,107 paired measurements, Nigeria | TcB **over**estimated TSB by ≥ 2 mg/dL in 64.5%, ≥ 3 mg/dL in 42.7%; **under**estimated by ≥ 3 mg/dL in 0.5% |
| Maya-Enero et al., [Eur J Pediatr 180:607 (2021)](https://pubmed.ncbi.nlm.nih.gov/33409587/) | TcB meter | 1,359 (23 in the darkest colour group), Spain | TcB **over**estimates serum bilirubin more in dark-skinned neonates |
| Plaza et al., [Children 12:643 (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12109768/) | TcB meter (model not named in the abstract) | 148, Spain | TcB − serum −0.19 in White/Caucasian (n = 58) vs **+2.47** in Black/African (n = 22); unit not stated in the abstract |

Simulated bias in the two darkest bands, `mc-b` truth, light-skin
calibration (mg/dL, from [results/mc-b/summary.md](../results/mc-b/summary.md)):

| Algorithm | dark 18–30% | very dark 30–43% | Direction vs clinic |
|---|---|---|---|
| A: single path, no melanin correction | +8.78 | +12.49 | **same** (over-read), larger |
| B: dual path (JM-103/105 principle) | −2.02 | −2.58 | **opposite**: simulation under-reads |
| C: diffusion model fit | −1.94 | −3.17 | no clinical comparator |

**B disagrees with the clinic.** Real dual-path meters over-read Black
infants; the simulated dual-path algorithm under-reads them. The simulation
therefore misses something that real dark skin does to a dual-path meter, and
its predictions for B are not trustworthy. One candidate, from §6.1: the
model's melanin spectrum is too flat for pigmented skin, so real dark skin has
extra blue absorption that the model's melanin does not produce. That would
push a dual-path meter towards over-reading. This is a hypothesis; it has not
been tested. Two other differences are certain but their effect is untested:
real meters are calibrated on their own (mostly light-skinned) cohorts with
proprietary algorithms, and the simulated probe geometry is not the JM's.

Algorithms C and D have no clinical counterpart. Their skin-tone results rest
on the same model that §6.1 shows to be imperfect for pigmented adult skin.

## 7. What is still NOT verified

* **The neonatal skin parameters.** Layer thicknesses, scattering, g, fat
  composition and the tissue/serum bilirubin ratio are assumptions.
* **Albumin-bound bilirubin.** Its spectral shift in skin is not modelled.
* **Melanin.** Only the Jacques power law, with no real melanosome spectrum
  or distribution. Against NIST adult spectra (§6.1) this power law leaves a
  residual in brown skin of −0.045 in ln R at 450–500 nm and +0.050 at
  700–850 nm, and the model reaches the measured brightness only with
  non-physiological scattering and blood.
* **Probe interface.** The model assumes air above the skin and point-like
  angular acceptance. A real contact probe has glass and fibre NA.
* **Real tissue.** Nothing has been compared with phantoms or with babies.
  The only real-tissue data used are adult forearm spectra with no subject in
  the darkest ITA group (§6.1), and clinical bias directions (§6.2).
