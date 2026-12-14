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
| Noiseless round trip, the table's own photons (library "mc"), 12 subjects: melanosome 3–43 %, thickness 0.05–0.09 mm, TSB 5–25 | worst tissue-bilirubin error 1.43 µmol/L |
| Same, **independent photons** (library "mc-b") | worst 2.45 µmol/L (≈ 1.2 mg/dL serum at k = 0.12) |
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
D's 0.2 limit, so 861 of 1,000 babies are flagged with no reading. The reverse
also holds: C's residual on MC truth is 0.09–0.18 against D's 0.013–0.016.
This measures how far the two physics models are apart. It does not say which
one is closer to real skin.

**Compute.** Fit D costs roughly 0.3–0.9 billion cycles, about 4–14 s on the assumed
64 MHz soft-float core; the median over the MC sweeps is 485–505 million
cycles, 7.6–7.9 s (C: about 188 million, 2.9 s). About 85 % of D's time is the table
interpolation (`examples/profile.rs`). A core with an FPU, or analytic
Jacobians, would cut this a lot.

## 5. What is still NOT verified

* **The neonatal skin parameters.** Layer thicknesses, scattering, g, fat
  composition and the tissue/serum bilirubin ratio are assumptions.
* **Albumin-bound bilirubin.** Its spectral shift in skin is not modelled.
* **Melanin.** Only the Jacques power law, with no real melanosome spectrum
  or distribution.
* **Probe interface.** The model assumes air above the skin and point-like
  angular acceptance. A real contact probe has glass and fibre NA.
* **Real tissue.** Nothing has been compared with phantoms or with babies.
