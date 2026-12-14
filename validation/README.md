# Validation against public data

Everything else in this repository tests the meter against *simulated* skin.
This folder checks the simulation itself against measurements other people
published. Two kinds of public data exist:

1. **Measured skin reflectance spectra** (NIST, below): tests whether the
   Monte Carlo skin model, with its chromophore spectra and layer structure,
   can reproduce real skin across skin tones.
2. **Clinical TcB–serum bilirubin comparisons by skin tone** (published
   studies, numbers taken from the papers): tests whether the simulated
   *conventional* algorithms err in the same direction as real meters.

No public data set pairs neonatal skin reflectance *spectra* with serum
bilirubin (searched PubMed, PMC, NIST, data.gov; Dec 2026), so the meter's
bilirubin accuracy itself cannot be validated with public data. That needs
phantoms and a clinical study.

## Data (downloaded, not committed)

`./fetch_data.sh` downloads into `validation/data/`:

| File | Source | Licence |
|---|---|---|
| `nist_skin_reflectance.txt` | C. C. Cooksey, D. W. Allen, B. K. Tsai, *Reference Data Set of Human Skin Reflectance*, J. Res. NIST 122:26 (2017), [doi:10.6028/jres.122.026](https://doi.org/10.6028/jres.122.026); data [doi:10.18434/M38597](https://doi.org/10.18434/M38597) | NIST open data licence |
| `wts_1964_d65_10nm.csv` | CIE 1964 10° observer × D65 weighting table, ICC colorimetry data registry ([registry.color.org](https://registry.color.org/colorimetry-data/)) | CIE/ICC published data |

The NIST set: 100 adult volunteers, inner right forearm, 8°/hemispherical
reflectance factor, 250–2500 nm in 3 nm steps, three repeats per subject,
expanded instrument uncertainty 0.0048 (k = 2). Sample port 25 mm, beam about
14 × 6 mm.

## Scripts

| Step | Command | Output |
|---|---|---|
| skin tone from the measured spectrum (no model) | `python3 validation/nist_ita.py` | `nist_ita.csv` |
| fit the MC skin model to every subject | `cargo run --release -p tcb-emu --example nist_fit` | `nist_fit.csv`, `nist_residuals.csv` |
| same with a 0.10 mm epidermis | `... --example nist_fit -- --t-epi 0.10` | `nist_fit_t100.csv`, `nist_residuals_t100.csv` |
| diagnostic: also fit a scale factor on the baseline absorption | `... --example nist_fit -- --free-baseline` | `nist_fit_kb.csv`, `nist_residuals_kb.csv` |

`nist_fit` also prints a forward prediction with literature adult parameters
and a light-budget check at 800 nm (saved for the default run in
`nist_fit_log.txt`). A run takes about 2.5 minutes on 4 cores.

Results and their interpretation are in [docs/verification.md](../docs/verification.md#6-validation-against-public-data).
