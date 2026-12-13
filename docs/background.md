# Melanin-Corrected Transcutaneous Bilirubinometer (TcB)

A low-cost transcutaneous bilirubin meter designed to work just as accurately on dark skin as on light skin.

> Background and literature review. The virtual device that implements this lives in the repository root, see [README](../README.md).

---

## The problem

Newborn jaundice is screened with transcutaneous bilirubin (TcB) meters, which shine light on the skin and read what comes back. These meters are known to be less accurate on darker skin.

### The bias exists, but its direction isn't fixed

- In older clinical data on the JM-103, TcB was off from serum bilirubin by ≥3 mg/dL in **2% of white infants vs 17.4% of Black infants**, and TcB always read *higher* than serum in those Black infants.
  [Am Fam Physician 2005;71(5):976-978](https://www.aafp.org/afp/2005/0301/p976a.html)
- A 2024 controlled phantom study found the **opposite**: darker mimicked skin and higher bilirubin both made TcB read *lower*. The authors note that earlier studies reported both over- and underestimation as pigmentation increases.
  [Pediatric Research, 2024](https://www.nature.com/articles/s41390-024-03081-y)
- **Underestimation is the dangerous direction**, because a jaundiced baby gets missed.
- So the bias isn't a fixed offset you can subtract. It changes with bilirubin level and with the device.

### Root causes

1. **Two wavelengths can't separate three absorbers.** Common meters measure near bilirubin's ~450 nm peak and use ~550 nm to correct for hemoglobin. That gives two measurements for three unknowns (bilirubin, hemoglobin, melanin). Melanin absorbs strongly in the blue, right on top of bilirubin's peak.
2. **Skin layers and scattering.** In phantoms, realistic changes in bone depth and scattering shifted readings by up to **72 µmol/L**, far beyond the specified ±25.5 µmol/L.
   [PMC6768284](https://pmc.ncbi.nlm.nih.gov/articles/PMC6768284)
3. **Very little ground-truth data for dark-skinned newborns.** Picterus is running trials in Uganda specifically to gather high-melanin, wide-bilirubin-range data.
   [NCT05365399](https://clinicaltrials.gov/study/NCT05365399)
4. **Ethnicity is a poor proxy for skin tone.** One study built its own neonatal color scale for this reason. This matters a lot for India's range of skin tones.
   [Eur J Pediatr 2020](https://link.springer.com/content/pdf/10.1007/s00431-020-03885-0.pdf)

---

## What has been tried

| Approach | Idea | Limitation |
|---|---|---|
| **Full-spectrum fitting** (e.g. BiliCheck) | Multi-wavelength reflectance; separate melanin, blood and maturity from bilirubin ([J Perinatol](https://www.nature.com/articles/7210592.pdf), [US5353790](https://patents.google.com/patent/US5353790)) | Residual skin-tone bias still found in 2024 |
| **Diffusion-theory model** (450–600 nm) | Convert reflectance to absorption and scattering coefficients ([PMC6583349](https://pmc.ncbi.nlm.nih.gov/articles/PMC6583349)) | Single-layer skin model; melanin actually sits in a thin top layer |
| **Sclera imaging** | Avoid skin entirely by imaging the white of the eye ([PMC7051077](https://pmc.ncbi.nlm.nih.gov/articles/PMC7051077)) | Hard to image a newborn's eye; ambient light and camera response |
| **Smartphone + ML** | Camera image with a color-calibration card ([NTU](https://dr.ntu.edu.sg/server/api/core/bitstreams/89405b79-0db5-41cc-bc59-3ef84056f68d/content)) | Camera RGB limits; only as fair as the training data |

---

## Proposed approach

Combine three ideas that, together, seem underexplored for a cheap device:

### 1. Spatially resolved reflectance
Use 2–3 source–detector distances:
- **Short distance** → mostly epidermis (melanin)
- **Long distance** → reaches dermis (bilirubin)

Commercial meters already have a short and a long optical path, but only feed them into the two-wavelength calculation.

### 2. Red/NIR melanin anchor
Measure at ~650–850 nm, where bilirubin doesn't absorb and hemoglobin absorbs little. Fit melanin's smooth absorption curve there, extrapolate it back to 450 nm, and subtract it.

### 3. Two-layer inversion, small enough for an MCU
A thin epidermis (melanin) over a dermis (bilirubin, hemoglobin, scattering). Solve for the layer parameters on-device (embedded C / Rust).

### Hardware sketch

- **LEDs:** ~450, 470, 500, 550, 660, 850 nm
- **Detectors:** 2–3 photodiodes at different source–detector separations
- **Front end:** the same LED + photodiode + TIA architecture as a pulse oximeter, so it can share a platform with melanin-corrected SpO₂

---

## Validation plan

1. **Phantoms (no babies needed).** Layered phantoms with set melanosome fractions and bilirubin levels, following the 2024 method from the Bosschaart group (University of Twente).
2. **Simulation.** Monte Carlo light transport in two-layer skin to generate training and test spectra across the full skin-tone range.
3. **Clinical.** Comparison against serum bilirubin. Needs a hospital partner and ethics approval.

---

## Why it matters

- Commercial TcB meters are expensive.
- India covers the full range of skin tones and screens a very large number of newborns for jaundice.
- A low-cost meter calibrated for skin tone has a strong case.

**Hard parts:** CDSCO (India's medical device regulator) approval, and keeping calibration consistent from one unit to the next.

---

## Next steps

- [ ] Write out the two-layer model maths
- [ ] Prior-art and patent search on spatially resolved + NIR-anchor TcB
- [ ] Monte Carlo simulation of the forward model
- [ ] Phantom recipe and first optical bench
- [ ] MCU-sized inversion (embedded C / Rust)

## License

TBD.
