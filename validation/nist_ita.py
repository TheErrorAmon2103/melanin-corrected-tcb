#!/usr/bin/env python3
"""Skin tone of each NIST subject from the measured spectrum alone (no model).

Inputs (downloaded by validation/fetch_data.sh, not committed):
  validation/data/nist_skin_reflectance.txt   Cooksey, Allen & Tsai (2017), NIST, doi:10.18434/M38597
  validation/data/wts_1964_d65_10nm.csv       CIE 1964 10° observer x D65 weights (ICC colorimetry registry)
Output: validation/nist_ita.csv  subject, L*, a*, b*, ITA° (individual typology angle), category.
ITA = atan((L* - 50) / b*) in degrees; categories after Chardon et al. (1991) / Del Bino et al. (2006).
"""
import csv, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def load_nist():
    rows = list(csv.reader(open(os.path.join(DATA, "nist_skin_reflectance.txt"), encoding="latin-1")))
    hdr = next(i for i, r in enumerate(rows) if r and r[0].startswith("Wavelength"))
    subj_row = rows[hdr - 1]
    cols = [i for i, c in enumerate(rows[hdr]) if c.strip() == "Average"]
    names = [subj_row[i - 3].strip() for i in cols]  # "Subject N" sits above R1
    wl, spec = [], {n: [] for n in names}
    for r in rows[hdr + 1:]:
        if not r or not r[0].strip():
            continue
        wl.append(float(r[0]))
        for n, i in zip(names, cols):
            spec[n].append(float(r[i]))
    return wl, spec


def interp(x, xs, ys):
    for k in range(len(xs) - 1):
        if xs[k] <= x <= xs[k + 1]:
            t = (x - xs[k]) / (xs[k + 1] - xs[k])
            return ys[k] + t * (ys[k + 1] - ys[k])
    raise ValueError(x)


def lab(wl, r, wts):
    X = sum(w[1] * interp(w[0], wl, r) for w in wts)
    Y = sum(w[2] * interp(w[0], wl, r) for w in wts)
    Z = sum(w[3] * interp(w[0], wl, r) for w in wts)
    Xn, Yn, Zn = (sum(w[i] for w in wts) for i in (1, 2, 3))
    f = lambda t: t ** (1 / 3) if t > (6 / 29) ** 3 else t / (3 * (6 / 29) ** 2) + 4 / 29
    fx, fy, fz = f(X / Xn), f(Y / Yn), f(Z / Zn)
    return 116 * fy - 16, 500 * (fx - fy), 200 * (fy - fz)


def category(ita):
    for lo, name in [(55, "very light"), (41, "light"), (28, "intermediate"), (10, "tan"), (-30, "brown")]:
        if ita > lo:
            return name
    return "dark"


def main():
    wl, spec = load_nist()
    wts = [list(map(float, r)) for r in csv.reader(open(os.path.join(DATA, "wts_1964_d65_10nm.csv"), encoding="utf-8-sig"))]
    out = []
    for n, r in spec.items():
        L, a, b = lab(wl, r, wts)
        ita = math.degrees(math.atan2(L - 50, b))
        out.append((n, L, a, b, ita, category(ita)))
    with open(os.path.join(HERE, "nist_ita.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["subject", "L*", "a*", "b*", "ITA_deg", "category"])
        for o in out:
            w.writerow([o[0], f"{o[1]:.2f}", f"{o[2]:.2f}", f"{o[3]:.2f}", f"{o[4]:.1f}", o[5]])
    cats = {}
    for o in out:
        cats[o[5]] = cats.get(o[5], 0) + 1
    print(f"{len(out)} subjects; ITA range {min(o[4] for o in out):.1f} to {max(o[4] for o in out):.1f} deg")
    for c in ["very light", "light", "intermediate", "tan", "brown", "dark"]:
        print(f"  {c:12s} {cats.get(c, 0)}")


if __name__ == "__main__":
    main()
