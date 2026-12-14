#!/usr/bin/env python3
"""Print README result tables from results/<truth>/summary.md (no hand-copied numbers).

usage: tools/results_tables.py results/mc-b [results/mc-b-device-only ...]
"""
import sys

COLS_FULL = ["A bias", "A none", "B bias", "B none", "C bias", "C SD", "C none",
             "D bias", "D SD", "D >3", "D none", "C bias, TSB≥15", "D bias, TSB≥15"]
COLS_DEVICE = ["A bias", "B bias", "C bias", "C SD", "D bias", "D SD", "D >3", "C bias, TSB≥15", "D bias, TSB≥15"]


def read(path):
    rows = [l.strip() for l in open(f"{path}/summary.md", encoding="utf-8") if l.startswith("|")]
    head = [c.strip() for c in rows[0].strip("|").split("|")]
    out = []
    for r in rows[2:]:
        cells = [c.strip() for c in r.strip("|").split("|")]
        out.append(dict(zip(head, cells)))
    return out


def fmt(v):
    if v.startswith("NaN"):  # no readings in this band
        return "—"
    return v.replace("-", "−") if v[:1] in "+-" else v


def table(path, cols):
    data = read(path)
    names = [c.replace("TSB≥15", "TSB ≥ 15") for c in cols]
    print("| Melanosome fraction | " + " | ".join(names) + " |")
    print("|---" * (len(cols) + 1) + "|")
    for d in data:
        name = d["melanosome fraction"].replace("1.3- 6.3%", "1.3–6.3%").replace("6.3-11%", "6.3–11%") \
            .replace("11-16%", "11–16%").replace("18-30%", "18–30%").replace("30-43%", "30–43%")
        name = " ".join(name.split())
        print(f"| {name} | " + " | ".join(fmt(d[c]) for c in cols) + " |")
    print()


for p in sys.argv[1:]:
    print(f"<!-- {p} -->")
    table(p, COLS_DEVICE if "device-only" in p else COLS_FULL)
