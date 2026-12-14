#!/bin/sh
# Download the public data sets used by the validation (not committed: they
# belong to their publishers; see validation/README.md for sources and licences).
set -e
cd "$(dirname "$0")"
mkdir -p data
curl -fsSL -o data/nist_skin_reflectance.txt "https://opendata.nist.gov/1832_Data_JResNIST_skinrefl%20v3.txt"
curl -fsSL -o data/wts_1964_d65_10nm.csv "https://registry.color.org/colorimetry-data/data/Wts-1964-D65-380-10-780nm.csv"
echo "ok: validation/data"
