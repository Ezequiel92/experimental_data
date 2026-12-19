#!/usr/bin/env python3
"""
Extract a subset of columns from the PHANGS v4.0 'annulus_0p5kpc' mega-tables
(Sun et al. 2022, 2023) and write one simple, metadata-free CSV per galaxy.

Each table holds measurements in 500 pc wide radial bins. Conventions in the
release: NaN means no data; a value of 0 with a finite error is a non-detection.

Usage:
    python read_ecsv.py ./ECSVs ./CSVs
"""

import sys
import glob
import os
from astropy.table import Table

COLUMNS = [
    "r_gal",                    # Galactocentric radius [kpc]
    "Zprime",                   # Gas-phase metallicity [Z_sun]
    "Sigma_mol",                # Molecular gas surface density [M_sun pc^-2]
    "e_Sigma_mol",
    "Sigma_atom",               # Atomic gas surface density [M_sun pc^-2]
    "e_Sigma_atom",
    "Sigma_star",               # Stellar mass surface density [M_sun pc^-2]
    "e_Sigma_star",
    # SFR surface density [M_sun yr^-1 kpc^-2]
    "Sigma_SFR_FUVW4recal",     # GALEX FUV + WISE4, recalibrated (Belfiore et al. 2023 - https://doi.org/10.1051/0004-6361/202244863)
    "e_Sigma_SFR_FUVW4recal",
    "Sigma_SFR_NUVW4",          # GALEX NUV + WISE4 (Leroy et al. 2019 - https://doi.org/10.3847/1538-4365/ab3925)
    "e_Sigma_SFR_NUVW4",
    "Sigma_SFR_W4ONLY",         # WISE4 only (Leroy et al. 2019 - https://doi.org/10.3847/1538-4365/ab3925)
    "e_Sigma_SFR_W4ONLY",
]

def main():
    if len(sys.argv) < 3:
        print("Usage: python read_ecsv.py <input_folder> <output_folder>")
        sys.exit(1)

    in_dir  = sys.argv[1]
    out_dir = sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)

    # Match any file as long as "annulus_0p5kpc" is in the name
    pattern = os.path.join(in_dir, "*annulus_0p5kpc*")
    files   = sorted(glob.glob(pattern))

    if not files:
        print(f"No files matching '*annulus_0p5kpc*' found in {in_dir}")
        sys.exit(1)

    for fpath in files:
        fname = os.path.basename(fpath)
        galaxy_name = fname.split("_annulus_0p5kpc")[0]

        t = Table.read(fpath)

        missing = [c for c in COLUMNS if c not in t.colnames]
        if missing:
            print(f"[{galaxy_name}] Warning: missing columns {missing}, skipping those.")

        cols_present = [c for c in COLUMNS if c in t.colnames]
        subset = t[cols_present]

        out_path = os.path.join(out_dir, f"{galaxy_name}.csv")
        subset.write(out_path, format="csv", overwrite=True)
        print(f"Wrote {out_path} ({len(subset)} rows, {len(cols_present)} columns)")


if __name__ == "__main__":
    main()
