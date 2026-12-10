#!/usr/bin/env python3
"""Download SPHEREx L2 cutouts in parallel for a specified list of targets."""
import sys
import pandas as pd
import numpy as np
from importlib.machinery import SourceFileLoader

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
eng = SourceFileLoader("eng", f"{WORKDIR}/02_spherex_photometry_engine.py").load_module()


def main():
    keys = sys.argv[1:]
    max_workers = min(4, int(os.environ.get("MAX_WORKERS", "2")))
    dr4 = pd.read_csv(f"{WORKDIR}/catalogs/hephaistos_gaia_dr4.csv", dtype={"source_id": np.int64})
    by_lbl = {r["label"]: r for r in dr4.to_dict("records")}

    # Extra controls if passed
    neg = pd.read_csv(f"{WORKDIR}/negative_controls.csv", dtype={"source_id": np.int64})
    by_neg = {f"NegCtrl_{i+1:02d}": r for i, r in enumerate(neg.to_dict("records"))}
    extras = {
        "PosCtrl_PAH_IRAS16329": {"ra": 246.8368449, "dec": 82.7607835},
        "PosCtrl_PAH_W0735": {"ra": 113.7701419, "dec": -59.7701115},
    }

    for k in keys:
        if k in by_lbl:
            info = by_lbl[k]
        elif k in by_neg:
            info = by_neg[k]
        elif k in extras:
            info = extras[k]
        else:
            print(f"[SKIP] Unknown key {k}", flush=True)
            continue
        print(f"[START] {k} (RA={info['ra']:.6f}, Dec={info['dec']:.6f})", flush=True)
        eng.download_cutouts_for_target(k, info["ra"], info["dec"], size_deg=0.04, max_workers=max_workers, strip_epsf=True)


if __name__ == "__main__":
    import os
    main()
