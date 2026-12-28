"""Fit a frozen sorted-cell cosine reference from preselected log1p CP10K panels."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

PANEL = "CD1C CLEC10A CD1E FCER1A FCGR2B CD1A FLT3 CD1B FCN1 VCAN CD14 C5AR1 S100A8 S100A9 FCGR3A FPR1 LILRB2 CSF3R C1QA C1QB C1QC MRC1 MERTK APOE CD163 TREM2 FOLR2 GPNMB MSR1 MARCO".split()


def fit(paths):
    result = {"genes": PANEL, "centroids": {}, "cells": {}}
    for name, path in zip(("DC2", "Monocytes", "Macrophages"), paths, strict=True):
        frame = pd.read_csv(path, index_col=0)
        x = frame[PANEL].to_numpy(dtype=float)
        if (not frame.index.is_unique or len(x) < 20 or not np.isfinite(x).all()
                or x.min() < 0 or x.max() > np.log1p(10000) or not x.any()):
            raise ValueError(f"Invalid log1p CP10K reference panel for {name}")
        result["centroids"][name] = x.mean(axis=0).round(7).tolist()
        result["cells"][name] = len(x)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for group in ("dc2", "monocytes", "macrophages", "output"):
        parser.add_argument(group, type=Path)
    args = parser.parse_args()
    model = fit((args.dc2, args.monocytes, args.macrophages))
    with args.output.open("x", encoding="utf-8") as f:
        json.dump(model, f, indent=2)
        f.write("\n")
