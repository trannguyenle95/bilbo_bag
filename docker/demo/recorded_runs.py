#!/usr/bin/env python3
"""Part 1: the authors' plot_runs_final.py on the recorded runs, against Fig. 5-8.

The script of the authors runs unchanged. Its function extract_arrays() then gives the
curves again, and each is compared with the curve in the paper's vector figures
(paper_curves.csv, made by extract_paper_curves.py).
"""
import os
import runpy
import sys
import warnings
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

LIMIT = 0.01
METHODS = {"none": "none", "flip_only_Opt_DMP": "Opt_DMP"}


def main():
    repo, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    here = Path(__file__).resolve().parent
    out.mkdir(parents=True, exist_ok=True)
    os.chdir(out)
    matplotlib.use("Agg")
    warnings.filterwarnings("ignore")
    script = repo / "SupportScripts" / "plot_runs_final.py"
    sys.argv = [str(script)]
    space = runpy.run_path(str(script), run_name="__main__")
    table = space["df"]
    table.to_csv(out / "final_values.csv")
    print("[runs] table of the authors' script (final values, success rates)")
    print(table.astype(float).round(3).to_string())

    paper = pd.read_csv(here / "paper_curves.csv", keep_default_na=False)
    rows = []
    for (mode, bag, state, method), part in paper.groupby(
            ["mode", "bag", "state", "method"], sort=False):
        source = "flip" if method == "flip_only_Opt_DMP" else mode
        arrays = space["extract_arrays"](source, METHODS.get(method, method), bag, state)
        for metric, data in zip("AVE", arrays[:3]):
            ref = part[part.metric == metric].sort_values("action")
            n = len(ref)
            mean, std = data.mean(axis=1)[:n], data.std(axis=1)[:n]
            line = np.abs(mean - ref["mean"].to_numpy()).max()
            low, high = ref.band_low.to_numpy(), ref.band_high.to_numpy()
            band = max(np.abs(mean - std - low).max(), np.abs(mean + std - high).max())
            rows.append([mode, bag, state, method, metric, data.shape[1], n, line, band])
    result = pd.DataFrame(rows, columns=["mode", "bag", "state", "method", "metric",
                                         "runs_in_curve", "points", "max_diff_mean",
                                         "max_diff_band"])
    result.to_csv(out / "figure_comparison.csv", index=False)
    print("[runs] largest difference to the curves of the paper")
    print(result.round(4).to_string(index=False))
    good = (result[["max_diff_mean", "max_diff_band"]] <= LIMIT).all(axis=1)
    print(f"[runs] curves within {LIMIT}: {good.sum()} of {len(result)} "
          f"({result.points.sum()} points); largest difference: mean "
          f"{result.max_diff_mean.max():.4f}, band {result.max_diff_band.max():.4f}")
    print(f"[runs] C1 {'PASS' if good.all() else 'FAIL'}")
    return 0 if good.all() else 1


if __name__ == "__main__":
    sys.exit(main())
