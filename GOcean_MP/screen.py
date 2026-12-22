"""Reproduce the repeat-sampling screen using the three published grid scenarios."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from verify import check, summary

RESULTS = Path(__file__).resolve().parent / "results"
FIELDS = ["MP_rep_items_kg", "MP_FTIR_items_kg", "MP_ATR_items_kg"]


def screen(grid):
    """Set the three thresholds before applying geographic or environmental filters."""
    valid = grid.loc[grid.MP_valid.eq(1)]
    thresholds = valid[FIELDS].quantile(0.90, interpolation="linear")
    agreement = valid[FIELDS].ge(thresholds, axis="columns").all(axis=1)
    support = (valid.MP_polar.eq(0) & valid.MP_method_km.le(500)
               & valid.MP_env_match.eq(1))
    selected = valid.loc[agreement & support].copy()
    return thresholds, int(agreement.sum()), int(support.sum()), selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS,
                        help="Folder containing the study grid CSV and summary.json")
    parser.add_argument("--output", type=Path, help="Optional new CSV for the selected cells")
    args = parser.parse_args()
    grid = pd.read_csv(args.results / "GOcean_MP_Abundance.csv")
    info = json.loads((args.results / "summary.json").read_text(encoding="utf-8"))
    check(grid, info)
    pd.testing.assert_frame_equal(
        summary(grid), pd.read_csv(RESULTS / "regions.csv"),
        check_dtype=False, check_exact=False, rtol=1e-9, atol=1e-8,
    )
    thresholds, overlap, supported, selected = screen(grid)
    counts = (int(grid.MP_valid.sum()), overlap, supported, len(selected))
    if counts != (44212, 2835, 1586, 234):
        raise ValueError(f"Counts differ from the study results. Got {counts}.")
    area = selected.ocean_area_m2.sum() / 1e6
    np.testing.assert_allclose(area, 1820395.25, rtol=0, atol=0.01)
    print("90th percentiles in items/kg of dry sediment")
    print(thresholds.round(2).to_string())
    print(f"Valid cells: {counts[0]:,}")
    print(f"Upper decile in all three scenarios: {overlap:,}")
    print(f"Cells passing the support screen: {supported:,}")
    print(f"Repeat-sampling candidates: {len(selected)} ({area:,.0f} km^2 of wet area)")
    if args.output:
        if args.output.exists():
            parser.error("Choose a new output file.")
        args.output.parent.mkdir(parents=True, exist_ok=True)
        selected.to_csv(args.output, index=False, mode="x")
        print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
