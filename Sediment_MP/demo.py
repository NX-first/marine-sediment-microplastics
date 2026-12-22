"""Fit the study's kernel to invented data and estimate three synthetic events."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HOME = Path(__file__).resolve().parent
sys.path.insert(0, str(HOME / "Reproduce"))
from engine import FIELDS, GRID, fit, predict


def main():
    # These artificial values are for a software check only. Coordinates,
    # environmental variables and abundances do not represent field samples.
    rng = np.random.default_rng(42)
    n = 27
    events = pd.DataFrame(rng.uniform(0.1, 1.0, size=(n, len(GRID))), columns=GRID)
    events["lat"] = rng.uniform(-45, 45, n)
    events["lon"] = rng.uniform(-160, 160, n)
    events["depth"] = rng.uniform(20, 2200, n)
    events["year"] = 2020
    events["lo"] = np.nan
    events["hi"] = np.nan
    events["sea"] = "Unknown"
    events["habitat"] = "Submerged seabed"
    events["environment"] = "Seabed"
    events["method"] = ["micro-FTIR", "FTIR", "ATR-FTIR"] * 9
    train = events.iloc[:24][FIELDS]
    test = events.iloc[24:][FIELDS]
    y = 10 + 90 * train["TOC"].to_numpy() + 0.04 * train["depth"].to_numpy()
    weights = json.loads((HOME / "Reproduce" / "weights.json").read_text(encoding="utf-8"))
    model = fit(train, np.log1p(y), weights)
    z = predict(model, test)
    if z.shape != (3,) or not np.isfinite(z).all() or (z < 0).any():
        raise ValueError("Invalid demonstration predictions.")
    print("Synthetic example only. Fitted on 24 invented events.")
    for method, estimate in zip(test["method"], np.expm1(z)):
        print(f"{method:12s}  {estimate:.2f} items/kg")


if __name__ == "__main__":
    main()
