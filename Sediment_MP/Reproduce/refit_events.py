"""Repeat sediment estimates and the source-exclusion check using the study event tables."""
import argparse
import json
import os
from pathlib import Path
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import r2_score


def read_events(folder):
    x = pd.read_csv(folder/"Data/Event_inputs.csv")
    events = pd.read_csv(folder/"Validation/groups.csv",
                         dtype={"date": str}, usecols=["group_id", "site_block", "partition",
                         "records", "observation_ids", "date", "observed_items_kg"])
    observations = pd.read_csv(folder/"Data/Observations.csv",
                               usecols=["group_id", "source_doi", "status"])
    included = observations.loc[observations.status.eq("Included")]
    sources = included[["group_id", "source_doi"]].drop_duplicates()
    if sources.isna().any().any() or not sources.group_id.is_unique:
        raise ValueError("Each included group must have exactly one source DOI.")
    data = x.merge(events, on="group_id", validate="one_to_one", sort=False)
    data = data.merge(sources, on="group_id", validate="one_to_one", sort=False)
    if not len(data) == len(x) == len(events) == len(sources):
        raise ValueError("Group IDs do not match across the supplied data tables.")
    return data.rename(columns={"observed_items_kg": "y"})


def source_check(events, weights, dest):
    from engine import FIELDS, fit, predict, support
    train = events.loc[events.partition.eq("Development")].reset_index(drop=True)
    test = events.loc[events.partition.eq("Holdout")].reset_index(drop=True)
    if set(train.site_block).intersection(test.site_block):
        raise ValueError("Holdout site blocks found in training data.")
    test["excluded_log"] = np.nan
    test["seen"] = False
    for source, subset in test.groupby("source_doi"):
        current = train.loc[train.source_doi.ne(source)]
        model = fit(current[FIELDS], np.log1p(current.y.to_numpy()), weights)
        test.loc[subset.index, "excluded_log"] = predict(model, subset[FIELDS])
        test.loc[subset.index, "seen"] = support(model, subset[FIELDS]).same_method_groups.gt(0).to_numpy()
    if not np.isfinite(test.excluded_log.to_numpy()).all():
        raise ValueError("Incomplete source-excluded predictions.")
    original = pd.read_csv(dest/"validation.csv")
    original = original.loc[original.evaluation.eq("Holdout"), ["group_id", "predicted_log"]]
    test = test.merge(original, on="group_id", validate="one_to_one", sort=False)
    test[["group_id", "site_block", "source_doi", "y", "predicted_log", "excluded_log", "seen"]].to_csv(
        dest/"source_exclusion.csv", index=False, mode="x")
    print("Development sources:", train.source_doi.nunique(), "Holdout sources:", test.source_doi.nunique())
    print("Sources only in holdout:", sorted(set(test.source_doi)-set(train.source_doi)))
    largest = test.source_doi.eq(test.source_doi.value_counts().idxmax())
    for label, rows in [("All", test), ("Largest", test[largest]), ("Others", test[~largest]),
                        ("Seen", test[test.seen]), ("Unseen", test[~test.seen])]:
        for column in ["predicted_log", "excluded_log"]:
            z = rows[column].to_numpy()
            y = rows.y.to_numpy()
            print(label, column, len(y), "log R2", r2_score(np.log1p(y), z),
                  "raw R2", r2_score(y, np.expm1(z)),
                  "rho", spearmanr(y, z).statistic, "median AE", np.median(np.abs(y - np.expm1(z))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="New output directory")
    parser.add_argument("--model", type=Path, default=Path(__file__).resolve().parent.parent,
                        help="Path to the Sediment_MP directory")
    args = parser.parse_args()
    if args.destination.exists():
        parser.error("Use a new output directory.")
    code = args.model/"Reproduce"
    sys.path.insert(0, str(code))
    from validate import validate
    events = read_events(args.model)
    weights = json.loads((code/"weights.json").read_text(encoding="utf-8"))
    validate(events, weights, args.destination)
    ref = pd.read_csv(args.model/"Validation/validation.csv")
    current = pd.read_csv(args.destination/"validation.csv")
    cols = ["evaluation", "group_id", "site_block", "round", "fold"]
    pd.testing.assert_frame_equal(ref[cols], current[cols])
    print("Verified splits:", len(ref), "max absolute log difference:",
          (ref.predicted_log - current.predicted_log).abs().max())
    np.testing.assert_allclose(ref.predicted_log, current.predicted_log, atol=1e-8, rtol=0)
    from package_model import package
    package(args.destination, args.destination / "Sediment_MP.pyz")
    source_check(events, weights, args.destination)


if __name__ == "__main__":
    main()
