# Data sources and reproducibility

[Overview](README.md) · [Station model](Sediment_MP/README.md) · [Grid projection](GOcean_MP/README.md)

## What the public files support

| Task | Included files | Additional inputs |
| --- | --- | --- |
| Exercise the station model on synthetic data | [Demo](Sediment_MP/demo.py), [engine](Sediment_MP/Reproduce/engine.py) and [kernel weights](Sediment_MP/Reproduce/weights.json) | None |
| Inspect validation results | [Round scores](Sediment_MP/Validation/metrics.csv), [fold scores](Sediment_MP/Validation/fold_metrics.csv) and [intervals](Sediment_MP/Validation/holdout_intervals.csv) | None |
| Redraw the map, check regional summaries and recover 234 repeat-sampling candidates | [Grid estimates](GOcean_MP/results/GOcean_MP_Abundance.csv), [summary](GOcean_MP/results/summary.json), [regions](GOcean_MP/results/regions.csv) and [screening code](GOcean_MP/screen.py) | None |
| Fit the study model, predict new events or regenerate the original global estimates | [Station source](Sediment_MP/Reproduce/) and [projection script](GOcean_MP/project.py) | Study files listed below |

The study archive includes harmonised measurements from multiple sources. The archived Python application contains a compressed table of observed and predicted event values as well as fitted parameters. Both the event tables and the application are outside the public release. The source catalogue links to the original records. The harmonised study files have no public accession listed here. For access enquiries, contact the study authors and identify the files you need.

## Additional study files

Paths below are relative to the repository root. Keep the original file names, column order and input precision. Exact workbook reconstruction checks file hashes, so avoid resaving inputs in a spreadsheet editor.

| Operation | Files required in addition to the public release |
| --- | --- |
| Run the fitted predictor | `Sediment_MP/Sediment_MP.pyz` and a completed [full input template](Sediment_MP/Examples/Full_template.csv). The holdout example uses `Sediment_MP/Examples/Holdout_inputs.csv`. |
| Use the short station template | The fitted predictor, `Station_extraction` software and its offline environmental data. |
| Refit from event tables and check source exclusion | Under `Sediment_MP/`, supply `Data/Event_inputs.csv`, `Data/Observations.csv`, `Validation/groups.csv` and `Validation/validation.csv`. |
| Rebuild from source records | The original `Marine_Sediment_Microplastics.xlsx` workbook, `Sediment_MP/Data/Environment.csv` and `Sediment_MP/Validation/validation.csv`. See [input hashes](Sediment_MP/Reproduce/input_hashes.json). |
| Run the 200-refit grid projection | `Sediment_MP/Sediment_MP.pyz`, `Sediment_MP/Data/Event_inputs.csv`, `Sediment_MP/Validation/groups.csv` and `GOcean_MP/input_grid.csv`. |
| Verify a new projection against the cell-level holdout | The archived `GOcean_MP/results/transfer_check.csv` and the newly generated projection files. |
| Reconstruct environmental grid inputs | Reference workbook, R4 ocean mask and original station extraction data described in the [grid instructions](GOcean_MP/README.md). |

## Provenance and attribution

[Sources.csv](Sediment_MP/Data/Sources.csv) lists the 26 sources that contributed 2,547 abundance records. It gives the DOI, authors, source tables, record counts and terms recorded in the study workbook. Of these sources, 23 contributed the 2,299 records retained in 1,292 sampling events. The catalogue does not include the separate particle-only source. Event aggregation, unit screening, eligibility rules and spatial grouping are described in the [station documentation](Sediment_MP/README.md).

- The largest compilation is [Feng (2025)](https://doi.org/10.5281/zenodo.17406794). Its source entry records [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- The UK shelf and slope core data come from [Kukkola et al. (2022)](https://doi.org/10.14466/CefasDataHub.129). The catalogue records the Open Government Licence v3.0 for this source.
- [Bergmann et al. (2017)](https://doi.pangaea.de/10.1594/PANGAEA.879736) distribute their Arctic sediment dataset under [CC BY-NC-ND 3.0](https://creativecommons.org/licenses/by-nc-nd/3.0/). Check each provider’s record before reusing or redistributing source materials.
- [Grid_dictionary.csv](Sediment_MP/Data/Grid_dictionary.csv) identifies environmental fields and source notes. Some legacy raster versions remain unverified. The grid uses reference geography from the GOcean workbook, its R4 ocean mask and [NOAA ETOPO 2022](https://doi.org/10.25921/fd45-gt74) bathymetry for wet-pixel selection.

The [MIT License](LICENSE) applies to original code and associated software documentation. This release grants no blanket MIT licence over observation records, geographic or environmental layers, derived data tables, maps or third-party materials. When reporting results, identify the source datasets and the software version used.
