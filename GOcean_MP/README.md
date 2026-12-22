# GOcean_MP · Global 1° projection

[Repository overview](../README.md) · [Station model](../Sediment_MP/README.md) · [Data access](../DATA.md)

GOcean_MP applies the fitted Sediment_MP model to a marine grid. The three scenarios change the analytical method label while holding the geographic and environmental inputs fixed. Comparing scenarios helps identify locations where a high relative rank persists across labels.

## Work with the archived grid

Run these commands from the **repository root**. They use the public files only.

```bash
python -m pip install -r requirements.txt
python GOcean_MP/screen.py --output candidates.csv
python GOcean_MP/plot_map.py GOcean_MP/results/GOcean_MP_Abundance.csv map.png
```

The [grid table](results/GOcean_MP_Abundance.csv) contains 46,077 reference rows in the original order. Select `MP_valid = 1` to retain the 44,212 cells with estimates. Blank entries denote missing values. Use `grid_id` for joins and `lon_degE` and `lat_degN` for cell centres. The [field dictionary](fields.json) describes the other columns.

| Analytical scenario | Estimate in items/kg dry sediment | Area-weighted mean | 90th percentile across cells |
| --- | --- | ---: | ---: |
| micro-FTIR | `MP_rep_items_kg` | 188.5 | 200.17 |
| FTIR | `MP_FTIR_items_kg` | 1,213.4 | 1,289.04 |
| ATR-FTIR | `MP_ATR_items_kg` | 408.1 | 432.01 |

All scenarios set the environment to `Seabed`, habitat to `Submerged seabed` and sea to `Unknown`. Year and size limits are unspecified. Differences reflect the composition of the training studies as well as analytical labels. They cannot establish causal effects of laboratory techniques.

[Regional summaries](results/regions.csv) weight estimates by marine area. These estimates describe a mixture of reference periods. Estimating a global mass, stock or flux would require additional information.

## Reproduce the sampling screen

[screen.py](screen.py) verifies the grid and regional summaries. It applies a separate 90th percentile to each scenario using linear interpolation and equal weight per valid cell. Of 2,835 cells meeting all three thresholds, **234** also satisfy all three support conditions.

1. `MP_polar = 0` keeps cell centres below 81° absolute latitude.
2. `MP_method_km ≤ 500` requires proximity to a micro-FTIR development event.
3. `MP_env_match = 1` requires a depth within the reference range and environmental distance at or below the reference cutoff.

The [candidate table](results/repeat_sampling_candidates.csv) covers approximately 1,820,395 km² of marine area. Agreement across scenarios shares the same fitted model. Independent field validation is needed at candidate and comparison sites.

## Coverage and transfer

The ocean mask retains 45,949 cells after excluding the Caspian Sea. The workflow skips 390 cells with no wet extraction pixel and 1,347 with fewer than 12 of 18 environmental fields. The projected area covers 99.72% of the masked wet area. Of the mapped cells, 2,806 use the polar extension.

The standardised scenario gave log R² of 0.1462 at 80 held-out micro-FTIR event locations. Of these, 79 events matched 58 valid grid cells. Averaging observations within each cell before taking `ln(1 + y)` gave a cell-level log R² of **0.0682**, Spearman correlation of 0.4168 and MAE of 185.31 items/kg. See [summary.json](results/summary.json).

For the primary scenario, 200 refits resampled the 904 development blocks with replacement, using seed 927 and fixed kernel settings and feature scaling. The cell percentiles quantify sensitivity to refitting. They leave out other sources of uncertainty and cannot serve as calibrated prediction intervals.

## Rerun the projection with the study inputs

This step requires the [additional study files](../DATA.md), including the fitted station archive, event tables, prepared grid and reference transfer table. Choose a new output folder. Keep `summary.json` beside its corresponding CSV when plotting.

```bash
python GOcean_MP/project.py GOcean_MP/input_grid.csv Sediment_MP rerun
python GOcean_MP/verify.py rerun --regions rerun/regions.csv
python GOcean_MP/screen.py --results rerun
```

To rebuild the prepared grid, supply the source workbook, the R4 folder with `inputs/annual_members.npz` and the original station extractor with its raster sources. References to “supplied” extraction files in the archived field dictionary refer to the original study environment. The extraction environment also needs Rasterio, Pillow and openpyxl. Replace the example paths with the local source locations.

```bash
python GOcean_MP/grid.py /path/to/GOcean_CH4_Flux.xlsx /path/to/GOcean_CH4_R4 /path/to/Station_extraction Sediment_MP new_grid.csv
```

Only the reference geography is used from the methane workbook. Methane fluxes do not enter the station predictor.
