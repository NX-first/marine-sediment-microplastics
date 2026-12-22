# Sediment_MP · Sampling-event model

[Repository overview](../README.md) · [Global projection](../GOcean_MP/README.md) · [Data access](../DATA.md)

The response is the arithmetic mean of reported microplastic abundances within a sampling event, in items per kilogram of dry sediment. An event groups observations with the same coordinates, reported date, method and particle-size limits. Replicates and core layers can contribute to one event, so the estimate cannot resolve depth within a core.

## Run a self-contained example

Run all commands on this page from the **repository root**. Python 3.13 was used for testing.

```bash
python -m pip install -r requirements.txt
python Sediment_MP/demo.py
```

The example generates 24 synthetic training events and three test events. It uses the study’s [kernel settings](Reproduce/weights.json) and the same [fitting and prediction functions](Reproduce/engine.py) used in the study. The expected synthetic predictions are 89.50, 115.88 and 85.70 items/kg. These values only check that the software runs.

## Prepare station inputs

Start with [Full_template.csv](Examples/Full_template.csv). Use UTF-8, one row per event, and the exact headers in [Input_fields.csv](Data/Input_fields.csv). [Grid_dictionary.csv](Data/Grid_dictionary.csv) documents the larger environmental archive. The model uses 18 of its environmental fields.

| Inputs | Conventions |
| --- | --- |
| `group_id` | Unique event identifier for linking predictions to input rows. |
| `lat`, `lon`, `depth` | Signed decimal degrees with absolute latitude below 81° and longitude from −180° to 180°. Supply positive water depth in metres. |
| `year`, `lo`, `hi` | Integer year and lower and upper particle-size limits in µm. Leave unavailable values blank. |
| `method`, `sea`, `habitat`, `environment` | Use [recorded labels](Data/Context_values.csv) when they apply. Use `Unknown` for missing context. |
| Environmental fields | Keep all 18 columns. Leave missing measurements blank. At least one field must be available, and fewer than 12 produces a sparse-grid flag. |

## Use the fitted study archive

The following commands require the **additional files** in [Data access](../DATA.md). The archived program is a Python zip application. Its readable sources are [cli.py](Reproduce/cli.py) and [engine.py](Reproduce/engine.py). The 19 kernel weights in `weights.json` alone cannot reproduce the fitted predictor.

```bash
python Sediment_MP/Sediment_MP.pyz Sediment_MP/Examples/Holdout_inputs.csv predictions.csv
```

The study example produces 255 rows. Replace the input path with your own completed full template to predict new events. Output files must have new names.

- `predicted_log` gives the fitted value on the `ln(1 + y)` scale. `predicted_items_kg` gives `exp(predicted_log) − 1`.
- `support` flags sparse environmental inputs or limited representation of the method and region. It does not give a prediction interval.
- `high_1000` applies a descriptive cutoff of 1,000 items/kg. This cutoff has no regulatory meaning.

With the original offline `Station_extraction` software and raster sources, use the [short template](Station_template.csv) and supply the extractor directory. Replace the example paths below.

```bash
python Sediment_MP/Sediment_MP.pyz --stations --extractor /path/to/Station_extraction stations.csv predictions.csv
```

## Refit and check the study results

This step requires [four additional study tables](../DATA.md#additional-study-files). Use the [recorded dependency versions](Reproduce/requirements.txt) and choose a new output directory for each run. The following route starts from the harmonised event tables, preserves the original partitions and checks all 20,995 validation predictions. It also refits the model separately after excluding each holdout source DOI from development.

```bash
python -m pip install -r Sediment_MP/Reproduce/requirements.txt
python Sediment_MP/Reproduce/refit_events.py refit
python Sediment_MP/Reproduce/intervals.py
```

The first analysis writes a fitted archive, validation tables and `source_exclusion.csv` under `refit/`. The second uses the archived validation table to resample 226 holdout blocks 5,000 times. See [holdout intervals](Validation/holdout_intervals.csv).

To reconstruct grouping and splitting from the original workbook, use this alternative entry point. It checks the [input hashes](Reproduce/input_hashes.json) of the workbook and environmental extract. Add `--retune` only to repeat kernel-weight selection on development data.

```bash
python Sediment_MP/Reproduce/reproduce.py outputs/from_workbook --workbook /path/to/Marine_Sediment_Microplastics.xlsx
```

## Validation design

Of 2,547 observation records, 2,299 met the unit and latitude criteria. They formed 1,292 events. Linking nearby sites within 1 km or sites with the same source DOI and station identifier produced 1,130 blocks. The holdout contained 226 blocks. Development used 904 blocks with 20 rounds of shuffled five-fold cross-validation.

The model combines spatial, depth, environmental and sampling-context similarities. Within each fit it scales environmental variables by training medians and interquartile ranges and records missingness. Five Cauchy reweighting steps reduce the influence of large log residuals.

| Evaluation | Events | Log R² | Original-scale R² | MAE (items/kg) |
| --- | ---: | ---: | ---: | ---: |
| Development, mean across rounds | 1,037 | 0.8242 | 0.2996 | 6,723 |
| Holdout with reported context | 255 | 0.8626 | 0.2718 | 9,313 |

The holdout median absolute error was 104.58 items/kg. Two extreme observations accounted for 90.8% of the original-scale squared error. With each test source excluded from development, pooled log R² fell to −0.1217. See the [round scores](Validation/metrics.csv), [individual folds](Validation/fold_metrics.csv) and [source catalogue](Data/Sources.csv).
