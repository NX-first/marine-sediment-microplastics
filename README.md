# Marine sediment microplastics

Companion code for *Global Microplastic Patterns at the Marine Sediment–Water Interface and Implications for Remediation*.

How well does a model fitted to individual sampling events transfer to a global map? This repository pairs a station model with its **1° ocean projection**. It also shows how the study selected **234 cells for repeat sampling** by comparing three analytical scenarios.

| Workflow | What it does | Where to start |
| --- | --- | --- |
| [Sediment_MP](Sediment_MP/README.md) | Fits robust kernel ridge regression to event-level abundance and evaluates held-out site blocks. | [Model source](Sediment_MP/Reproduce/engine.py) · [Validation scores](Sediment_MP/Validation/metrics.csv) |
| [GOcean_MP](GOcean_MP/README.md) | Applies the same fitted model under micro-FTIR, FTIR and ATR-FTIR labels on a common grid. | [Map](GOcean_MP/results/Global_MP_map.png) · [Regional estimates](GOcean_MP/results/regions.csv) · [Candidate cells](GOcean_MP/results/repeat_sampling_candidates.csv) |

## Run the public examples

Use Python 3.13 in a fresh environment. Run these commands from the repository root. They use the files in this repository and require no separate data download.

```bash
python -m pip install -r requirements.txt
python Sediment_MP/demo.py
python GOcean_MP/screen.py --output candidates.csv
```

The station demo fits the original model code to **synthetic data** and prints three example predictions. The screening script uses the **study’s archived projections**. It checks grid coverage and regional summaries, then writes a new CSV. Choose a fresh output filename on subsequent runs.

| Step in the sampling screen | Cells |
| --- | ---: |
| Valid estimates across the three scenarios | 44,212 |
| Upper decile in all three scenarios | 2,835 |
| Geographic and environmental support across all valid cells | 1,586 |
| Intersection of upper-decile agreement and support | **234** |

The screen gives equal weight to cells when calculating each 90th percentile. The support criteria require a nonpolar cell, a micro-FTIR development event within 500 km and a match to the reference environmental and depth ranges. The selected cells are candidates for field measurements. Their rank alone cannot establish contamination or a need for remediation.

## Read the estimates

Abundance is expressed in **items per kilogram of dry sediment**. The station model estimates `ln(1 + y)`, where `y` is the mean abundance within an event. Back-transformed predictions can substantially underestimate extreme concentrations.

| Evaluation | Unit of evaluation | R² on the log scale |
| --- | --- | ---: |
| Five-fold validation, mean of 20 rounds | 1,037 development events | 0.8242 |
| Held-out sites with reported sampling context | 255 events in 226 site blocks | 0.8626 |
| Same holdout after excluding each test source from training | 255 events | −0.1217 |
| Standardised micro-FTIR projection at grid scale | 58 cells containing 79 matched events | 0.0682 |

The site holdout shares many data sources with the training set. The source-exclusion and grid checks show how performance changes when the source or the sampling context changes. Use the map for exploratory comparisons and survey planning.

![Standardised micro-FTIR estimates on the 1° ocean grid and distance to the nearest development site](GOcean_MP/results/Global_MP_map.png)

## Reproduction and data access

The public files include model source code, kernel settings, validation summaries, cell estimates and the sampling screen. The original fitted Python archive embeds event-level observations. It is kept with the study inputs, separate from this code release.

- [Station instructions](Sediment_MP/README.md) cover input fields, refitting, source exclusion and prediction with the fitted archive.
- [Grid instructions](GOcean_MP/README.md) cover plotting, projection, verification and optional reconstruction of environmental inputs.
- [Data sources and access](DATA.md) lists the files needed for each step and links to the 26 contributing observation sources.

Reproducing the original fit or rerunning the full projection requires additional study files. This repository covers the modelling workflows and sampling screen. Other analyses and manuscript figures are outside its scope.

## Citation and licence

Please cite the accompanying study by its title above and identify the release or commit used in your analysis. Software citation metadata are available in [CITATION.cff](CITATION.cff). Cite the original datasets when using their observations.

The [MIT License](LICENSE) covers the original software and its documentation. Data, model outputs and third-party materials are described separately in [DATA.md](DATA.md).
