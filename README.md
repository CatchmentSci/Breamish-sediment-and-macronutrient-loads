# Fine sediment and macronutrient dynamics in a channelised river: River Breamish, Northumberland

This repository contains the MATLAB code and input data used to reproduce the sediment, nitrogen and phosphorus loads, storm-event hysteresis analysis, tables and figures of the associated research article. The article sets a pre-restoration baseline for the LIFE WADER floodplain reconnection on the River Breamish at Harehope, Northumberland, UK.

**What the workflow does**
- Starts from the upstream sonde record (30-min stage and turbidity), the surveyed channel cross-section, the UKCEH analyses of time-integrated sediment samples, and Environment Agency flow, turbidity and suspended-solids data.
- Fills stage gaps from four nearby EA flow gauges.
- Quality-controls the turbidity record.
- Calibrates turbidity to suspended sediment concentration with EA samples at the site.
- Computes sediment, total N and total P loads, propagating uncertainty by Monte Carlo.
- Identifies storm events and classifies their discharge–turbidity hysteresis.
- Places the 2024 loads in the 2000–2024 record.

## Article tables and figures

| Article item | Repository location | Step |
| --- | --- | --- |
| Table 4: hysteresis classes | `results/tables/table4_hysteresis_classes.csv` | p06 |
| Table 5: hysteresis index and loads of selected events | `results/tables/table5_events.csv` | p06 |
| Table 6: sediment, total N and total P loads | `results/tables/load_bootstrap_periods.csv`, `composition_loads_kg_day.csv` | p05, p07 |
| Figure 3: example hysteresis loops | `results/figures/Hysteresis_examples.png` | p11 |
| Graphical abstract | `results/figures/Graphical_abstract.png`, `.jpg`, `.tif` (600 dpi) | p12 |
| Figure 4: P composition loads | `results/figures/Paper_P_kgday_Composition_Total.png` | p07 |
| Figure 5: inorganic N loads | `results/figures/Paper_N_kgday_Composition.png` | p07 |
| Hydroclimatic context, EA check, annual yields | `results/tables/annual_yields.csv`, `ea_rating_check.csv`, `long_term_annual_loads.csv` | p10 |
| UK context of the yields | `docs/UK_yield_context.md` | p10 |

`results/README.md` lists every output. `docs/README.md` indexes the method notes behind each step.

## Repository layout

```text
code/
|-- run_all.m            run every step in order
|-- harehope_setup.m     adds the code to the path; data and results folders
|-- processing/          p01-p12 analysis steps (scripts)
|-- common/              shared functions
`-- download/            script to rebuild the 2000-2023 EA flow archive
data/
|-- sonde/               upstream sonde record; channel cross-section
|-- tims/                UKCEH sediment N and P analyses
`-- ea/                  Environment Agency flow, turbidity and suspended solids
results/
|-- tables/              loads and article tables (CSV)
|-- figures/             figures (PNG)
|-- diagnostics/         QC and check tables (CSV)
`-- intermediate/        MAT files passed between steps (not in Git)
docs/                    method notes and checks
```

## Workflow

| Step | Script | What it does | Main outputs |
| --- | --- | --- | --- |
| 1 | `p01_stage_infill` | Models discharge at the sonde from four EA gauges for gaps in the stage record (out-of-month NSE 0.91 above 1 m³/s) | `intermediate/stage_infill.mat`, `Stage_infill.png` |
| 2 | `p02_turbidity_qc` | Quality control of the turbidity record from 10 Jan 2024 (fouling, malfunction, censoring), using modelled stage in gaps; suspect windows, and the first 6 h after each data gap, checked against the EA sonde 5 km downstream | `intermediate/turbidity_qc.mat`, QC diagnostics and figures |
| 3 | `p03_site_calibration` | Site turbidity–SSC calibration from EA suspended-solids samples (SSC = 1.12 × turbidity), with bootstrap slope draws | `intermediate/site_calibration.mat`, `Site_calibration.png` |
| 4 | `p04_sediment_loads` | Sediment loads per TIMS period; published EXO calibrations as a sensitivity test | `sediment_loads_by_period.csv`, `sediment_loads_by_calibration.csv` |
| 5 | `p05_load_bootstrap` | Monte Carlo uncertainty (10,000 replicates) for the calibration slope, Manning's n, QC, modelled gap flow and N and P analyses | `load_bootstrap_periods.csv`, `load_bootstrap_events.csv`, `Load_bootstrap.png` |
| 6 | `p06_event_analysis` | Rule-based storm events, HImid and hysteresis classes; events not seen at the downstream sonde are not classified; HImid against antecedent flow | `table4_hysteresis_classes.csv`, `table5_events.csv`, `tableS1_antecedent_hysteresis.csv`, `Event_hysteresis.png` |
| 7 | `p07_nutrient_composition` | N and P composition loads and figures | `composition_loads_kg_day.csv`, `Paper_*_Composition*.png` |
| 8 | `p08_discharge_uncertainty` | Manning's n distributions and discharge scenarios | `manning_n_samples.csv`, `Discharge_n_uncertainty.png` |
| 9 | `p09_gauge_comparison` | Sonde discharge against the Weetwood Bridge gauge; 2024 flow context | `gauge_*.csv`, `Gauge_comparison.png` |
| 10 | `p10_long_term_loads` | Check against 25 years of EA samples; discharge rebuilt for 2000–2024 from three gauges (Weetwood left out: it drifts); annual and median-year yields; load-duration curve | `ea_rating_check.csv`, `long_term_annual_loads.csv`, `annual_yields.csv`, `load_duration_curve.csv`, `Long_term_loads.png` |
| 12 | `p12_graphical_abstract` | Graphical abstract figure: hysteresis strength against time since the previous flow peak; estimated long-term and measured load-duration curves | `Graphical_abstract.png`, `.jpg`, `.tif`, `load_duration_curve_sonde.csv` |
| 11 | `p11_hysteresis_examples` | Example loops for the article's hysteresis figure (one per class) | `Hysteresis_examples.png`, `hysteresis_examples.csv` |

**Shared functions** (`code/common`)
- `channelRating`: Manning rating with R = A/P.
- `manningN`: Cowan n draws.
- `turbidityQC`: QC tests.
- `detectEvents`: event rules.
- `manningNMedian`: median of the adopted n, at which event thresholds apply.
- `exoCalibrations`: published EXO calibrations.

**Reproducibility.** Each step sets its own random seed. A full run reproduces the deposited `results/` CSV files byte for byte.

## Key choices

| Topic | Choice |
| --- | --- |
| Turbidity → SSC | Site calibration from EA suspended-solids samples: SSC = 1.12 × turbidity (95% interval 0.98–1.25), fitted above 5 NTU. Published EXO calibrations are kept as a sensitivity test. |
| Discharge | Manning rating from the surveyed cross-section. n by Cowan's method, 0.053–0.083 (median 0.068), constant through the year. Stage gaps are filled from EA gauges. |
| Uncertainty | Monte Carlo replicates. Calibration slope and n are shared by all periods and events. Results are the median and 5th–95th percentile. N and P include analytical error only; total P is taken as reported by the digest. |
| Catchment area | 99.3 km² for specific yields |
| Turbidity QC | Flag-based tests (`turbidityQC`); suspect windows, and the first 6 h after each gap of a day or more, are removed if they read more than twice the EA sonde 5 km downstream |
| Events | Rule-based selection and classification (`detectEvents`, `p06_event_analysis`); the 1 m³/s thresholds apply to discharge at the adopted median n (`manningNMedian`); events whose turbidity is more than twice the downstream sonde's are not classified, nor are events with modelled discharge (tested in `p06`: `modelled_discharge_test.csv`) |
| Long-term context | Discharge for 2000–2024 rebuilt from the Shillmoor, Wooler and Rothbury gauges; Weetwood Bridge is left out because its flow drifts upwards relative to the others. It is kept for the 2024–25 gap filling, where it is fitted in the same years and raises the out-of-month NSE from 0.83 to 0.91 |

## Data

All inputs are in `data/`, about 25 MB. `data/README.md` gives the source, coverage, units and licence of each file.
- **EA data:** Open Government Licence.
- **Sonde record:** Environment Agency, station E02569A, redistributed with the EA's agreement. The turbidity is also published by the EA under the Open Government Licence; the stage is not published elsewhere.
- **Cross-section and UKCEH data:** belong to the researchers or project partners, and are shared with their permission.
- See the notes on sources and permissions in `data/README.md`.

## Software

MATLAB R2024b (R2023a or later should work), with:
- Statistics and Machine Learning Toolbox (`bootstrp`, `prctile`, `normcdf`);
- Signal Processing Toolbox (`findpeaks`).

Python 3 (standard library only) is needed only to re-download the EA flow archive.

## Run

```matlab
addpath('<path to repository>/code')
run_all          % every step, about 3 minutes
```

To run one step after the earlier steps have been run:

```matlab
harehope_setup;      % adds code/common and code/processing to the path
p06_event_analysis
```

## Licence

Code: MIT (see `LICENSE`). Data: see `data/README.md`.

## Citation

Cite the code and data as:

> Rolland, Z. and Perks, M. (2026) *Breamish sediment and macronutrient loads: code and data*, version 1.0. GitHub. https://github.com/CatchmentSci/Breamish-sediment-and-macronutrient-loads

`CITATION.cff` holds the same citation (GitHub shows it under "Cite this repository"). Add the Zenodo DOI and the article citation here when they exist.
