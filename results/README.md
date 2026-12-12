# Results

Written by `code/run_all.m`. Every file here can be rebuilt from `data/`.
- **In Git:** CSV and PNG files, for reference.
- **Not in Git:** `intermediate/` and the MATLAB `.fig` files.

## `tables/`: loads and article tables

| File | Step | Contents |
| --- | --- | --- |
| `sediment_loads_by_period.csv` | p04 | Sediment load per TIMS period (n = 0.046): delivered, screened and infilled turbidity; site calibration with its range |
| `sediment_loads_by_calibration.csv` | p04 | Sensitivity test: loads with the published EXO turbidity–SSC calibrations |
| `load_bootstrap_periods.csv` | p05 | **Table 6.** Sediment, total N and total P per period and in total: median and 5th–95th percentile |
| `load_bootstrap_events.csv` | p05 | Monte Carlo sediment loads of the 14 selected storms (whole-day windows) |
| `table4_hysteresis_classes.csv` | p06 | **Table 4.** Hysteresis classes, event numbers and sediment loads |
| `table5_events.csv` | p06 | **Table 5.** HImid, turbidity and loads of the selected storms that are rule-based events |
| `tableS1_antecedent_hysteresis.csv` | p06 | **Table S1.** Spearman correlation of HImid with antecedent flow (time since the previous flow peak and alternatives), with permutation p-values |
| `composition_loads_kg_day.csv` | p07 | **Figures 4 and 5 data.** N and P composition loads (kg/day) |
| `ea_rating_check.csv` | p10 | EA suspended-solids rating loads against turbidity loads, by period |
| `long_term_annual_loads.csv` | p10 | Annual runoff and rating-based sediment loads, 2000–2024 |
| `annual_yields.csv` | p10 | Annual specific yields (sediment, N, P) for 2024 and a median year |

## `figures/`

| File | Step | Contents |
| --- | --- | --- |
| `Stage_infill.png` | p01 | Modelled discharge for stage gaps; out-of-month skill |
| `Turbidity_QC_overview.png`, `Turbidity_QC_windows.png`, `Turbidity_stage_rating.png` | p02 | Turbidity quality control |
| `Site_calibration.png` | p03 | Turbidity–SSC calibration from EA samples |
| `Sediment_rating_curve.png`, `Sediment_cumulative_load.png` | p04 | Discharge rating; cumulative sediment load |
| `Load_bootstrap.png` | p05 | Monte Carlo load distributions |
| `Event_hysteresis.png` | p06 | Rule-based events and hysteresis classes |
| `Hysteresis_examples.png` | p11 | **Figure 3.** One example loop per hysteresis class |
| `Paper_P_kgday_Composition*.png` | p07 | P composition loads (`_Total`: **Figure 4**) |
| `Paper_N_kgday_Composition*.png` | p07 | Inorganic N loads (without `_Total`: **Figure 5**) |
| `Discharge_n_uncertainty.png` | p08 | Manning's n distributions and load scenarios |
| `Gauge_comparison.png` | p09 | Sonde discharge against the Weetwood Bridge gauge |
| `Long_term_loads.png` | p10 | Sediment ratings; sampled flows; annual yields 2000–2024 |
| `Graphical_abstract.png`, `.jpg`, `.tif` | p12 | **Graphical abstract.** HImid against time since the previous flow peak; estimated long-term and measured load-duration curves |

## `diagnostics/`: QC and check tables

| File | Step | Contents |
| --- | --- | --- |
| `modelled_discharge_test.csv` | p06 | Classified events reclassified with out-of-month modelled discharge (why modelled-discharge events are not classified) |
| `stage_infill_skill.csv` | p01 | Out-of-month NSE of the gap-fill model, with and without Weetwood Bridge |
| `qc_windows.csv`, `storm_inventory.csv`, `table5_event_qc.csv`, `qc_sensitivity.csv`, `US_turbidity_QC.csv` | p02 | QC windows, storm inventory, data quality of the selected storms, QC sensitivity, the quality-controlled turbidity record with flags |
| `ea_ss_turbidity_pairs.csv` | p03 | EA samples paired with sonde turbidity, with the screening applied |
| `load_bootstrap_variance.csv` | p05 | Share of load variance from each uncertainty source |
| `load_duration_curve.csv` | p10 | Cumulative share of the estimated 2000–2025 sediment load against % of time the flow is exceeded |
| `load_duration_curve_sonde.csv` | p12 | The same for the measured (turbidity-derived) load of the monitoring period, Jan 2024 – May 2025 |
| `events_rule_based.csv`, `storms_in_unfilled_gaps.csv`, `event_antecedent.csv` | p06 | Every detected event; storms missed by stage gaps; antecedent-flow measures of the classified events |
| `manning_n_samples.csv`, `discharge_n_scenarios.csv` | p08 | Manning's n draws; discharge and load scenarios |
| `gauge_storm_volumes.csv`, `gauge_comparison_bands.csv`, `gauge_gap_fill.csv`, `gauge_storms_deployment.csv`, `gauge_flow_context.csv` | p09 | Gauge comparison and flow context |
| `ea_high_flow_samples.csv` | p10 | EA high-flow samples against both ratings |

## `intermediate/` (not in Git)

MAT files passed between steps: `stage_infill.mat`, `turbidity_qc.mat`, `site_calibration.mat`, `load_bootstrap_draws.mat` and `long_term_flow.mat`.
