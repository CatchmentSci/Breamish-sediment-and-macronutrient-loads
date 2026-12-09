# Load uncertainty: Monte Carlo propagation

`p05_load_bootstrap.m` combines five sources of uncertainty into the sediment, N and P loads:
- the site turbidity–SSC calibration;
- Manning's n;
- the turbidity QC;
- the discharge modelled for gaps in the stage record;
- the N and P analyses.

It produces 10,000 replicates and reports the median with the 5th–95th percentile. These are the values reported in the article (Table 6).

**Run order:** `p01_stage_infill.m`, `p02_turbidity_qc.m`, `p03_site_calibration.m`, `p04_sediment_loads.m`, then `p05_load_bootstrap.m`. `p07_nutrient_composition.m` reads the results from `results/tables/load_bootstrap_periods.csv`, and `p06_event_analysis.m` reads the event loads from the saved replicates.

**Outputs**
- `results/tables/load_bootstrap_periods.csv`: sediment, total N and total P for each TIMS period and in total. Loads in t, rates in kg/day.
- `results/tables/load_bootstrap_events.csv`: loads of the 14 selected storms (whole-day windows).
- `results/diagnostics/load_bootstrap_variance.csv`: share of the uncertainty from each source.
- `results/intermediate/load_bootstrap_draws.mat`: every replicate, including the loads of every rule-based event.
- `results/figures/Load_bootstrap.png`.

## 1. Design

| Choice | Treatment |
|---|---|
| Turbidity → SSC | **Site calibration:** SSC = 1.124 × turbidity, from EA suspended solids samples at the sonde (`p03_site_calibration.m`, `EA_suspended_solids.md`). Each replicate draws the slope from its bootstrap distribution (95% interval 0.98–1.25). |
| Manning's n | One draw per replicate from `manningN.m` (Cowan, Version B: 0.053–0.083, median 0.068; `Discharge_uncertainty.md`). Loads are computed at the reference n = 0.046 (`nRef`) and scale by 0.046/n, with discharge inversely proportional to n. |
| Sharing across periods | The calibration slope and n are drawn **once per replicate and shared by every period and event**. Their errors are fully correlated between periods and do not average out when periods are summed. |
| Seasonal n | None: n is constant through the year |
| QC: infilled readings | Removed, censored and missing readings are filled from the mean stage–turbidity rating. Each infill episode (runs less than 24 h apart; 29 episodes) is multiplied by an observed/rating load ratio resampled from nine storms with complete, clean records (0.56–1.89). The QC draws are independent between episodes. |
| QC: suspect readings | Suspect windows are first checked against the EA sonde 5 km downstream (`turbidityQC.m`, `Turbidity_QC.md`); those reading more than twice the downstream sonde are removed. That removes all five suspect windows in the TIMS deployment. The first 6 h after each turbidity gap of a day or more get the same test; this removes the readings of 5 April 2024 after the sonde's return (4.4× downstream). Any suspect episode left (one, 23 November 2024, outside the deployment) is kept as measured or replaced by the infill, with equal probability. |
| Stage gaps | Filled with discharge modelled from four EA gauges (`p01_stage_infill.m`; `Gauge_comparison.md`, section 5): 10–31 Jan, 27 Mar – 5 Apr and 25–30 May 2024. Each modelled episode's load is divided by a storm load ratio, modelled/measured, resampled from out-of-month predictions of 17 measured storms (median 0.90, range 0.49–1.51). In the spring gaps, which have no turbidity, it is also multiplied by a clean-storm ratio. |
| N and P concentrations | Analytical error only. Total N: 5% precision per sample plus a ±3% bias shared by all samples. Total P: 4% per sample, taken as reported by the digest (not corrected for recovery; `Lab_method_uncertainty.md`). |
| Catchment area | 99.3 km², for SSY |
| Outputs | Period loads and totals, SSY, the loads of the 14 selected storms, and the loads of every rule-based event (used by `p06_event_analysis.m` for Tables 4 and 5 of the article). Hysteresis indices stay outside. |

**Not included** (each a stated assumption):
- **The calibration beyond its data.** The site samples reach 58 NTU, and about 60% of the TIMS-period load is carried above that (`EA_suspended_solids.md`), so the slope is extrapolated. The EA suspended solids method may also under-measure sand. The bootstrap interval covers only the sampling uncertainty of the slope, so **the load intervals are likely too narrow**, mainly on the high side.
- Discharge errors other than n and the gap model (slope, cross-section, datum tie).
- How representative the TIMS samples are of the suspended load.

**Checks**
- With all ratios at 1 and suspect readings kept, the script reproduces the turbidity-equivalent loads from `p04_sediment_loads.m` (asserted to within 0.1 t).
- The two halves of the replicates agree within 1% at the 5th, 50th and 95th percentiles.

## 2. Results

### Sampling periods (Table 6 of the article)

| Period | Measured stage | Sediment (t) | Total N (kg N/day) | Total P (kg P/day) |
|---|---|---|---|---|
| 10 Jan – 20 Feb 2024 | 48% (rest modelled) | 270 (180–410) | 10 (6.9–16) | not analysed |
| 20 Feb – 19 Mar 2024 | 100% | 37 (29–47) | 4.8 (3.8–6.3) | not analysed |
| 19 Mar – 4 Jun 2024 | 82% (rest modelled) | 1,000 (750–1,500) | 31 (22–46) | 13 (9.5–20) |
| 4 Jun – 6 Aug 2024 | 100% | 14 (11–18) | 1.2 (0.90–1.5) | 0.22 (0.18–0.29) |
| 6 Aug – 22 Oct 2024 | 100% | 760 (600–980) | 29 (23–39) | 11 (8.8–15) |
| **TIMS total (286 days)** | 88% | **2,100 (1,600–2,900)** | **19 (14–25)** | **8.8 (6.7–12)** |

All values are median (5th–95th percentile). Rows don't sum to the total, because percentiles are not additive.
- **Total N:** 5.3 t (4.1–7.1 t).
- **Total P:** 1.9 t (1.5–2.6 t). This covers only the three periods with P analysed (19 Mar – 22 Oct, 217 days), and the rate is over those days.
- **Specific sediment yield:** 21 t/km² (17–29) over the 286 days.
- **The June and October periods** carry 85% (80–89%) of the sediment. The share is calculated within each replicate.
  - June carries more sediment in 99.5% of replicates (June/October median 1.4).
  - The October sample's higher concentrations largely offset this: June/October is 1.05 for N and 1.2 for P.

### Sensitivity: published EXO calibrations

The published EXO calibrations are kept as a sensitivity test (`results/tables/sediment_loads_by_calibration.csv`, `Turbidity_SSC_calibration.md`). At n = 0.046 with no QC draws:

| Calibration | TIMS-period load |
|---|---|
| Site (SSC = 1.12 T) | 2,910 t |
| The eight published EXO calibrations | 2,640–7,630 t |

The two UK River Coln calibrations sit at the low end, close to the site value. The site samples rule out the six US calibrations, which overpredict SSC by 1.8–2.8 times (`EA_suspended_solids.md`).

### Where the uncertainty comes from

Share of the variance of log load (`results/diagnostics/load_bootstrap_variance.csv`):

| | Site calibration slope | QC and modelled gap flow | Manning's n |
|---|---|---|---|
| TIMS total | 13% | 23% | 64% |
| 10 Jan – 20 Feb 2024 | 6% | 63% | 31% |
| 19 Mar – 4 Jun 2024 | 9% | 51% | 41% |
| 6 Aug – 22 Oct 2024 | 17% | 3% | 80% |
| Periods and storms with full records | about 17% | ≤2% | about 81–83% |

The 6 August – 22 October period carries little QC uncertainty, because its suspect windows are removed after the downstream-sonde check.

With the calibration constrained by site data, Manning's n is the largest single source of uncertainty. Gauged flows at the site would reduce it most.

### Selected storms (sediment load, t)

| Storm | Dates | Table 5 event | Median (5th–95th) |
|---|---|---|---|
| 1 | 9–10 Feb 2024 | 1 | 41 (33–53) |
| 2 | 11–12 Feb 2024 | 2 | 17 (13–22) |
| 3 | 15–16 Feb 2024 | 3 | 4.3 (3.4–5.5) |
| 4 | 18 Feb 2024 | – | 0.96 (0.77–1.2) |
| 5 | 21–22 Feb 2024 | 4 | 2.1 (1.7–2.7) |
| 6 | 3 Mar 2024 | 5 | 5.2 (4.1–6.7) |
| 7 | 10–11 Mar 2024 | 6 | 17 (14–22) |
| 8 | 9–11 Jul 2024 | 7 | 1.2 (0.93–1.5) |
| 9 | 14 Jul 2024 | 8 | 3.6 (2.8–4.6) |
| 10 | 23–24 Aug 2024 | 9 | 19 (15–24) |
| 11 | 2–3 Dec 2024 | 10 | 16 (12–20) |
| 12 | 5–6 Dec 2024 | 11 | 9.4 (7.5–12) |
| 13 | 20–21 Feb 2025 | 12 | 3.5 (2.8–4.6) |
| 14 | 23 Mar 2025 | – | 0.26 (0.20–0.33) |

**How the storm windows are defined.** The 14 selected storms are numbered 1–14 in date order (column `Storm` in `load_bootstrap_events.csv`). Each runs from 00:00 on its start date to the end of its end date. All 14 have complete turbidity and stage. Only storm 8 contains infilled readings (5%). The 2025 storms depend on the unresolved question of stage drift in spring 2025.

**Relation to Table 5 of the article.** Table 5 lists the 12 selected storms that pass the event rules, with the loads of the matching rule-based events (`results/tables/table5_events.csv`; `Event_analysis.md`). Those event windows differ from the whole-day windows here, so the loads differ by −27% to +40%. Storms 4 and 14 rise by less than 1 m³/s at the median n and are not events.

**Mean load of the 14 selected storms** (median, 5th–95th): **10 t (8.0–13)**.

Class counts and loads for all 44 rule-based events are in `Event_analysis.md`.

### Censored readings

There are 149 censored readings (deleted at above 2,000 NTU before QC) in the TIMS periods. All are sensor artefacts:
- **Most fall inside the September fouling window.**
- **The rest mark the start of the October obstruction** on the falling limb of the 20 October storm.

The EA telemetry holds their raw values: median 4,546 NTU, beyond the sensor's range. Infilling them from the rating is therefore appropriate.
