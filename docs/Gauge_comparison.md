# Sonde discharge compared with the Till at Weetwood Bridge

`p09_gauge_comparison.m` compares the sonde's Manning discharge with gauged flow at the nearest flow gauge. It then measures the sonde's stage gaps against the gauged flow, and places the monitoring period in the long-term record. Data are in `data/ea/`, downloaded from the Environment Agency Hydrology API. Outputs:
- `results/diagnostics/gauge_comparison_bands.csv`
- `results/diagnostics/gauge_storm_volumes.csv`
- `results/diagnostics/gauge_gap_fill.csv`
- `results/diagnostics/gauge_storms_deployment.csv`
- `results/diagnostics/gauge_flow_context.csv`
- `results/figures/Gauge_comparison.png`

The gap-fill model of section 5 is fitted in `p01_stage_infill.m`, which writes its skill to `results/diagnostics/stage_infill_skill.csv`.

## The gauge

- **River Till at Weetwood Bridge**, EA station 021035 (NU 01857 29474). It has 15-minute flow from 1999, active, and 97.5% of the 2023–25 record is rated "Good".
- It is the only flow gauge between the sonde and the Wooler Water confluence. NRFA has no gauge on the Breamish. The Glen at Kirknewton closed in 2010, and the Till at Heaton Mill (656 km²) is too far downstream to be useful. Newtown is a groundwater borehole.
- **Weetwood is downstream of the sonde.** It adds Roddam Burn, Lilburn Burn and local drainage. No catchment area is published for it. The water bodies upstream of it in the EA Catchment Data Explorer sum to about **170–200 km²**, so the sonde/Weetwood area ratio is about **0.50–0.58** with the sonde at 99.3 km².
- **Travel time:** the records align best with Weetwood lagged by 8.75 h (r = 0.86 for log flows). Storm peaks arrive about 12.5 h later (interquartile range 11–14 h).

## 1. What the gauge says about Manning's n

If both catchments produce the same runoff per km², the sonde's flow should be 0.50–0.58 × Weetwood's. Peaks can't be compared directly: floodplain storage between the sites flattens Weetwood's peaks, and the sonde/Weetwood peak ratio is 0.96. Storm volumes avoid that problem. Each storm runs from 24 h before to 72 h after the sonde peak, with Weetwood lagged.

| | Volume ratio, sonde (n = 0.046) / Weetwood | n implied (Weetwood 170–200 km²) |
|---|---|---|
| All 17 complete storms, median | 0.55 (range 0.26–1.15) | 0.043–0.051 |
| 17 Oct 2024 (Weetwood peak 48.5 m³/s) | 0.67 | 0.053–0.062 |
| 9 Apr 2024 (39.9 m³/s) | 0.79 | 0.062–0.073 |
| 9 Oct 2024 (41.5 m³/s) | 0.93 | 0.073–0.086 |
| 8 Dec 2024 | 0.97 | 0.076–0.090 |

**Conclusion: consistent with the adopted n distribution (0.053–0.083, median 0.068), and not narrower.**
- Typical storms imply n of about 0.045.
- The large storms, which carry most of the sediment, imply about 0.05–0.09.
- Nothing supports n much below the single-value Cowan estimate of 0.046 for the flows that matter.
- The Version B distribution (`Discharge_uncertainty.md`) is therefore used as it is.

**Why the gauge can't pin n down:**
- Weetwood's catchment area is only known to about ±10%.
- The upland Breamish probably yields more runoff per km² in storms than the lower Roddam and Lilburn catchments. That would make the true ratio higher than the area ratio, and the implied n lower.
- Weetwood's own rating is least certain at high flows.
- The implied n scales with the sonde's catchment area (99.3 km² here).

## 2. The sonde rating at low flow

The ratio falls steadily as flow drops:

| Weetwood flow band | Weetwood (m³/s) | Sonde stage (m) | Ratio sonde / Weetwood |
|---|---|---|---|
| Top 1% | 21 | 0.99 | 0.63 |
| Q95–Q99 | 9.6 | 0.53 | 0.53 |
| Q75–Q90 | 3.6 | 0.19 | 0.31 |
| Q25–Q50 | 1.7 | 0.06 | 0.14 |
| Lowest 10% | 1.0–1.2 | 0.01 | 0.05 |

**At baseflow, the rating gives about a tenth of the flow the catchment areas imply.** The sonde reads about 0.01 m when Weetwood carries 1 m³/s.
- **It isn't a simple datum error.** The stage correction needed to match Weetwood changes from about +0.11 m at baseflow to −0.05 to −0.15 m at the highest flows.
- **More likely causes:** the level sensor sits close to the low-flow water surface, or the surveyed section's low-flow geometry (or the datum tie) doesn't represent the control at low stage. This links to the uncertainty in the survey datum.
- **Effect on sediment loads: negligible.** Flows below Weetwood's median carry 0.8% of the load, and the lowest quarter 0.3%.
- **Effect on hydrology statements: large.** Sonde-based statements about low flows or average levels aren't reliable. Gauged flows are the better basis for those.

## 3. The stage gaps

**A regression of sonde flow on Weetwood flow is too weak to fill the gaps.**
- It explains only about half the variation in flow (leave-one-month-out Nash–Sutcliffe efficiency 0.48).
- Monthly volume errors run from −49% to +183%.
- Weetwood alone is therefore not used to fill the gaps. Section 5 fills them with a four-gauge model.

| Period | Sonde stage coverage | Share of the period's flow (at Weetwood) in the gaps | Storms in the gaps (Weetwood peak) |
|---|---|---|---|
| 10 Jan – 20 Feb 2024 | 48% | **51%** | 22 Jan (18 m³/s, Storm Isha) and 30 Jan (24 m³/s) |
| 19 Mar – 4 Jun 2024 | 82% | **30%** | **4 Apr (42 m³/s)**, 26 May (15.5 m³/s) |
| Other periods | 100% | 0 | none |

**Without the gaps filled, these two loads would be minima by a wide margin.**
- The storms in the gaps are comparable to ones that were measured:
  - the January storms are similar to 10 February (Table 5 event 1: 42 t, 34–55);
  - the 4 April storm was as large as 9 April's, one of the three biggest of the deployment.
- Sediment load rises faster than flow, so the missing share of sediment load is probably at least as large as the missing share of flow: about half for the period ending 20 February, and about a third for the period ending 4 June.

With the gaps filled (section 5), the 4 June period carries more sediment than the 22 October period.

## 4. Hydrological context for 2024 at Weetwood

From Weetwood daily mean flows, using 19 complete years (2000–2023 plus 2024):
- **Long-term mean flow:** 3.31 m³/s. Q50 is 1.66, Q5 11.1 and Q90 0.73 m³/s.
- **2024 had the highest mean flow of the 19 complete years:** 5.59 m³/s, 169% of the long-term mean. The 19 years exclude 2010 and 2012, which Weetwood only partly recorded, and 2023 was within 2% of 2024.
- **The deployment ran at about twice the normal Weetwood flow.** From 10 January to 22 October 2024, flow averaged 5.35 m³/s, against 2.72 m³/s for the same days in 2000–2023.
- **The highest daily mean flow in 2024 was 53.3 m³/s,** the 5th highest annual maximum in the record.

**Caveat.** Weetwood's flow has risen steadily relative to the other gauges since 2000, so it is not used for the long-term context (`Long_term_loads.md`). There, discharge reconstructed for the Breamish from the Usway Burn, Wooler Water and River Coquet gauges ranks 2024 11th of the 25 years since 2000, with runoff about 9% above that of the median year. At the Cheviot headwater gauges 2024 ranked 11th of 21–23 complete years.

## 5. Filling the stage gaps

**Donor gauges.** Every EA flow gauge within 45 km was tested. There is no gauge of any kind on the Breamish. Four gauges reproduce the sonde's storm flows well when combined:
- Usway Burn at Shillmoor (21 km², Cheviot upland);
- Wooler Water at Wooler (Cheviot upland, next to the Breamish headwaters);
- River Till at Weetwood Bridge;
- River Coquet at Rothbury.

Level-only stations (Coldgate Mill, Pawston, Alwinton) correlated less well with the sonde than the flow gauges did (r 0.82–0.87, against 0.90–0.93). Adding Coldgate Mill made predictions worse. Rain gauges (Goldscleugh, Wooler, Linbriggs) were downloaded but not used.

**Model** (`p01_stage_infill.m`):
- log Q_sonde = b0 + Σ bᵢ log Qᵢ(t + lagᵢ). Lags are −1.5 h (Shillmoor, Wooler), +4 h (Rothbury) and +10.5 h (Weetwood).
- It is fitted on sonde flows above 1 m³/s at n = 0.046 (about 0.7 m³/s at the median n), which carry the sediment.
- The modelled discharge is converted back to stage with the Manning rating at n = 0.046, so it passes through the same QC, loads and n scaling as measured stage.

**Skill**, tested by predicting each month from a model fitted to the others:

| Model | Fit (NSE, flows > 1 m³/s) | Storm load ratio, modelled / measured, median (10–90%) |
|---|---|---|
| Weetwood only | 0.75 | 0.69 (0.47–1.25) |
| Shillmoor only | 0.87 | 1.06 (0.60–1.69) |
| **Shillmoor + Wooler + Weetwood + Rothbury (adopted)** | **0.91** | **0.90 (0.71–1.42)** |
| Shillmoor + Wooler + Rothbury (as the 2000–2024 reconstruction) | 0.83 | – |

Weetwood is kept for the 2024 gaps, where it improves the fit (`stage_infill_skill.csv`), but is left out of the long-term reconstruction because of its drift relative to the other gauges (section 4).

**What is filled** (TIMS deployment only):

| Gap | Days | Turbidity | Main storms (event load, median) |
|---|---|---|---|
| 10–31 Jan 2024 | 21 | measured; screened (2 spikes removed) | 21–22 Jan, Storm Isha (74 t) and 29–30 Jan (61 t) |
| 27 Mar – 5 Apr 2024 | 8.7 | missing; from the stage–turbidity rating | 3–4 Apr (220 t; modelled peak 60 m³/s at n = 0.046, 40 m³/s at the median n) and 5 Apr (99 t) |
| 25–30 May 2024 | 4.6 | missing; from the rating | 26 May (19 t) |

Event loads are those of the rule-based events (`Event_analysis.md`).

**Checks**
- January turbidity matches the stage–turbidity rating: observed/rating load 0.96, well inside the clean-storm range of 0.56–1.89. The two January storms (74 and 61 t) are comparable to the measured 9–11 February storm (42 t).
- The modelled 4 April peak (60 m³/s at n = 0.046) is below the measured 9 April peak (78 m³/s), although Weetwood saw slightly more flow on 4 April. The infill does not exaggerate it.

**Uncertainty.** Each modelled episode's load is divided by a storm load ratio resampled from the 17 out-of-month storm ratios (median 0.90, range 0.49–1.51). That covers both the model's tendency to under-predict storm loads and its scatter. In the spring gaps, the turbidity also gets a clean-storm ratio (nine storms, 0.56–1.89). Together with the QC, the modelled flow contributes 63% of the variance of log load for the period ending 20 February and 51% for the period ending 4 June (`load_bootstrap_variance.csv`).

**Effect on the loads** (`Load_bootstrap.md`). With the gaps filled, TIMS-period sediment is 2,100 t (1,600–2,900). The period ending 20 February carries 270 t (180–410), and the period ending 4 June 1,000 t (750–1,500), more than the 760 t (600–980) of the period ending 22 October in more than 99% of replicates.
