# EA suspended-solids record: independent check and long-term context

`p10_long_term_loads.m` uses the Environment Agency's weekly suspended-solids samples at Harehope Hall to do two things:
- check the turbidity-based loads with data that do not involve the sonde turbidity;
- place 2024 in the record back to 2000.

`download_donor_flow.py` fetches the donor-gauge flows it needs for 2000–2023.

**Outputs**
- `results/tables/ea_rating_check.csv`: loads by TIMS period.
- `results/tables/long_term_annual_loads.csv`: annual runoff and loads, 2000–2024.
- `results/tables/annual_yields.csv`: annual specific yields for 2024 and for a median year.
- `results/diagnostics/ea_high_flow_samples.csv`: the high-flow samples used in section 3.
- `results/intermediate/long_term_flow.mat`: discharge rebuilt for 2000–2025.
- `results/figures/Long_term_loads.png`: the figure.

## 1. Data and method

**Discharge, 2000–2025.**
- The Stage_infill model is rebuilt every 30 minutes from three donor gauges: Shillmoor, Wooler and Rothbury.
- **Weetwood Bridge is not used** for the long-term reconstruction (it is used only to fill the short 2024 stage gaps; see the article). Its flow relative to the other donors rises steadily over the record: annual mean Weetwood/Shillmoor is about 4–6 in 2000–09, 6–7 in 2011–20, 7 in 2021–23 and 9.6 in 2024, while Wooler/Shillmoor (1.7–2.5) and Rothbury/Shillmoor (10–13) show no trend. A Weetwood coefficient fitted in 2024–25 therefore under-predicts the Breamish in earlier years (by 16–34% in 2000–09). The cause, a rating change at Weetwood or a real change in that lowland catchment, is not known.
- All three donors are available for 97.4% of the time; the rest uses the model refitted on the donors that remain. The fit for discharge above 1 m³/s gives NSE 0.86 (0.83 with two donors).
- The fit uses 2024–25 sonde data only (the sonde has no stage record before 31 January 2024). Earlier years therefore assume the same donor–Breamish relationship.
- Discharge is at the single-value Cowan estimate, n = 0.046. All load comparisons below are ratios on the same discharge, so Manning's n cancels out.

**EA samples.**
- 913 samples have modelled discharge, 2000 to May 2025. 333 are below the detection limit.
- Only 9.7% of samples were taken at flows exceeded less than 10% of the time, and 4 at flows exceeded less than 1% of the time. The highest-flow sample was at 96 m³/s.
- Those flows matter most. 94% of the long-term load moves at flows exceeded less than 10% of the time, and 66% at flows exceeded less than 1% of the time (Figure b).

**Two ratings** (Figure a):

| Rating | How it is built | Result |
|---|---|---|
| EA rating | Fitted to the weekly samples. Below-detection values treated as censored (maximum likelihood); log-normal bias correction. Interval from 1,000 bootstrap resamples. | SS = 5.09 Q^0.67, residual SD 0.75 in log units |
| Sonde rating | Mean SSC (site calibration × QC'd turbidity) in 30 discharge bins, 2024–25 measured stage only. Power law above the highest bin. | — |

**Rating variants** tested for sensitivity: a quadratic in log Q, and samples from 2014 onwards only.

## 2. Check 1: EA-rating loads against the turbidity loads

Load over the TIMS deployment (t, at n = 0.046):

| Period | Turbidity load | EA rating (5–95%) | EA/turbidity | Quadratic | 2014–25 samples |
|---|---|---|---|---|---|
| 10 Jan – 20 Feb 2024 | 376 | 282 (253–316) | 0.75 | 451 | 308 |
| 20 Feb – 19 Mar | 54 | 59 (55–64) | 1.09 | 53 | 64 |
| 19 Mar – 4 Jun | 1,366 | 816 (708–952) | 0.60 | 2,984 | 898 |
| 4 Jun – 6 Aug | 20 | 18 (17–19) | 0.89 | 16 | 19 |
| 6 Aug – 22 Oct | 1,098 | 884 (747–1,062) | 0.80 | 4,946 | 978 |
| **TIMS total** | **2,914** | **2,059 (1,782–2,411)** | **0.71** | **8,450** | **2,267** |

**Quiet periods agree.** In the low-flow periods the two methods agree within 15%. This is not an independent test, because the site calibration was fitted to EA samples at moderate turbidity.

**Storm periods differ.** In the two storm periods, the EA rating gives 60% (spring) to 80% (autumn) of the turbidity load.

**The EA rating cannot settle the storm load.** Its answer depends almost entirely on how it is extrapolated beyond the sampled flows:
- power law: 0.71× the turbidity load;
- quadratic: 2.9×.

The turbidity load lies inside that range. Because weekly samples rarely catch storm peaks, a power-law rating of this kind is expected to underestimate the storm load (Walling and Webb 1981, 1988). Even with the bootstrap's 5–95% range, the EA rating therefore gives a lower bound rather than an alternative estimate.

## 3. Check 2: Do the sonde's storm concentrations match the EA high-flow samples?

This is the independent test. Take the 88 EA samples at flows exceeded less than 10% of the time; 75 of them come from 2000–2021, before the sonde existed. Compare each with the sonde rating, which comes from 2024–25 turbidity, at the same discharge.

| Samples | Mean observed / mean sonde rating | 90% CI |
|---|---|---|
| All 88 | 1.00 | 0.83–1.17 |
| 75 from 2000–2021 | 1.03 | 0.84–1.24 |

**What this shows.**
- High-flow concentrations measured over two decades are consistent with the turbidity-derived storm concentrations: on average the same (1.00), with both confidence intervals including 1.0.
- The median ratio is lower, at 0.66, because concentration at a given flow is strongly skewed. A load depends on the mean, so the mean is the right comparison.

**So, within the flows sampled (up to 96 m³/s), the turbidity loads do not appear inflated.** A bias of a few per cent would sit well within the site calibration's own uncertainty (slope 0.98–1.25, i.e. −13% to +11%).

**Caveats.**
- The comparison does not reach the largest 2024 flows, where the calibration is extrapolated above 58 FNU.
- EA "suspended solids at 105 °C" may under-measure sand.
- Some of the difference may be real: higher supply in 2024–25 than in the average year.

## 4. Long-term context

Each rating is applied to modelled discharge for 2000–2024 (Figure c):

| Measure | 2024 | Rank of 25 (1 = largest) |
|---|---|---|
| Modelled runoff (n = 0.046) | 950 mm vs median 873 mm | 11 |
| Sediment load, EA rating | 1.21 × median year | 9 |
| Sediment load, sonde rating | 1.21 × median year | 11 |

The median year is the median of the 24 years 2000–2023 (2024 excluded).

**2024 was a moderately wet year, close to the middle of the record.** Runoff was about 9% above that of the median year. Years with larger sediment loads were 2000, 2002, 2008, 2009, 2012, 2016, 2021 and 2023, plus 2010 and 2019 for the sonde rating.

### How 2024 flows compare with the long-term record

At the River Till at Weetwood Bridge, 2024 had the highest mean flow of the 19 complete years since 2000. That ranking overstates how unusual 2024 was for the Breamish:
- **Weetwood's drift.** Weetwood's flow has risen relative to every other gauge since 2000 (section 1), so its 2024 rank says more about the gauge than about the year.
- **Weetwood's missing years.** The 19 complete years exclude 2010 and 2012: Weetwood covers only 43% of 2010 and 59% of 2012. 2012 was the wettest year at the upland gauges. 2023 is within 2% of 2024 at Weetwood.
- **The Cheviot headwater gauges** rank 2024 only mid-table by mean flow:

| Gauge | 2024 rank | Complete years |
|---|---|---|
| Usway Burn at Shillmoor | 11th | 23 |
| Wooler Water at Wooler | 11th | 21 |
| Coquet at Rothbury | 8th | 25 |

In the Cheviot headwaters, 2024 was therefore close to average, consistent with the 11th-of-25 rank of the reconstructed Breamish runoff.

## 5. Annual specific yields

**From the TIMS window to a calendar year.**
- The TIMS loads cover 10 January – 22 October 2024 (286 days), and P covers only 19 March – 22 October. Both ratings put the calendar-2024 load at 1.52–1.53 times the TIMS-window load. This is more than the 1.28 that simple pro-rating would give, because November–December 2024 were wet.
- For P, the factor from its own window is 1.81.

**From 2024 to a median year.** The median year (2000–2023) is 0.83 of 2024 with the sonde rating (0.82 with the EA rating).

**What the factors assume.**
- They come from the ratings and do not add the rating uncertainty.
- For N and P they assume that sediment in the unsampled months had the same flux-weighted N and P content as in the sampled ones.

**Annual yields** (sonde-rating factors; bootstrap 5–95% in brackets; EA-rating factors give values within about 1%):

| | Sampled window (as reported in the article) | Calendar 2024 | Median year (2000–2023) |
|---|---|---|---|
| Suspended sediment (t km⁻² yr⁻¹) | 21 t/km² over 286 days | **33 (25–44)** | **27 (21–37)** |
| Sediment-associated TN (kg km⁻² yr⁻¹) | 54 kg/km² over 286 days | **82 (63–110)** | **68 (52–91)** |
| Sediment-associated TP (kg km⁻² yr⁻¹) | 19 kg/km² over 217 days | **35 (27–47)** | **29 (22–39)** |

These annual values are the ones to compare with published annual yields (`UK_yield_context.md`).

## 6. Limitations

- **Discharge model.** It is fitted to 15 months of sonde data and then applied to 25 years, assuming the donor–Breamish relationship is stable.
- **Runoff values** are at n = 0.046, so they overstate depth by about 0.068/0.046. Only the ratios are used.
- **The sonde rating comes from 2024–25 alone.** It carries that period's sediment supply and any calibration bias into every year.
- **Interannual variability in the ratings** (exhaustion after large floods, land management) is not modelled. Year-to-year yields vary with flow only.

## References

- Walling, D.E. and Webb, B.W. (1981). The reliability of suspended sediment load data. In: *Erosion and Sediment Transport Measurement*, IAHS Publ. 133, 177–194.
- Walling, D.E. and Webb, B.W. (1988). The reliability of rating curve estimates of suspended sediment yield: some further comments. In: *Sediment Budgets*, IAHS Publ. 174, 337–350. https://iahs.info/uploads/dms/iahs_174_0337.pdf
