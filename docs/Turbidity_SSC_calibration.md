# Turbidity–SSC calibration: published calibrations of the EXO sensor

`p04_sediment_loads.m` applies the published calibrations listed in `exoCalibrations.m` and writes the loads to `results/tables/sediment_loads_by_calibration.csv`.

> **Note (final loads):** the final loads are the median and 5th–95th percentile of the Monte Carlo propagation in `Load_bootstrap.md`, with a **site turbidity–SSC calibration from EA suspended solids samples** (SSC = 1.12 × turbidity; `EA_suspended_solids.md`), Manning's n, turbidity QC, discharge modelled for stage gaps and the analytical uncertainty of N and P: TIMS-period sediment 2,100 t (1,600–2,900 t), total N 5.3 t (4.1–7.1 t), total P 1.9 t (1.5–2.6 t). In the final loads, the periods ending 4 June and 22 October carry 85% (80–89%) of the sediment; June carries more sediment, and the two have similar N and P loads.
>
> **Role of this note:** the published EXO calibrations are a sensitivity test. Load values in this note are intermediate estimates at the single-value Cowan estimate, n = 0.046, without the Monte Carlo propagation.

Loads need a conversion from EXO3 turbidity (FNU) to suspended sediment concentration (SSC, mg/L). This note covers **published field calibrations made with the same sensor**, the YSI EXO turbidity smart sensor. Calibrations from other instruments (YSI 6136/6600, Hach and others) are not used. The note lists the EXO calibrations, shows how they are applied, and gives the resulting loads.

## Summary

- **Eight published EXO field calibrations were found:** two from the River Coln in England and six from rivers in Missouri and Kansas.
- **Each was applied to the quality-controlled Breamish record.** Every equation was applied directly to the screened and infilled turbidity series; no single ratio was used.
- **TIMS-period sediment load at n = 0.046:** 2,640–7,630 t across the eight calibrations, against 2,910 t with the site calibration and 2,590 t turbidity-equivalent (1:1).
- **The calibrations fall into two groups.** The two UK calibrations give about 1.0 mg/L per FNU; the six US calibrations give 1.5–3.1. The site samples match the two UK equations, and the six US equations overpredict them by 1.8–2.8 times (`EA_suspended_solids.md`).

## 1. The EXO calibrations

All use the EXO turbidity sensor (FNU), with SSC measured gravimetrically on paired water samples. The ratios are mg/L per FNU, worked out from each equation.

| Calibration | Site | Equation (SSC, mg/L) | n, R² | Calibrated range | Ratio at 10 / 100 / 1,000 FNU |
|---|---|---|---|---|---|
| Tye et al. 2024 | R. Coln, Fosse Bridge, England (82 km²; limestone, calcareous clay soils) | 1.052T − 1.27 | 141, 0.95 | T 2–124 | 0.93 / 1.04 / 1.05 |
| Tye et al. 2024 | R. Coln, Bibury, England (106 km²) | 0.976T + 3.09 | 58, 0.86 | T to about 124 | 1.28 / 1.01 / 0.98 |
| Markland and Buckley 2024 (USGS SIR 2024-5085) | Big River, Missouri (1,060 km²; sand, gravel and cobble bed) | 2.7435T^0.999 | 35, 0.96 | T 0.6–551 | 2.74 / 2.73 / 2.72 |
| USGS model archive 07144100 | Little Arkansas R. near Sedgwick, Kansas | 1.347T^1.13 | 108, 0.94 | SSC 2–1,790 | 1.82 / 2.45 / 3.31 |
| USGS model archive 07143672 | Little Arkansas R. at Halstead, Kansas | 1.418T^1.10 | 22, 0.98 | T ≥ 24 | 1.78 / 2.25 / 2.83 |
| USGS SIR 2021-5037 | Cottonwood R., Kansas | 2.49T^1.04 | 23, 0.96 | T ≤ 355 | 2.73 / 2.99 / 3.28 |
| USGS SIR 2021-5037 | Neosho R. at Neosho Rapids, Kansas | 1.30T^1.13 | 17, 0.99 | T 8–951 | 1.75 / 2.37 / 3.19 |
| USGS model archive 07182510 | Neosho R. at Burlington, Kansas | 2.48T^0.896 | 18, 0.93 | T 6.6–169 | 1.95 / 1.54 / 1.21 |

**Not used: Middle River, California** (USGS model archive 11312676; SSC = 1.02T + 3.28). It is a tidal channel calibrated only up to 18 FNU, so it isn't applicable to a river carrying storm turbidity of hundreds of FNU.

**The EXO evidence on particle size.** Kim et al. (2025) used an EXO in a flume. Fine sand (75–250 µm) gave about 30–45% less turbidity per unit volume than fine silt (under 38 µm), so the ratio is higher for sandier sediment. Breamish sampler sediment is sand-rich: median grain size 31–324 µm at the mid-reach site and 23–101 µm upstream (Olszewska et al., 2025). On that basis the Breamish might lie above the fine-sediment Coln calibrations, but the site samples do not show this (`EA_suspended_solids.md`). The samplers over-represent coarse material, so their grain size cannot place the Breamish within the range.

## 2. How the calibrations are applied

`p04_sediment_loads.m` applies each equation to every 30-minute reading of the screened and infilled turbidity record (`p02_turbidity_qc.m`, `Turbidity_QC.md`). It then multiplies by discharge (Manning rating at n = 0.046, with modelled stage in the stage gaps) and sums over each TIMS period. The Fosse Bridge equation is set to zero below 1.2 FNU, where it would otherwise go negative.

| Calibration | 10 Jan–20 Feb | 20 Feb–19 Mar | 19 Mar–4 Jun | 4 Jun–6 Aug | 6 Aug–22 Oct | Total (t) |
|---|---|---|---|---|---|---|
| Turbidity-equivalent (1:1) | 334 | 48 | 1,215 | 18 | 977 | 2,593 |
| Site calibration (1.12 T) | 376 | 54 | 1,366 | 20 | 1,098 | 2,914 |
| Coln, Fosse Bridge | 333 | 44 | 1,245 | 15 | 1,006 | 2,642 |
| Coln, Bibury | 372 | 64 | 1,268 | 27 | 1,008 | 2,739 |
| Big River | 914 | 132 | 3,319 | 49 | 2,670 | 7,083 |
| Little Arkansas, Sedgwick | 721 | 95 | 2,908 | 33 | 2,295 | 6,052 |
| Little Arkansas, Halstead | 680 | 92 | 2,678 | 32 | 2,124 | 5,605 |
| Cottonwood | 961 | 135 | 3,605 | 49 | 2,886 | 7,635 |
| Neosho, Neosho Rapids | 696 | 92 | 2,807 | 32 | 2,215 | 5,841 |
| Neosho, Burlington | 575 | 89 | 1,924 | 35 | 1,560 | 4,183 |

The turbidity-equivalent and site-calibration rows are from `results/tables/sediment_loads_by_period.csv` (`Load_infilled_t`, `Load_SSC_central_t`); the others are from `results/tables/sediment_loads_by_calibration.csv`.

**Extrapolation.**
- The highest screened turbidity in the TIMS deployment is 559 NTU (9 April 2024).
- About 20% of the turbidity-equivalent load is carried above 124 FNU, beyond the Coln calibrations, and about 60% above 58 FNU, the highest turbidity among the site samples.
- The power-law calibrations with exponents above 1 (Little Arkansas, Cottonwood, Neosho Rapids) give their highest ratios in the upper part of that range.

## 3. Limitations

- **None of the calibrations is from the Breamish or a similar upland catchment.** The two UK calibrations come from a fine-sediment limestone catchment. The six US calibrations are from plains and gravel-bed rivers with different geology.
- **The spread is wide.** Across the eight calibrations the TIMS-period load varies by a factor of about 3. The site samples (`EA_suspended_solids.md`) constrain the conversion to the low end, close to the Coln calibrations, but they only reach 58 FNU.

## References

- Kim et al. (2025) Turbidity and suspended sediment relationship based on sediment composition and particle size distribution. *Scientific Reports.* https://www.nature.com/articles/s41598-025-00435-2
- Tye, A.M. et al. (2024) Assessment of suspended sediment export and dynamics using in-line turbidity sensors and time series statistical models. *Earth Surface Processes and Landforms* 49, 4113. https://doi.org/10.1002/esp.5952
- Markland, K.M. and Buckley, C.E. (2024) *Suspended sediment and trace element transport in the Big River downstream from the Old Lead Belt in southeastern Missouri, 2018–21.* USGS Scientific Investigations Report 2024-5085. https://pubs.usgs.gov/publication/sir20245085/full
- USGS (2021) Scientific Investigations Report 2021-5037, appendices 5, 7 and 8 (Cottonwood and Neosho Rivers, Kansas). https://pubs.usgs.gov/sir/2021/5037/
- USGS National Real-Time Water Quality model archive summaries for stations 07144100, 07143672 and 07182510. https://nrtwq.usgs.gov

The equations were taken from the full texts (Tye et al. 2024, the USGS appendices and the model archives). The Big River equation was checked against the report (Equation 1, station 07017610, EXO2, n = 35). Coefficients reported with a bias-correction factor (Little Arkansas) include it.
