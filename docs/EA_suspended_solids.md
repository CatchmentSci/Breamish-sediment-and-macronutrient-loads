# EA suspended solids samples at the sonde: a site turbidity–SSC calibration

`p03_site_calibration.m` pairs the EA suspended solids samples with the sonde turbidity and fits the site calibration. The loads use this calibration (`p04_sediment_loads.m`, `Load_bootstrap.md`); the published EXO calibrations (`Turbidity_SSC_calibration.md`) are a sensitivity test. Result: TIMS-period sediment 2,100 t (5th–95th percentile 1,600–2,900 t).

## Source

- **EA Water Quality Archive** (new API, `https://environment.data.gov.uk/water-quality`; the old archive API has been retired).
- **Search:** all sampling points within 15 km of the sonde. There are 139, of which 59 are river points.
- **Determinand 0135**, "Solids, Suspended at 105 C" (mg/L). No turbidity determinands were found at these points.

**Relevant points**

| Point | Name | Distance from sonde | Samples | Since May 2022 |
|---|---|---|---|---|
| **NE-41000098** | **Breamish at Harehope Hall** (NU 07641 20395) | **at the sonde** | **982 (2000–2026)** | **214** |
| NE-41000035 | Till at Doddington Bridge | 12.9 km | 955 | 214 |
| NE-41000039 | Lilburn Burn at Lilburn Towers | 6.2 km | 981 | 214 |
| NE-41000391 | Breamish u/s Linhope Burn | 12.2 km | 31 | 31 |
| Others (Brandon, Roddam, Chatton, Linhope) | | 4–12 km | closed before 2007, or few samples | |

**Harehope Hall samples**
- Routine monitoring, roughly weekly.
- Almost all taken between 07:00 and 10:00 (local time assumed; converted to UTC).
- 351 of 982 are below the limit of detection (mostly <3 mg/L).
- Stored in `data/ea/EA_WQA_NE-41000098_Breamish_HarehopeHall_suspended_solids.csv`.

## Pairing with the sonde

**Matching:** each sample is matched to the sonde's raw turbidity at the sample time (`US_QC_data`, May 2022 – May 2025). That gives 124 pairs, 80 of them above the detection limit.

**Screening for fouling.** The sonde record before 2024 has not been quality-controlled. Pairs were excluded if:
- the sample is below the limit of detection;
- they fall in a window removed by the turbidity QC (2024–25; `Turbidity_QC.md`); or
- the sonde read at least 3 times, or at most 0.25 times, the independent EA sonde downstream (E01530A, median of 0.5–2.5 h after the sample; the normal ratio is about 0.8).

16 pairs above the detection limit were excluded. Their median is 70 NTU at the sonde against 5.3 mg/L in the lab. Five samples fall in windows removed by the turbidity QC:

| Date | Sonde turbidity (NTU) | Lab SS (mg/L) |
|---|---|---|
| 15 Apr 2024 (fouling) | 341 | 3.5 |
| 22 Apr 2024 (fouling) | 537 | 3.4 |
| 5 and 18 Sep 2024 (fouling) | 27–37 | <3 |
| 28 Oct 2024 (fouling) | 781 | 12 |

64 clean pairs remain (`results/diagnostics/ea_ss_turbidity_pairs.csv`).

## Result

| Fit (clean pairs) | Result |
|---|---|
| Through origin, turbidity > 5 NTU (n = 24) | **SS = 1.12 T** (bootstrap 95% CI 0.98–1.25; R² 0.88 applied to all 64 clean pairs) |
| Ordinary least squares, all clean pairs (n = 64) | SS = 1.07 T + 1.6 (R² 0.89) |
| SS/T, turbidity > 20 NTU (n = 8) | 1.09 (IQR 1.00–1.23) |

The loads use the through-origin fit, SS = 1.12 T, with its slope uncertainty (10,000 bootstrap resamples of the pairs; `p05_load_bootstrap.m` draws from them). Pairs below 5 NTU are left out of the fit because their suspended solids concentrations lie at or near the 3 mg/L detection limit.

**Published EXO calibrations against the site samples** (turbidity > 5 NTU, median predicted/observed SS):

| Calibration | Predicted / observed |
|---|---|
| R. Coln, Fosse Bridge (UK) | **0.94** (IQR 0.71–1.25) |
| R. Coln, Bibury (UK) | **1.17** (0.91–1.86) |
| Burlington, KS | 1.77 |
| Halstead, Neosho Rapids, Sedgwick (KS) | 1.91–2.01 |
| Big River (MO), Cottonwood (KS) | 2.70–2.76 |

**The site samples match the two UK Coln calibrations.** All six US calibrations overpredict by 1.8–2.8 times.

## Caveats

- **Range.** Clean pairs reach only 58 NTU and 69 mg/L, because routine weekly sampling rarely catches storms. About 60% of the TIMS-period turbidity-equivalent load is carried above 58 NTU (up to 559 NTU), so the calibration is extrapolated there. The Coln calibrations were themselves fitted only to about 124 NTU.
- **Method.** EA "suspended solids at 105 °C" is a total-suspended-solids-type method. Where sand is in suspension, it can under-measure SSC (Gray et al. 2000, USGS WRIR 00-4191). At routine (mostly moderate) flows the effect is probably small. In storms it could make the true SSC/turbidity ratio higher than 1.1.
- **Timing.** EA sample times are assumed to be local clock time. Treating them as UTC instead gives the same result.
- **Spot samples.** These are grab samples from the bank, set against a point sensor.
- **The 2022–23 sonde record** contains unflagged fouling. The screen relies on the downstream EA sonde.
