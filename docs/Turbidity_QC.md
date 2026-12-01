# Turbidity record: quality control

> **Note (SSC conversion):** loads in this note are turbidity-equivalent (1 mg/L per FNU) and computed at the single-value Cowan estimate of Manning's n, n = 0.046. See `EA_suspended_solids.md` and `Turbidity_SSC_calibration.md`.
>
> **Note (final loads):** the final loads are the median and 5th–95th percentile of the Monte Carlo propagation in `Load_bootstrap.md`, with a **site turbidity–SSC calibration from EA suspended solids samples** (SSC = 1.12 × turbidity; `EA_suspended_solids.md`), Manning's n, turbidity QC, discharge modelled for stage gaps and the analytical uncertainty of N and P: TIMS-period sediment 2,100 t (1,600–2,900 t), total N 5.3 t (4.1–7.1 t), total P 1.9 t (1.5–2.6 t). Load values in this note are intermediate, turbidity-equivalent estimates that show the effect of the QC. In the final loads, the periods ending 4 June and 22 October carry 85% (80–89%) of the sediment; June carries more sediment, and the two have similar N and P loads.
>
> **Note (record start):** the QC starts on 10 January 2024, using stage modelled from EA gauges for 10–31 January (`p01_stage_infill.m`). It removes 2 spikes in that period and finds no fouling. Modelled-stage readings are left out of the stage–turbidity rating fit, the clean-storm check and the storm inventory. Counts and percentages in sections 3 and 5.1 refer to the record from 31 January, when measured stage starts.


This note describes the quality control of the upstream sonde's 30-minute turbidity record, 10 January 2024 – 31 May 2025. It sets out what was removed, the evidence for each removal, and how sensitive the results are.

**Files.**
- **`turbidityQC.m`:** the QC function. Every test and threshold is documented in its header.
- **`p02_turbidity_qc.m`:** applies the QC and writes the screened record and the evidence tables.
- **`channelRating.m`:** the Manning rating (hydraulic radius R = A/P).
- **`p04_sediment_loads.m`:** the TIMS-period loads, built from the screened record.
- **Downstream sonde:** `data/ea/EA_E01530A_Till_Harehope_downstream_turbidity_2022-2025.csv` (see `EA_sonde_comparison.md`).
- **Outputs in `results/diagnostics/`:**
  - `US_turbidity_QC.csv`: every reading with its flag, the screened and infilled turbidity, and an "interpolated" marker;
  - `qc_windows.csv`: each candidate window and the evidence for it, including the ratio to the downstream sonde;
  - `qc_sensitivity.csv`;
  - `storm_inventory.csv`;
  - `table5_event_qc.csv`.
- **Figures in `results/figures/`:** `Turbidity_QC_overview.png`, `Turbidity_QC_windows.png`, `Turbidity_stage_rating.png` and `Sediment_cumulative_load.png`.

---

## Summary

- **Main removals.** Between 31 January and 22 October 2024, 12.9% of readings are removed as fouling or obstruction and 5.5% as other sensor faults (spikes, sub-floor readings, low-reading malfunction). Over the whole TIMS deployment from 10 January, 17.0% of readings are removed. The biggest episode runs from the falling limb of the 9 April 2024 flood to a cleaning step at 09:30 on 29 April. Other episodes are on 2–9 September, 13–19 September and 21–28 October 2024. There is also a low-reading malfunction at very low flow in July–August 2024.
- **Every fouling removal is corroborated.** Each needs a 10-times departure from the usual stage–turbidity relationship plus independent evidence: an erratic signal, a step at constant stage, or sensor saturation.
- **Suspect windows are tested against a second sonde.** Uncorroborated anomalies, sustained departures and storm plateaus are flagged Suspect and compared with the EA sonde 5 km downstream (lagged 1 h). A window whose median is more than twice the downstream median is removed. All five Suspect windows in the TIMS deployment (22 September – 16 October 2024) read 2.5–37 times the downstream sonde and are removed, including the 16 October storm plateau. One Suspect window remains, on 23 November 2024, outside the deployment.
- **Readings after data gaps get the same test.** The first 6 h after each turbidity gap of a day or more are compared with the downstream sonde. This removes the readings of 5 April 2024, when the sonde returned from a gap reading 665–800 NTU at constant stage while the downstream sonde read 50–58 NTU.
- **Hourly logging.** From August 2024 to March 2025 the logger mostly recorded hourly. The delivered half-hourly values in between are interpolated (19% of the record), so the tests run on measured readings only.
- **Effect on loads (turbidity-equivalent, n = 0.046).** The best-estimate sediment load for the TIMS deployment is **2,593 t**, against 5,166 t from the record as delivered. With removed readings left unfilled it is 1,898 t.

---

## 1. Data

- **Source.** `US_QC_data.mat` holds stage and turbidity at 30-minute steps. Measured stage exists from 31 January 2024; for 10–31 January and for the stage gaps of 27 March – 5 April and 25–30 May 2024, stage is modelled from EA gauges (`p01_stage_infill.m`). From 31 January the record has 23,376 readings to 31 May 2025, 12,720 of them before the end of the TIMS deployment on 22 October 2024.
- **Pre-processing.** Before the record was supplied, readings above 2,000 NTU had been deleted and gaps of up to two readings filled linearly.
- **Downstream sonde.** EA station E01530A, about 5 km downstream, matched to each upstream reading at a 1 h lag (nearest reading within 20 minutes).
- **Not available.** The raw data, field visit and cleaning logs, and storm samples for calibration (the EA suspended solids samples at the sonde are routine and rarely catch storms; `EA_suspended_solids.md`). Several judgements below depend on them (section 6).

## 2. Tests and the evidence for them

Each reading gets one flag. Readings flagged Spike, Below floor, Fouling or obstruction, or Low-reading malfunction are **removed** (set to missing in `Turbidity_screened_NTU`). Low stage and Suspect readings are **kept**.

| Test | Rule | Evidence for the rule |
|---|---|---|
| **Interpolated readings** | a reading that is the exact midpoint of its neighbours | Up to 96% of readings at :30 in September 2024 and February 2025 are midpoints, against 2–5% before August 2024. A single bad hourly reading would otherwise look three readings wide. The test finds 4,507 interpolated readings from 31 January. |
| **Spike** | a Hampel-type test on measured readings: more than twice the 5-point median, more than 50 NTU above it, and more than 3 scaled MADs above it. Interpolated readings next to a spike go with it. | A single reading many times its neighbours is not hydraulically plausible, even in a storm: real storm peaks span several readings. This test applies during storms too. Without that, spikes such as 1,360 NTU on 23 May against a median of 93 would be kept. |
| **Below floor** | below 0.5 NTU; also readings below 1 NTU within 24 h of one | All sub-0.5 NTU readings are in July–September 2024. In 36 other months, including the low-flow summers of 2022, 2023 and 2025, the minimum is 0.62 NTU. The 1 NTU extension removes whole decay episodes rather than truncating them, so 0.5–0.9 NTU readings inside the same decays go too. |
| **Anomaly (candidate)** | the 12-hour median of log turbidity is more than 10 times above (or below) the stage rating for at least 6 h, outside storm responses (a stage rise of at least 5 cm in 6 h, and the 6 h after) | The rating is the median of log turbidity in 15 stage bands, refitted without removed readings and without modelled-stage readings, so a single storm can't distort it. Where stage is missing, the expected value is missing. |
| **Erratic (corroboration)** | the 6-hour median *roughness* (how far a measured reading departs from its 5-point median) is above 0.08 for at least half the window | Roughness is near zero on smooth storm rises and recessions: clean storm medians are 0.003–0.08, and the 23 November first flush scores 0.000. Fouled sensors jump up and down: 61% of fouled readings exceed 0.08. No clean 24-hour block at stage ≥ 0.05 m has half its readings above 0.08. |
| **Step (corroboration)** | the 6-hour median falls fivefold at a stage change under 2 cm, within 3 h before to 24 h after the window end | This is the signature of a sensor being cleaned or clearing. |
| **Saturation (corroboration)** | readings at 1,900 NTU or above at stage below 0.5 m, or censored readings | Values at the sensor ceiling at baseflow. |
| **Malfunction (corroboration)** | at least 10% of the low window's readings below the floor | |
| **Window extent** | extended back over rough readings (but not into storm responses), forward while readings stay rough or more than 10 times the rating, bridging gaps of up to 3 h; windows less than 36 h apart are one episode, and Suspect windows next to fouling join it | A fouled sensor stays fouled until it reads normally again. |
| **Suspect: uncorroborated** | an anomaly candidate with none of the corroborating evidence above | Guards against removing a real response (for example 23 November 2024). |
| **Suspect: sustained** | 48-hour median more than 3 times the rating for at least 72 h | This happens nowhere else in the record (other periods above 3 times last at most 2 days). |
| **Suspect: plateau** | at least 3 h above 10 times the rating, ending in a fivefold drop between measured readings at a stage change under 5 cm | The same step signature as fouling, but during a storm, so it is passed to the downstream test rather than removed directly. |
| **Downstream test (Suspect windows)** | where the downstream sonde covers at least half the window and the window's median is more than twice the downstream median, the window is removed as an obstruction | In Good periods upstream/downstream is 0.79 (interquartile range 0.53–1.00), and over every classified storm outside October 2024 it is at most 1.40. |
| **Downstream test (after gaps)** | the first 6 h after every turbidity gap of at least 24 h get the same test | A redeployed sensor may still be settling. On 5 April 2024 it read about 800 NTU at constant stage while the downstream sonde read about 50 NTU. |
| **Low stage (information)** | stage below 0.05 m | The sonde may be barely submerged. Kept: in spring 2025 these readings look normal. |

## 3. What was removed

**Fouling and malfunction windows**

| Window | Length | Median | Stage | Corroboration |
|---|---|---|---|---|
| 10 Apr 03:30 – 29 Apr 09:00 2024 | 19.3 days | 141 NTU | 0.16–1.33 m | erratic (62%); step from 40 to 1.7 NTU at 09:30 on 29 Apr |
| 2 Sep 19:00 – 9 Sep 10:30 2024 | 6.7 days | 210 NTU | 0.07–0.23 m | erratic (64%), saturation, censoring; step on 9 Sep |
| 13 Sep 03:00 – 19 Sep 14:30 2024 | 6.5 days | 47 NTU | 0.04–0.07 m | erratic (69%); step on 19 Sep |
| 21 Oct 02:30 – 27 Oct 19:30 2024 | 6.7 days | 953 NTU | 0.00–0.52 m | erratic (67%), saturation, censoring; step; record breaks. A storm plateau on 28 Oct 03:30–11:00 (median 1,066 NTU) joins the same episode. |
| 19 Mar 17:30 – 20 Mar 09:00 2025 | 0.7 days | 54 NTU | 0.00 m | erratic, saturation (sonde out of the water) |
| 7 low-reading windows, 12 Jul – 1 Sep 2024 | 11 days total | 0.03–0.19 NTU | 0.05–0.09 m | 78–100% of readings below the floor |
| Spikes | 84 readings | | | |
| Below floor, outside the windows above | 422 readings | | | |

**Windows removed by the downstream test**

| Window | Type | Length | Upstream / downstream |
|---|---|---|---|
| 5 Apr 11:00–16:30 2024 | after a gap (27 March – 5 April) | 6 h | 4.4 |
| 7 Sep 19:00 – 8 Sep 00:30 2024 | after a gap, inside the September fouling | 6 h | 319 |
| 22 Sep 13:00–15:30 2024 | Suspect, storm plateau | 3 h | 37 |
| 25 Sep 01:00–04:00 2024 | Suspect, storm plateau | 3.5 h | 7.8 |
| 2 Oct 06:30–09:30 2024 | Suspect, storm plateau | 3.5 h | 10 |
| 13 Oct 07:00 – 16 Oct 10:30 2024 | Suspect, sustained | 76 h | 2.5 |
| 16 Oct 05:00–13:00 2024 | Suspect, storm plateau | 8.5 h | 6.8 |

The other 11 post-gap windows read 0.04–1.02 times the downstream sonde and are kept.

**April 2024.** This is the removal that matters most for the loads.
- **The falling limb is erratic.** Its median 30-minute relative change is 0.58, against 0.03–0.06 on the falling limbs of every other large storm. It also has 21 reversals of more than threefold in 36 h, against 0–2 elsewhere.
- **Recovery after other floods is quick.** After the larger 8 December 2024 flood (3.05 m), turbidity was back at the rating within 4 days. In April it stayed 10–100 times above for 19 days and then dropped in a single step at constant stage.
- **Where the removal starts.** It starts at 03:30 on 10 April, 9.5 h after the peak, where the roughness becomes continuous. The peak and the early falling limb are kept, but with isolated spikes of several hundred NTU removed by the Hampel test, leaving the coherent lower envelope near the peak.
- **5 April.** The sonde returned from its 27 March – 5 April gap reading 665–800 NTU at a constant 1.75 m stage, while the downstream sonde read 50–58 NTU. These readings are removed by the after-gap test.

**October 2024.**
- **13–16 October (sustained).** For three days, at 0.23–1.86 m, turbidity runs 3–5 times the rating. After other floods it is 0.8–1.2 times. There is no step or saturation, but the window reads 2.5 times the downstream sonde, consistent with a partial obstruction after the 9 October flood.
- **16 October, 05:00–13:00 (plateau).** Turbidity reaches 1,045–1,577 NTU on the storm's first rise, then falls from 1,077 to 115 NTU between two readings at near-constant stage. The downstream sonde read 55–124 NTU, and the next day's larger peak (2.51 m) reached only 164 NTU upstream.

**Effect on the infill rating.** Left in, the 16 October plateau and the 5 April readings inflate the stage–turbidity infill rating at 1.5–2 m stage (band mean 310 NTU, against 92 NTU without them), and with it the infilled loads in April.

## 4. What was kept but flagged

- **23 November 2024 (Suspect).** This window passes the 10-times test, but it is a smooth rise and fall (2 → 49 → 17 NTU) on a 4 cm stage rise. It has no corroboration, so it is not removed. It has no downstream ratio in `qc_windows.csv` and stays Suspect. It lies outside the TIMS deployment.
- **Low stage (spring 2025 especially).** These readings are kept. Stage reads 0.001–0.01 m for weeks in March–May 2025 while turbidity stays smooth. That points to drift or a datum shift in the depth sensor rather than an exposed sonde. It matters for 2025 discharge, not for the 2024 TIMS loads.

## 5. Results

### 5.1 Flags

| Flag | Whole record from 31 Jan 2024 | 31 Jan – 22 Oct 2024 |
|---|---|---|
| Good | 54.9% | 62.7% |
| Low stage (kept) | 17.7% | 2.5% |
| Suspect (kept) | 0.1% | 0.0% |
| Spike (removed) | 0.4% | 0.5% |
| Below floor (removed) | 1.8% | 3.3% |
| Fouling or obstruction (removed) | 8.4% | 12.9% |
| Low-reading malfunction (removed) | 0.9% | 1.7% |
| Censored | 0.7% | 1.2% |
| Missing | 15.3% | 15.2% |

### 5.2 Sediment loads per TIMS period (t)

All loads use the Manning rating with R = A/P at n = 0.046 and are turbidity-equivalent (`results/tables/sediment_loads_by_period.csv`). Stage gaps are filled with modelled stage. The best estimate fills removed, censored and missing readings from the *mean* stage–turbidity rating, a band-wise smearing estimate. The median rating gets the median right but under-predicts the mean, which is what loads need. On nine clean storms, observed load / mean-rating load is 0.56–1.89 (median 1.15). That range gives the bounds on the infilled share.

| Period | Modelled stage | Delivered | Screened, not filled | **Best estimate** | Infill range | Upper | Infilled share |
|---|---|---|---|---|---|---|---|
| 10 Jan – 20 Feb 2024 | 52% | 356 | 328 | **334** | 332–340 | 356 | 2% |
| 20 Feb – 19 Mar | 0% | 48 | 48 | **48** | 48 | 48 | 0% |
| 19 Mar – 4 Jun | 18% | 2,858 | 620 | **1,215** | 954–1,742 | 2,858 | 49% |
| 4 Jun – 6 Aug | 0% | 18 | 17 | **18** | 17–19 | 18 | 7% |
| 6 Aug – 22 Oct | 0% | 1,885 | 886 | **977** | 937–1,058 | 2,766 | 9% |
| **Total** | | **5,166** | **1,898** | **2,593** | **2,289–3,208** | **6,047** | |

- **Columns.** Delivered is the record as supplied (`Load_delivered_t`); Screened, not filled is `Load_screened_t`; the best estimate is `Load_infilled_t`.
- **Suspect readings.** No Suspect readings remain in the TIMS deployment, so the load without them (`Load_noSuspect_t`) equals the best estimate.
- **Infilled share.** The 19 March – 4 June period has the largest infilled share (49%): it contains the April fouling and the 27 March – 5 April gap, in which there is no turbidity and the load comes from the rating at modelled stage.
- **Upper.** Upper is the data as delivered with deleted readings set to 2,000 NTU. It is a bound, not an estimate.

### 5.3 Sensitivity (`results/diagnostics/qc_sensitivity.csv`)

There are 26 alternative settings. Each variant refits its own rating for the infill. With the default settings, 1,169 h are removed in the TIMS deployment. The 19 March – 4 June best estimate stays within 1,208–1,241 t, and 6 August – 22 October within 961–983 t, except for five settings:

| Setting | 19 Mar – 4 Jun | 6 Aug – 22 Oct | Why it matters |
|---|---|---|---|
| Default | 1,215 | 977 | |
| Anomaly threshold 20× (default 10×) | 1,918 | 989 | Less of the April fouling qualifies |
| Storm response threshold 2 cm (default 5 cm) | 1,617 | 982 | The small stage bump on 10 April then counts as a storm, which delays the April onset |
| Step ratio 10 (default 5) | 1,351 | 1,343 | The ninefold drop that ends the 16 October plateau no longer qualifies, so the plateau is neither flagged nor tested against the downstream sonde |
| Hampel k = 2 (default 3) | 1,332 | 1,291 | More readings removed as spikes |
| No downstream test | 1,597 | 1,593 | The Suspect windows and the 5 April readings are kept, and they raise the infill rating at 1.5–2 m |

The loads are insensitive to the merge distance, the anomaly window, the minimum window, the storm response window, a storm response threshold of 10 cm, the roughness threshold (0.05–0.15), the corroboration fraction, a step ratio of 3, the floor, the spike size, Hampel k = 5, an anomaly threshold of 5× and a downstream ratio of 3.

### 5.4 N and P

N and P loads are computed from the final sediment loads (`Load_bootstrap.md`, `p07_nutrient_composition.m`), not from the intermediate loads in this note.

### 5.5 Selected storms (`results/diagnostics/table5_event_qc.csv`, `results/diagnostics/storm_inventory.csv`)

The 14 selected storms used in the QC and load checks are numbered 1–14 in date order (column `Storm`; `SelectedStorm` in the storm inventory).

- **Storms 1–7 (February – March 2024)** have no flagged readings.
- **Storm 8 (9–11 July 2024).** 20% of its readings are removed (low-reading malfunction), which affects its baseline and HImid.
- **Storms 10–13 (August 2024 – February 2025).** 38–50% of their readings are interpolated, so their hysteresis loops are effectively at hourly resolution. Storm 13 also has 11% low-stage readings.
- **The largest storms.** None of the seven 2024 storms above 1.4 m is among the selected storms.
  - 23 May, 9 October, 24 November and 8 December have usable turbidity after QC (0–6% of readings removed within 24 h of the peak; the 24 November storm contains the 23 November Suspect window).
  - The 17 October storm loses its rising-limb plateau (14% removed), and the 9 April storm its fouled falling limb (38%).
  - The 5 April storm has no turbidity on its rising limb (48% missing).

The rule-based events and their classification are in `Event_analysis.md`.

## 6. Limitations

1. **Field logs.** No visit or cleaning logs were available. They would date the steps (29 April, 9 and 19 September, 28 October 2024) directly and bear on the October removals made by the downstream test.
2. **Raw data.** Readings above 2,000 NTU were deleted before the record was supplied, so they are treated as censored.
3. **Downstream sonde.** The EA records are labelled "Unchecked", and the downstream sonde is 5 km away. Its use rests on the close agreement between the two sondes in clean periods and storms (`EA_sonde_comparison.md`).
4. **Turbidity–SSC conversion.** Loads in this note are turbidity-equivalent. The conversion to SSC is covered in `EA_suspended_solids.md` and `Turbidity_SSC_calibration.md`.
5. **Stage.** Stage gaps are filled with modelled stage; in the spring gaps there is no turbidity either, so those loads come entirely from the infill rating. A possible depth-sensor drift in 2025 (section 4) affects 2025 discharge.
6. **Judgement in the rules.** The rules are objective and reproducible, but the thresholds are still choices. The sensitivity table shows which ones matter.
