# Storm events and hysteresis

**Scripts**
- `detectEvents.m`: event rules; `manningNMedian.m`: the median n at which its thresholds are applied.
- `p06_event_analysis.m`: hysteresis, classification, audit and tables.
- `p05_load_bootstrap.m`: event loads.

**Outputs**
- `results/diagnostics/events_rule_based.csv`: all events.
- `results/diagnostics/storms_in_unfilled_gaps.csv`.
- `results/diagnostics/modelled_discharge_test.csv`: the test in section 3.
- `results/tables/table4_hysteresis_classes.csv` (Table 4 of the article) and `results/tables/table5_events.csv` (Table 5 of the article).
- `results/figures/Event_hysteresis.png`.

Storm events are detected from the discharge record by fixed rules, and loop shape is classified from hysteresis indices with stated thresholds. Loads are calculated for every event, including those that can't be classified.

## 1. Method

| Step | Rule |
|---|---|
| Discharge | Manning rating, from measured stage. Within the TIMS deployment, stage gaps are filled with discharge modelled from EA gauges (`p01_stage_infill.m`). Event timing and hysteresis indices don't depend on n; reported discharges use the median n (0.068). |
| Peak | Prominence ≥ 1 m³/s, at least 24 h from a larger peak. The 1 m³/s thresholds (here and in Keep) apply to discharge at the median n (0.068), the n at which discharge is reported. |
| Start | Onset of the rise: the last time before the peak within 5% of the rise above the lowest flow in the previous 48 h (no further back than the previous peak) |
| End | Recession to 25% of the rise, the trough before the next storm, or 96 h, whichever comes first |
| Keep | Rise ≥ 1 m³/s **and** ≥ 25% of the starting flow. The second condition drops small bumps on the recession of a larger storm. |
| Turbidity | Screened record (readings failing QC set to NaN, nothing filled; `Turbidity_QC.md`). Gaps of up to 3 h are interpolated: hourly logging, single spikes, and telemetry readings missing from the delivered file (`EA_sonde_comparison.md`). |
| Not classified | Any modelled discharge in the event (section 3); rise not observed; falling limb does not reach Qmid; turbidity missing at Qmid; any fouling or malfunction reading; more than 10% of readings without usable turbidity; or turbidity not seen downstream: summed over the event, more than twice the EA sonde 5 km downstream (lagged 1 h; tested where that sonde covers at least half the event). Classified storms are 0.55–1.40. |
| Downstream check | Rise at the Weetwood Bridge gauge, lagged 10.5 h. Events with a rise < 0.1 m³/s are kept but flagged. |
| HImid | Lawler et al. (2006): turbidity on the rising and falling limbs at Qmid, the midpoint of the rise. HImid = T_RL/T_FL − 1 if T_RL > T_FL, otherwise 1 − T_FL/T_RL. |
| HImean | Lloyd et al. (2016)-type index. Discharge and turbidity are normalised to 0–1 within the event. HI_k = T_rising − T_falling at 0.3, 0.4 … 0.9 of the rise; HImean is their mean. |
| Class | **Non-discernible:** turbidity varies by < 5 NTU (about twice base-flow turbidity of 2–4 NTU), or every \|HI_k\| < 0.1. **Clockwise:** every HI_k ≥ −0.1 and HImean > 0. **Anticlockwise:** every HI_k ≤ 0.1 and HImean < 0. **Figure-of-eight:** otherwise. |
| Loads | Monte Carlo replicates over the rule-based event window (`p05_load_bootstrap.m`): site calibration, n, QC, and the modelled-flow error for gap events (median, 5th–95th percentile) |

The thresholds are stated choices, not fitted values.

## 2. Audit: missed and spurious events

**Missed storms.** Every storm at the Weetwood Bridge gauge between 10 January 2024 and 31 May 2025 (prominence ≥ 1 m³/s, at least 24 h apart; 52 peaks) was matched to the sonde.

| Outcome | Storms | Notes |
|---|---|---|
| Detected | all but those below | Includes the 11 storms in the infilled stage gaps of the TIMS deployment: 11, 22, 24, 26 and 30 Jan; 27 Mar, 2, 3–4 and 5 Apr; 26 and 30 May 2024 |
| In stage gaps that are **not infilled** | 3 | 6 Jan 2025 and 13 Jan 2025 (about 19–20 m³/s at Weetwood); 17 Apr 2025 (small). These fall outside the TIMS deployment, so no modelled stage is carried through the QC. |
| Below the detection threshold at the sonde | 4 | 17 Jun, 9 Sep and 28 Oct 2024, 13 Mar 2025. Sonde rises were 0.3–1.0 m³/s, while Weetwood saw 3–6 m³/s from other tributaries. |
| Merged into a neighbouring event | 1 | 11–12 Feb 2025, a double peak 20 h apart; only the larger peak is kept |

**Caveat on small events.** The sonde rating underestimates low flows by up to ten times (`Gauge_comparison.md`). So a small storm rising from a low summer or autumn base can register at the sonde as less than 1 m³/s. Small low-flow events are therefore under-represented. They carry little sediment.

**Spurious events.**
- **Removed.** The relative-rise rule removes two small bumps on large recessions: 7 April 2024 (+14% at about 7.5 m³/s) and 9 December 2024 (+9% at about 22 m³/s). Neither produced any response at Weetwood.
- **Flagged, kept.** One event had no downstream response: 4 December 2024 (non-discernible). It may be a local or short-lived rise attenuated before Weetwood.
- **Close to the threshold.** Six small storms rise by more than 1 m³/s at n = 0.046 but by less than 1 m³/s at the median n, and so are not events: 18 February, 2 and 6 September, 19 October and 18 December 2024, and 23 March 2025 (together about 12 t).
- **No stage artefacts.** No event shows abrupt stage steps or stuck values.
- **Gaps are not bridged.** Peaks are sought separately in each gap-free stretch of discharge (`detectEvents.m`). An earlier version searched the record with gaps removed, so the values either side of a gap were treated as neighbours. That produced one spurious, unclassified event on 24 January 2025 (0.6 t) across two short stage gaps.

## 3. Should events with modelled discharge be included?

**Test** (`p06_event_analysis.m`, section "Test: can modelled discharge stand in for measured discharge?"; `results/diagnostics/modelled_discharge_test.csv`). Every classified event (measured stage throughout) is classified again with the out-of-month modelled discharge of `p01_stage_infill.m` (each month predicted by a model fitted without it) over the same window, with the model's own peak and the same turbidity and rules.

| | Result |
|---|---|
| Same class | 25 of 28 events (89%) |
| Changed class | 15 Mar 2024 (clockwise F8 → anticlockwise F8), 23 May and 8 Dec 2024 (clockwise → clockwise F8; 8 Dec is the largest storm) |
| HImid, measured vs modelled | r = 0.83 (Spearman 0.80); same sign 88%; median difference 0.31 |

**Conclusion.**
- **Hysteresis: not used.** Classes mostly survive, but 3 of 28 change, including the largest storm, and HImid differs by a median of 0.31 (r = 0.83). The loop direction depends on timing differences of an hour or two between turbidity and discharge, similar to the modelled peak timing error.
- **Loads: appropriate.** The load integrates over the event, and its uncertainty is already propagated (storm load ratio, modelled/measured, median 0.90, range 0.49–1.51).
- **What the scripts do.** The 11 gap storms are in the event inventory with loads but no class. Six of them (27 Mar – 4 Apr and 26–30 May 2024) have no turbidity at all, so their loads rest on the stage–turbidity rating.

## 4. Results

**Events.** 44 events between 10 January 2024 and 31 May 2025, 34 of them in the TIMS deployment. Of the 14 selected storms (`p05_load_bootstrap.m`, `Load_bootstrap.md`), 12 pass the event rules; these are the 12 events of Table 5 of the article. The other two, 18 February 2024 and 23 March 2025, rise by less than 1 m³/s at the median n.

### Classes (Table 4 of the article; `table4_hysteresis_classes.csv`)

| Class | Events (in TIMS) | Mean sediment load, t (5th–95th) | Median event load, t | Share of all event load |
|---|---|---|---|---|
| Clockwise | 25 (18) | 71 (57–92) | 7.0 | 66% |
| Anticlockwise | 0 | – | – | 0% |
| Clockwise figure-of-eight | 1 (1) | 2.0 (1.6–2.6) | 2.0 | 0.1% |
| Anticlockwise figure-of-eight | 0 | – | – | 0% |
| Non-discernible | 2 (1) | 0.70 (0.50–0.90) | 0.70 | 0.1% |
| Not classified | 16 (14) | 58 (42–84) | 16 | 34% |

**Why 16 events are not classified**
- 11 have discharge modelled for a stage gap: January, late March – early April, and late May 2024.
- 2 have sensor fouling or malfunction: 12 and 17 October 2024, which contain suspect windows removed after the downstream-sonde check.
- 1 has turbidity more than twice the downstream sonde's: 20 October 2024 (2.3×).
- 1 has more than 10% of turbidity missing or removed (1 January 2025).
- 1 has a rise that fell in a stage gap (20 February 2025).

**Findings**
- **Clockwise hysteresis dominates.** It accounts for 25 of the 28 classifiable events (89%), and for more than 99% of the sediment load of classified events.
- **The three largest classified storms are clockwise:** 8 December, 9 April and 9 October 2024, at 300–850 t each. The 17 October 2024 storm (330 t) is not classified: its turbidity includes a plateau on 16 October that the downstream sonde did not see, and that window is removed by the QC.
- **The 3–5 April 2024 storms** (about 320 t together) fall in a stage gap and can't be classified. On 5 April the sonde returned from its gap reading 800 NTU at constant stage while the downstream sonde read about 50 NTU; the first 6 h after the gap are removed (post-gap check, `turbidityQC.m`) and infilled from the stage–turbidity rating.
- **One figure-of-eight loop meets the criteria: 15 March 2024** (2.0 t; turbidity 2.4–9.7 NTU; Figure 3B of the article).
  - Its loop index changes sign: HI_k is −0.13 and −0.31 at 70% and 80% of the rise, and +0.35 at 90%.
  - HImean is close to zero (+0.02), so the direction is uncertain. A window starting part-way up the rise (15 March 16:48) gives HImean −0.02, an anticlockwise figure of eight.
  - Some large clockwise events show secondary loops by eye: 9 October, 2 December, and the start of 8 December. Those secondary loops are smaller than the 0.1 threshold, or below 30% of the rise.
- **The minimum turbidity range matters for small events.** Classes at other thresholds (sensitivity test):

  | Minimum range | Clockwise | Clockwise F8 | Anticlockwise | Non-discernible |
  |---|---|---|---|---|
  | 10 NTU | 22 | 0 | 0 | 8 |
  | 5 NTU (adopted) | 25 | 1 | 0 | 4 |
  | 2 NTU | 27 | 2 (adds 5 March 2024) | 0 | 1 |
  | None | 28 | 2 | 0 | 0 |

  This sensitivity test was run with the 1 m³/s thresholds applied at n = 0.046 (0.68 m³/s at the median n). It therefore covers 30 classifiable events: the 28 above plus 18 February and 18 December 2024, which are non-discernible at 5 and 10 NTU. At the adopted 5 NTU the 28 events give the counts of Table 4.

  5 NTU is about twice base-flow turbidity, so smaller changes are hard to tell from sensor noise and fouling drift.
- **Small events.** Table 5 events 3 and 4 (14–16 and 21–23 February 2024) are clockwise. The non-discernible example in Figure 3C of the article is 5 March 2024 (turbidity range 2.2 NTU).
- **No event is anticlockwise.** The 12 October 2024 event (6.5 t) has an anticlockwise loop, but it reads 2.5× the downstream sonde, against at most 1.4× in classified storms, and falls just before the fouling that starts on 21 October, so it is not classified.

### The largest events (≥ 10 t; together 97% of event load)

| Date | Peak Q (m³/s, median n) | Class | Load, t (median) | Table 5 event |
|---|---|---|---|---|
| 8 Dec 2024 | 62 | Clockwise | 850 | – |
| 9 Apr 2024 | 53 | Clockwise | 350 | – |
| 17 Oct 2024 | 47 | Not classified: plateau not seen downstream (removed) | 330 | – |
| 9 Oct 2024 | 51 | Clockwise | 300 | – |
| 3–4 Apr 2024 | 40 | Not classified: modelled discharge, no turbidity | 220 | – |
| 5 Apr 2024 | 25 | Not classified: modelled discharge; post-gap readings removed | 99 | – |
| 22 Jan 2024 | 22 | Not classified: modelled discharge | 74 | – |
| 23 May 2024 | 16 | Clockwise | 66 | – |
| 30 Jan 2024 | 15 | Not classified: modelled discharge | 61 | – |
| 10 Feb 2024 | 12 | Clockwise | 42 | 1 |
| 24 Nov 2024 | 24 | Clockwise | 42 | – |
| 27 Mar 2024 | 12 | Not classified: modelled discharge, no turbidity | 26 | – |
| 20 Oct 2024 | 9 | Not classified: turbidity not seen downstream | 21 | – |
| 26 May 2024 | 8 | Not classified: modelled discharge, no turbidity | 19 | – |
| 23 Aug 2024 | 12 | Clockwise | 17 | 9 |
| 2 Dec 2024 | 7 | Clockwise | 17 | 10 |
| 10 Mar 2024 | 8 | Clockwise | 16 | 6 |
| 27 Jan 2025 | 6 | Clockwise | 15 | – |

Four smaller events also exceed 10 t: 24 Jan, 30 May and 2 Apr 2024 (modelled discharge), and 11 Feb 2024 (Table 5 event 2).

### Table 5 of the article (`table5_events.csv`)

| Event | Dates | Qmin–Qmax (m³/s, median n) | HImid | Class | Load, t (5th–95th) |
|---|---|---|---|---|---|
| 1 | 9 Feb 08:30 – 11 Feb 06:00 2024 | 1.3–12.2 | 2.21 | Clockwise | 42 (34–55) |
| 2 | 11 Feb 07:00 – 23:00 2024 | 5.0–8.4 | 1.07 | Clockwise | 12 (9.5–15) |
| 3 | 14 Feb 13:00 – 16 Feb 12:30 2024 | 2.1–4.4 | 0.24 | Clockwise | 4.4 (3.5–5.8) |
| 4 | 21 Feb 09:00 – 23 Feb 06:00 2024 | 1.2–2.6 | 0.22 | Clockwise | 2.1 (1.7–2.7) |
| 5 | 1 Mar 23:00 – 3 Mar 17:00 2024 | 1.0–5.3 | 2.45 | Clockwise | 7.0 (5.6–9.1) |
| 6 | 10 Mar 09:30 – 11 Mar 07:30 2024 | 1.3–8.3 | 3.31 | Clockwise | 16 (12–20) |
| 7 | 9 Jul 15:00 – 11 Jul 04:30 2024 | 0.2–1.3 | 1.71 | Clockwise | 1.0 (0.82–1.3) |
| 8 | 14 Jul 00:00 – 23:00 2024 | 0.4–3.7 | 0.90 | Clockwise | 3.5 (2.8–4.6) |
| 9 | 23 Aug 11:00 – 19:30 2024 | 0.6–11.8 | 5.86 | Clockwise | 17 (14–22) |
| 10 | 1 Dec 12:00 – 3 Dec 12:30 2024 | 1.1–7.4 | 0.90 | Clockwise | 17 (13–21) |
| 11 | 4 Dec 21:00 – 6 Dec 04:30 2024 | 2.2–6.4 | 0.21 | Clockwise | 7.0 (5.5–9.0) |
| 12 | 20 Feb 11:30 – 21 Feb 02:30 2025 | 0.3–4.5 | 1.00 | Not classified (rise in a stage gap) | 3.3 (2.6–4.2) |

- Table 5 lists the selected storms that pass the event rules, numbered 1–12 in date order (column `Table5Event`). `RuleBasedEvent` gives the matching event in `events_rule_based.csv`, whose column `SelectedStorm` gives the storm number used in `p05_load_bootstrap.m`.
- Dates, discharges, indices and loads are those of the rule-based event. Discharges are at the median n; HImid does not depend on n. `table5_events.csv` also gives Qmid, the turbidity on the rising and falling limbs at Qmid (T_RL, T_FL) and HImean.
- Loads over whole-day windows for all 14 selected storms are in `load_bootstrap_events.csv` (`Load_bootstrap.md`).

## 5. Caveats

- **One sonde, upstream of the channelised reach.** Hysteresis here describes sediment supply to the reach.
- **The 3–5 April 2024 storms** are as large as any measured storm, but can't be classified.
- **The two January 2025 storms** fall in unfilled stage gaps outside the deployment.
- **Small low-flow events** are under-detected (section 2).
- **2025 events** depend on the unresolved question of stage drift in spring 2025.
- **The October 2024 events** sit in a period of sensor disturbance.
