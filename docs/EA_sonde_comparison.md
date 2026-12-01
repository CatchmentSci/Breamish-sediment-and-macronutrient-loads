# EA water-quality sondes at Harehope: comparison note

This note checks the sonde turbidity record and its quality control (`p02_turbidity_qc.m`, `Turbidity_QC.md`) against the Environment Agency's water-quality stations. The downstream sonde (E01530A) is also part of the method:
- it adjudicates the Suspect turbidity windows and the first 6 h after each turbidity gap of a day or more (`turbidityQC.m`): a window whose median is more than twice the downstream median is removed;
- it checks each event before classification (`p06_event_analysis.m`): an event whose turbidity, summed over the event, is more than twice that at the downstream sonde is not classified;
- it screens the site calibration pairs (`p03_site_calibration.m`): pairs reading outside 0.25–3 times the downstream sonde are excluded.

Data are from the EA Hydrology API, as downloaded on 31 October 2026. All EA values are labelled "Unchecked". The turbidity records are in `data/ea/`:
- `EA_E02569A_TillUS_Harehope_turbidity_2022-2025.csv`
- `EA_E01530A_Till_Harehope_downstream_turbidity_2022-2025.csv`

## The stations

| EA station | Location | Record | Parameters (15-min telemetry, ~30-min in practice) |
|---|---|---|---|
| E02569A, "TILL_US HAREHOPE" | NU 07624 20415, about 500 m from TIMS site 3 | from 9 May 2022 | turbidity, nitrate, ammonium, conductivity, dissolved oxygen, pH, temperature |
| E01530A, "TILL_HAREHOPE" | NU 02699 22302, about 5 km downstream | from 27 Jan 2022 | as above |

## 1. E02569A is the sonde used in this study

- **Same readings.** 90% of readings match `US_QC_data` exactly (99–100% in 2022–23). The EA timestamps are about a minute later, so `US_QC_data` is the EA telemetry rounded to :00/:30.
- **Differences from 2024 onwards:**
  - from 14 March 2025 the timestamps of `US_QC_data` are offset by 30 min (below);
  - at 72% of the half-hours `US_QC_data` interpolates (hourly logging, August 2024 – March 2025), the EA copy holds a value, usually differing slightly (median 0.12 NTU).
  - Whether `US_QC_data` comes from a logger download or from telemetry is not known.
- **Censored readings.** The EA copy has values for all 153 readings deleted at above 2,000 NTU before QC. Their median is 4,546 NTU, and 97% exceed 2,000. That is beyond the EXO sensor's 0–4,000 FNU range, which supports treating them as artefacts and infilling them.
- **Telemetry readings missing from `US_QC_data`.** Example: the rising limb of the 9 October 2024 storm (8 October, 19:30–20:30 UTC).
  - The EA copy has 124 and 178 NTU, plus one artefact of 8,742 NTU. `US_QC_data` has these readings as missing.
  - At 21:30 `US_QC_data` has 363 NTU. That is an interpolation between a 582 NTU spike and 144 NTU; the EA reading is 167.
  - The event analysis bridges gaps of up to 3 h by interpolation, which matches the telemetry here.
- **Check against the published record (1 December 2026).** The full public record of measure E02569A-turb-i-subdaily-ntu (65,492 readings, May 2022 – December 2025) was downloaded from the Hydrology API.
  - The copy in `data/ea/` is identical to it: all 59,652 readings, same timestamps and values.
  - `US_QC_data`, May 2022 – January 2024: every non-interpolated reading equals a published reading, apart from about 120 (1%). The rest are midpoints between hourly readings.
  - `US_QC_data`, 10 January 2024 – 13 March 2025: of 17,555 readings, 13,716 equal the published reading at the same half-hour and 3,793 are midpoints between hourly readings; 46 (0.3%) differ.
  - **30-min offset from 14 March 2025**, when hourly logging ended. From then until the end of the record (31 May 2025), the value in `US_QC_data` at time t is the published reading at t + 30 min: with that offset, 3,038 of 3,103 readings match exactly or are interpolated midpoints. The stage in `US_QC_data` presumably shares this time base, so stage and turbidity stay aligned with each other. No storm event (the last is on 20 February 2025) or calibration pair used in the fit falls in this period; only the comparison with the downstream sonde, lagged 1 h, is affected, by 30 min.
  - The 149 readings deleted above 2,000 NTU in the TIMS deployment are all in the published record: median 5,885 NTU, maximum 18,446 NTU; 145 exceed 2,000.
- **Stage gap of 27 March – 5 April 2024.** The EA copy has 57 upstream turbidity readings in this window that are not in `US_QC_data`. They are not used.

## 2. E01530A, downstream, independently corroborates the QC

The downstream sonde is lagged 1 h and matched to the nearest reading. In Good periods, upstream/downstream turbidity is 0.79 (interquartile range 0.53–1.00; r = 0.80 for log values). Over every classified storm outside October 2024 it is at most 1.40.

| QC window (`results/diagnostics/qc_windows.csv`) | Upstream median (NTU) | Downstream median (NTU) | Ratio up / down |
|---|---|---|---|
| Fouling, 10–29 Apr 2024 | 142 | 9.4 | 13 |
| Fouling, 2–9 Sep 2024 | 210 | 5.8 | 33 |
| Fouling, 13–19 Sep 2024 | 47 | 3.4 | 13 |
| Fouling, 21–27 Oct 2024 | 953 | 5.9 | 165 |
| Fouling, 19–20 Mar 2025 | 54 | 1.9 | 23 |
| Low-reading malfunctions, Jul–Aug 2024 (7 windows) | 0.0–0.2 | 3.2–6.4 | 0.01–0.04 |
| Suspect, sustained, 13–16 Oct 2024 | 18.5 | 7.6 | 2.5 |
| Suspect, storm plateau, 16 Oct 2024 | 420 | 62 | 6.6 |
| Suspect, storm plateau, 22 Sep 2024 | 99 | 2.7 | 39 |
| Suspect, storm plateaus, 25 Sep and 2 Oct 2024 | 25–44 | 3.3–4.4 | 7–10 |

The ratios in this table are from a separate comparison; the ratios used by the QC test are in the `UpDownRatio` column of `qc_windows.csv` (for example 2.46 for 13–16 October and 36.8 for 22 September) and differ slightly.

- **Every removed window is confirmed by a second instrument.** The downstream sonde shows normal turbidity throughout, so the upstream readings were not real river conditions.
- **The Suspect windows are all elevated relative to downstream.** All five in the TIMS deployment read more than twice the downstream sonde and are removed by the QC.
- **After data gaps.** On 5 April 2024 the upstream sonde returned from its 27 March – 5 April gap reading 665–800 NTU at a constant 1.75 m stage, while the downstream sonde read 50–58 NTU (window median 4.4 times downstream). These readings are removed. Of the other 12 post-gap windows, only one (7 September 2024, inside the September fouling) fails the test.
- **The 27 March – 5 April 2024 gap.** The downstream sonde recorded throughout, peaking at 267 NTU in the 4 April storm. Upstream turbidity in this gap is infilled from the stage–turbidity rating at modelled stage (`Turbidity_QC.md`).

## 3. Nitrate and ammonium

- **Nitrate** is zero for every reading in the TIMS period at both stations. There is no usable dissolved-nitrate record.
- **Ammonium** is steady at 0.1–0.3 mg/L (upstream median 0.20, downstream 0.12), with gaps in March–April 2024 upstream. This is typical of an ion-selective probe without validation. It is not used.

## Limitations

- No EA maintenance, cleaning or calibration logs for either sonde were available. They would date the fouling and cleaning events directly.
- No suspended-solids or turbidity calibration is available for either EA sonde.

## Reproducing the comparison

The comparison table in section 2 is not part of the processing scripts. It can be reproduced from `US_QC_data`, `results/intermediate/turbidity_qc.mat`, `results/diagnostics/qc_windows.csv` and the two files in `data/ea/`. The downstream test itself is in `turbidityQC.m`, `p02_turbidity_qc.m`, `p03_site_calibration.m` and `p06_event_analysis.m`.
