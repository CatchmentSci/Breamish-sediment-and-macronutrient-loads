# Data

Inputs read by the processing steps in `code/processing`. All times are UTC unless stated.

| Folder | Contents | Source | Used by |
| --- | --- | --- | --- |
| `sonde/` | Upstream sonde record (stage, turbidity); surveyed cross-section | Environment Agency (sonde, station E02569A); project survey (cross-section) | p01–p11 |
| `tims/` | Laboratory analyses of the time-integrated sediment samples | UKCEH | p05, p07 |
| `ea/` | River flow, turbidity telemetry and suspended-solids samples | Environment Agency | p01–p03, p06, p09, p10 |

## `sonde/`

**`US_QC_data.zip`**
- Contains `US_QC_data.mat`: a table `US_QC_data` with `Time` (MATLAB datenum), `Level` (m above the sensor datum) and `Turbidity` (FNU).
- Coverage: 30-min readings, 25 May 2022 – 31 May 2025.
- Instrument: YSI EXO sonde upstream of the restoration reach, River Breamish at Harehope, Northumberland.
- Source: Environment Agency. The sonde is EA water-quality telemetry station E02569A "TILL_US HAREHOPE" (NGR NU 07624 20415), beside the EA water-quality sampling point NE-41000098 "Breamish at Harehope Hall", where the suspended-solids samples in `ea/` are taken. The stage and turbidity record was supplied by the EA.
- Published copy: the turbidity is published by the EA under the Open Government Licence through the Hydrology API, measure [E02569A-turb-i-subdaily-ntu](https://environment.data.gov.uk/hydrology/id/measures/E02569A-turb-i-subdaily-ntu). A copy is in `ea/`. The stage record is not published there; nor are stage or turbidity held at sampling point NE-41000098, which has discrete samples only.
- Consistency with the published turbidity (checked on 1 December 2026; `docs/EA_sonde_comparison.md`):
  - Where the sonde logged at 30 min, the values are the EA telemetry readings, with timestamps rounded to the half-hour.
  - Where it logged hourly (May 2022 – March 2023; August 2024 – March 2025), the half-hour values in `US_QC_data` are interpolated between the hourly readings.
  - From 14 March 2025 the timestamps in `US_QC_data` are 30 min earlier than the EA's. No storm event or calibration sample used in the analysis falls in this period.
  - Readings above 2,000 NTU were deleted from `US_QC_data` before delivery. The EA record holds them, mostly beyond the sensor's 4,000 FNU range; the quality control infills them (`Turbidity_QC.md`).
- No stage is recorded before 31 January 2024.
- The steps unzip it to `tempdir` on first use.

**`area_rating.xlsx`**
- Surveyed and LiDAR cross-section at the sonde: sheet `area_rating`, columns J:K (chainage, elevation in m), rows 2–129.
- `code/common/channelRating.m` ties it to the sensor datum and builds the Manning rating.

## `tims/`

**`Harehope_Sediment_Monitoring_2024_raw data.xlsx`**
- UKCEH analyses of the time-integrated mass-flux sampler (TIMS) samples, 10 January – 22 October 2024 (Olszewska et al., 2025).
- Sheet `Raw Data - C, N, P, metals`: total C, N and P.
- Sheet `Raw data - P and N compounds`: KCl-extractable N and sequential P fractions.
- The mid-reach sampler (site 2) is used.

## `ea/`

Downloaded on 31 October 2026 from the Environment Agency, under the [Open Government Licence v3.0](https://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/).

**Sources**
- Flow and turbidity: [Hydrology API](https://environment.data.gov.uk/hydrology/doc/reference).
- Suspended solids: [Water Quality Archive API](https://environment.data.gov.uk/water-quality).

Telemetry quality flags are kept as supplied. The EA labels all the turbidity telemetry "Unchecked".

**Flow**

| File | Station | Hydrology API station id | Contents |
| --- | --- | --- | --- |
| `Weetwood_flow_15min_2023-2025.csv` | River Till at Weetwood Bridge (021035) | `205a2b96-d9cb-4e0a-9b45-32b2fbf6192c` | 15-min flow (m³/s), Oct 2023 – Jun 2025 |
| `Weetwood_flow_daily_1999-2025.csv` | as above | as above | Daily mean flow, Jun 1999 – Sep 2025 |
| `UswayBurn_Shillmoor_flow_15min_2023-2025.csv` | Usway Burn at Shillmoor | `12ebc12e-43be-4599-ac5b-57c6d357cc47` | 15-min flow, Oct 2023 – Jun 2025 |
| `WoolerWater_Wooler_flow_15min_2023-2025.csv` | Wooler Water at Wooler | `e3a215cc-bf59-44e6-9c07-90122efea9e5` | 15-min flow, Oct 2023 – Jun 2025 |
| `Coquet_Rothbury_flow_15min_2023-2025.csv` | River Coquet at Rothbury | `13d2950b-9382-4c47-a378-875a2e2f10de` | 15-min flow, Oct 2023 – Jun 2025 |
| `donor_flow_15min_2000-2023.zip` | The four gauges above | as above | 15-min flow, Jan 2000 – Sep 2023, one CSV per gauge. Rebuild with `code/download/download_donor_flow.py`. |

Flow columns: `DateTime_UTC`, `Flow_m3s`, `Quality`, `Completeness`. Readings with quality `Missing` are treated as gaps.

**Turbidity**

| File | Station | Contents |
| --- | --- | --- |
| `EA_E02569A_TillUS_Harehope_turbidity_2022-2025.csv` | E02569A "TILL_US HAREHOPE": the project sonde, as relayed by EA telemetry | Turbidity (NTU), May 2022 – Oct 2025 |
| `EA_E01530A_Till_Harehope_downstream_turbidity_2022-2025.csv` | E01530A "TILL_HAREHOPE", about 5 km downstream (NU 02699 22302) | Turbidity (NTU), Jan 2022 – Oct 2025 |

The downstream sonde is used to screen the site calibration samples for fouling.

**Suspended solids**

`EA_WQA_NE-41000098_Breamish_HarehopeHall_suspended_solids.csv`
- Weekly-to-monthly samples at sampling point NE-41000098 "Breamish at Harehope Hall", at the sonde.
- Determinand 0135: suspended solids at 105 °C, mg/L.
- 982 samples, January 2000 – October 2026.
- `Result_raw` keeps "<" for values below the limit of detection.
- Sample times are local clock time.

## Data availability and permissions

**EA data:** the files in `ea/` may be redistributed under the Open Government Licence.

**Sonde record:** supplied by the Environment Agency. Its turbidity is published by the EA under the Open Government Licence (above). The stage record is not published; the EA's agreement to redistribute it is needed before this repository is made public.

**Cross-section and UKCEH data:** the cross-section (`sonde/area_rating.xlsx`) and the UKCEH laboratory data (`tims/`) belong to the project partners. Their permission is needed before this repository is made public. If any of these data are to be released separately, for example in a data archive, replace the files with a link and a DOI.
