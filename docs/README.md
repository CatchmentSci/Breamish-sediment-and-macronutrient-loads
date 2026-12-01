# Analysis notes

Method notes and checks behind each processing step. Each note names the script it describes and the outputs it uses.

| Note | Covers | Steps |
| --- | --- | --- |
| `Turbidity_QC.md` | Turbidity quality control: tests, evidence, results | p02 |
| `EA_sonde_comparison.md` | EA telemetry and the downstream sonde: the project sonde record is EA station E02569A; the downstream sonde corroborates the QC | p02, p03 |
| `EA_suspended_solids.md` | EA suspended-solids samples and the adopted site turbidity–SSC calibration | p03 |
| `Turbidity_SSC_calibration.md` | Published calibrations of the EXO turbidity sensor, kept as a sensitivity test | p04 |
| `Discharge_uncertainty.md` | Manning's n by Cowan's method, and where each value comes from | p08 |
| `Gauge_comparison.md` | Check against the Weetwood Bridge gauge; filling stage gaps from four EA gauges; 2024 flow context | p01, p09 |
| `Load_bootstrap.md` | Monte Carlo uncertainty: design, sources and results | p05 |
| `Lab_method_uncertainty.md` | Analytical uncertainty of the UKCEH N and P methods | p05 |
| `Event_analysis.md` | Rule-based storm events and hysteresis classes; Tables 4 and 5 of the article | p06 |
| `Long_term_loads.md` | Independent check against 25 years of EA samples; 2000–2024 context; annual yields | p10 |
| `UK_yield_context.md` | Breamish sediment, particulate N and particulate P yields against published UK values | p10 |
| `UK_yield_literature.md` | The sourced literature compilation behind `UK_yield_context.md` | – |

Some notes also report intermediate or sensitivity results (for example with the published EXO calibrations, or with measured stage only). These are labelled where they appear. The final values are those in `results/tables`.
