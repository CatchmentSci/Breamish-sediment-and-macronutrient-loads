# Uncertainty of the UKCEH N and P methods

This note gives typical uncertainties, from published sources, for the laboratory methods UKCEH used on the TIMS sediment (Olszewska et al., 2025). It also gives the values carried into the load uncertainty in `p05_load_bootstrap.m` (`precisionN`, `precisionP`, `biasN`).

**Methods (from the UKCEH report)**
- **Total N:** dried and ball-milled sediment, about 15 mg, ThermoFisher FlashSmart elemental analyser (modified Dumas combustion, GC, TCD).
- **Total P:** 0.36 g sediment in an H₂SO₄/H₂O₂/Se/Li₂SO₄ block digest (400 °C, 2 h), then molybdenum blue on a SEAL AQ2. Run with matrix-matched standards, control standards every 10 samples, and blanks and reference samples in each batch.
- **Secondary:** KCl-extractable NO₃⁻ and NH₄⁺; Psenner/Hupfer sequential P fractionation.

**How sources are marked:** ✔ marks numbers checked directly against the source text. Unmarked numbers were taken from the source without a second check; flags note where they were estimated from a chart or read from a scanned table.

## 1. Total N (Dumas combustion)

| Value | What it is | Matrix / level | Source |
|---|---|---|---|
| RSD 4.6% within-lab, 14.1% between-lab | Repeatability and reproducibility (ISO 5725-2, 11–12 labs) | Soil, 1.46 mg N/g (0.15%) | ISO 13878:1998, Annex A, Table A.1 ✔ |
| RSD 3.6% / 16.2% | as above | Soil, 2.05 mg/g | ISO 13878, Table A.1 (row partly garbled in the extract; consistent with sr 0.073, sR 0.333) |
| RSD 3.0% / 8.8% | as above | Soil, 11.2 mg/g | ISO 13878, Table A.1 ✔ |
| Duplicates may differ by 10% relative (≤2.0 mg/g) or 5% (>2.0 mg/g) | Acceptance limit | Soil | ISO 13878, clause 9, Table 1 ✔ |
| No significant difference from Kjeldahl (ISO 11261) | Method bias | Same trials | ISO 13878, Annex A ✔ |
| RSD 8%, 4%, 2% | Repeatability, 6 replicates | Soils, 0.25–0.46% N | CEN/TF Horizontal draft EN 16168 (2005) |
| RSD 9% unmilled vs 3% milled (<250 µm) | Effect of grinding | Soil, 0.32% N | Same draft |
| RSD 1.25–2.2% | Triplicates on a FlashSmart | Soil reference materials, 0.07–0.36% N | Thermo Fisher application note AN42264 |
| About 2–3% SD; reference material about +3% from consensus | Long-term QC, UKCEH Lancaster | Soils, 0.30–0.65% N | Emmett et al. (2010), Countryside Survey Soils Report, Fig. 4.1 (**estimated from chart lines**) |

**Typical for one determination at 0.16–0.53% N:**
- **Precision: about 5% (1 SD).** ISO 13878 gives 4.6% near 0.15% N, and the duplicate tolerance doubles below 0.2% N. The February sample (0.16%) is at that low end.
- **Bias: about 3%, systematic.** It applies to all five samples in the same direction.
- **Subsampling:** for 15 mg of ball-milled material this is already inside the repeatability figures, so it isn't added again.

## 2. Total P (H₂SO₄/H₂O₂ digest, molybdenum blue)

| Value | What it is | Matrix / level | Source |
|---|---|---|---|
| 0.068 vs 0.066% P, not significantly different | Bias against an HNO₃–HClO₄–H₂SO₄ digest | 103 UK soils | Grimshaw (1987), ITE Symposium 18, pp. 92–95. This is the ITE/UKCEH method. |
| RSD about 2.5–7% at 440–630 mg/kg | Replicate precision (n = 10), digest plus colorimetry | Soils | Grimshaw (1987), Table 2 (RSD calculated from SEs) |
| 103% recovery of fluorapatite; monazite not fully recovered | Mineral recovery | Minerals | Grimshaw (1987), Table 4 |
| 87% (92.8% with an extra step) | Recovery of an H₂SO₄ digest | Australian soils | Webb and Adeloju (2013), *Microchem. J.* 111:47–52 (abstract only) |
| CVr 2.9%, CVR 7.5% | Within- and between-lab, photometric P at 880 nm | Sewage sludge | Sichler et al. (2022), *Environ. Sci. Eur.* 34:99 |

**Typical for one determination at about 1,000 mg/kg:**
- **Precision: about 4% (1 SD).**
- **Recovery bias: one-sided, 0 to −10% against true total P.** Apatite, the dominant fraction here, is fully recovered; P in some silicate and rare-earth phosphate minerals is not. This is systematic.
- **Operational definition:** TP can be treated as operationally defined (digestible P), in which case the recovery bias is not an error. The loads take this view (section 5).

## 3. Secondary methods

| Value | What it is | Source |
|---|---|---|
| Between-lab CV: NO₃⁻ 5–8%, NH₄⁺ 7–14% | KCl extraction (ISO 14256-2), proficiency test | Mazzoni et al. (2026), *Appl. Sci.* 16:7384 |
| Between-batch CV: NO₃⁻ 9–15%, NH₄⁺ 12% | UKCEH Bangor, Countryside Survey | Emmett et al. (2010), section 5.2.3 |
| Not found | Precision of the Psenner/Hupfer fractionation | — |

**Larger than any of these for the KCl species:** the small, wet subsamples (UKCEH's own caveat) and storage effects. Analytical precision is not the limiting factor.

## 4. Sampling representativeness of the TIMS (not analytical)

Russell et al. (2000, IAHS Publ. 263:119–127) compared TIMS sediment with concentration-weighted manual samples over three deployments.
- **Laboratory precision (95% CI from 10 replicates):** TP ±5.49%, TN ±5.30% ✔.
- **TP:** sampler differences of about −4% to +1%, none larger than lab precision.
- **TN:** differences of about −12% to +7%, all larger than lab precision.
- The deviations were read from a scanned table, so treat them as approximate.

This suggests about 10% for TN and about 4% for TP in a typical setting. The mid-reach sampler here is sand-dominated (median 112 µm), and Russell's comparison doesn't capture that grain-size bias. It is discussed qualitatively in the article.

## 5. Values used in the load uncertainty

| | Total N | Total P |
|---|---|---|
| Analytical precision, independent per sample (1 SD) | 5% | 4% |
| Method bias, shared by all samples | ±3% (1 SD, symmetric) | not applied: total P is taken as reported by the digest |
| TIMS representativeness, independent per sample (not included) | about 10% | about 4% |
| **Combined, analytical only** | **about 6%** | **4%** |

**Analytical error only is included.** The precision and bias values above are in `p05_load_bootstrap.m` (`precisionN`, `precisionP`, `biasN`): precision is drawn independently for each sample, and the N bias is shared by all samples. TIMS representativeness is not included.

**Total P is taken as reported by the digest (operationally defined), with no recovery correction.** The method fully recovers apatite, the dominant fraction, and shows no significant bias against a stronger digest (Grimshaw, 1987). P held in some silicate and phosphate minerals may be under-recovered (0 to −10% against true total P), so total P loads may be slightly underestimated; this is a limitation of the method, not part of the propagated uncertainty.

**Effect on the loads: small.**
- The sediment load uncertainty is dominated by Manning's n, the turbidity QC and modelled gap discharge, and the calibration slope (`Load_bootstrap.md`).
- A 4–5% independent error per sample is small next to that, and a shared 3% bias moves the N loads by about 3%.
- Even 10% for TIMS representativeness would be minor next to the sediment load uncertainty.
- Final loads (`Load_bootstrap.md`): total N 5.3 t (5th–95th percentile 4.1–7.1 t) over the TIMS deployment; total P 1.9 t (1.5–2.6 t) over 19 March – 22 October 2024.

**Limitation.** All values above are literature proxies. UKCEH Lancaster's own QC-chart standard deviations for their reference samples and control standards, and the measurement-uncertainty budget for these accredited methods, were not available.

## References
- Emmett, B.A. et al. (2010) *Countryside Survey: Soils Report from 2007.* Technical Report No. 9/07, CEH Lancaster. https://nora.nerc.ac.uk/id/eprint/9354/
- Grimshaw, H.M. (1987) The determination of total phosphorus in soils by acid digestion. In: Rowland, A.P. (ed.) *Chemical Analysis in Environmental Research.* ITE Symposium 18, 92–95. https://nora.nerc.ac.uk/id/eprint/5224/
- ISO 13878:1998 *Soil quality — Determination of total nitrogen content by dry combustion ("elemental analysis").*
- Mazzoni, et al. (2026) *Applied Sciences* 16:7384. https://doi.org/10.3390/app16157384
- Russell, M.A., Walling, D.E. and Hodgkinson, R.A. (2000) Appraisal of a simple sampling device for collecting time-integrated fluvial suspended sediment samples. *IAHS Publ.* 263, 119–127. https://iahs.info/uploads/dms/11652.119-127-263-Russell.pdf ✔
- Sichler, T.C. et al. (2022) *Environmental Sciences Europe* 34:99. https://doi.org/10.1186/s12302-022-00677-1
- Thermo Fisher Scientific, Application Note AN42264 (FlashSmart N/C/S in agronomy samples).
- Webb, B. and Adeloju, S.B. (2013) *Microchemical Journal* 111, 47–52. https://doi.org/10.1016/j.microc.2013.02.001
