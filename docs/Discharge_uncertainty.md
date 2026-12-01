# Discharge uncertainty from Manning's n

Discharge at the sonde comes from Manning's equation on the surveyed cross-section, with a slope of 0.0062. The single-value Cowan estimate is n = 0.046, which is used as the reference n (`nRef`) at which loads are computed and then rescaled by 0.046/n. This note looks at the uncertainty that comes from **Manning's n alone**. The cross-section, slope, stage record, turbidity and turbidity–SSC calibration are all held as they are.

**Files:**
- `p08_discharge_uncertainty.m` runs the analysis.
- `channelRating.m` accepts any n, as a constant or as a function of the hydraulic radius.
- `manningN.m` generates the adopted n draws for the load bootstrap.
- Outputs: `results/diagnostics/discharge_n_scenarios.csv`, `results/diagnostics/manning_n_samples.csv` and `results/figures/Discharge_n_uncertainty.png`.

The load bootstrap uses Version B (section 2): the Cowan classes of the single estimate plus the adjacent class where the description is borderline. That gives n = 0.053–0.083 (5th–95th percentile), median 0.068, with draws from `manningN.m`. This is the n used in the article. Version A is shown for comparison.

## Summary

- **The single-value Cowan estimate, n = 0.046, is the lowest value its own Cowan classification allows.** Every component sits at the bottom of the published range for its class.
- **Sampling within those classes moves n upwards.** Taking each component across its published range gives a median of **0.061** (5th–95th percentile 0.053–0.068). Discharge, and every sediment, N and P load, is then **24% lower** than at n = 0.046 at the median, and 13–32% lower across the percentile range.
- **Allowing adjacent classes widens this.** Where the description is borderline (gravel or cobble bed, for example), the range becomes 0.053–0.083 (median 0.068). That makes loads 13–45% lower (median 32% lower).
- **n is unlikely to be much lower than 0.046.** Only the broader classification allows it at all (minimum 0.036, 5th percentile 0.053). So the uncertainty is lopsided: discharge at n = 0.046 is more likely too high than too low.
- **What doesn't change.** With a constant n, every discharge scales by 0.046/n. Concentrations, the timing of flow, the hysteresis indices (HImid) and the event classification are all unchanged.

## 1. How n = 0.046 was derived

The single estimate uses Cowan's (1956) method, n = (nb + n1 + n2 + n3 + n4) m, with each component chosen from a field description of the channel. The table below compares those component values with the published ranges for the same classes, from Arcement and Schneider (1989, USGS Water-Supply Paper 2339, tables 1 and 2).

| Component | Channel description | Class | Value used | Published range for that class |
|---|---|---|---|---|
| nb, base | gravel bed, straight channel | gravel (2–64 mm) | 0.028 | 0.028–0.035 |
| n1, irregularity | severe irregular surfaces, eroded banks | severe | 0.011 | 0.011–0.020 |
| n2, cross-section variation | channelised, gradual changes | gradual | 0.000 | 0.000 |
| n3, obstructions | some woody debris and boulders | minor | 0.005 | 0.005–0.015 |
| n4, vegetation | little live vegetation, some algae | small | 0.002 | 0.002–0.010 (about 0.005 at most in wide channels without vegetation on the bed) |
| m, meandering | channelised, no meandering | minor | 1.00 | 1.00 |
| **n** | | | **0.046** | **0.046–0.075** |

**Two relevant notes from Arcement and Schneider:**
- The Benson and Dalrymple base values already represent near-average conditions, so adjustments added to them "should be reduced slightly". That gives some support to choosing low adjustments.
- n decreases as depth increases. n is treated here as constant with stage, because a depth-dependent n (for example the Limerinos equation) needs the bed grain size d84, which hasn't been measured at the site. A pebble count of about 100 randomly selected particles (the method WSP 2339 specifies) would allow it.

**For comparison:** Barnes (1967), as cited by Arcement and Schneider, catalogued *verified* n values for stable natural channels of 0.024–0.075.

## 2. Monte Carlo of n

Each component is drawn uniformly from its class range (100,000 draws). Version A uses only the classes of the single estimate. Version B also allows the neighbouring class where the description is borderline.

| | Version A: assigned classes | Version B: including adjacent classes |
|---|---|---|
| Base (nb) | gravel, 0.028–0.035 | gravel or cobble, 0.028–0.050 |
| Irregularity (n1) | severe, 0.011–0.020 | moderate or severe, 0.006–0.020 |
| Cross-section (n2) | gradual, 0 | gradual or occasional, 0–0.005 |
| Obstructions (n3) | minor, 0.005–0.015 | negligible or minor, 0–0.015 |
| Vegetation (n4) | small (wide channel), 0.002–0.005 | small, 0.002–0.010 |
| **n: minimum** | 0.046 | 0.036 |
| **n: 5th / 50th / 95th percentile** | **0.053 / 0.061 / 0.068** | **0.053 / 0.068 / 0.083** |
| **n: maximum** | 0.075 | 0.100 |
| **Discharge and load factor (0.046/n) at those percentiles** | **0.87 / 0.76 / 0.68** | **0.87 / 0.68 / 0.55** |

Both distributions are in `results/diagnostics/manning_n_samples.csv` (10,000 samples each), shown on the left of `Discharge_n_uncertainty.png`.

## 3. Effect on discharge and loads

The loads below show the effect of n only. They use the site calibration (SSC = 1.12 × turbidity) applied to the quality-controlled turbidity record, with removed and missing readings infilled from the stage–turbidity rating, and include the discharge modelled for the stage gaps. No other source of uncertainty is applied, so they are not the reported loads, which are in `Load_bootstrap.md`.

| Scenario | n | Q at 1 m (m³/s) | Q at 2 m (m³/s) | Q at 2.69 m, 9 Apr peak (m³/s) | Sediment, 19 Mar–4 Jun (t) | Sediment, 6 Aug–22 Oct (t) | Sediment, TIMS total (t) |
|---|---|---|---|---|---|---|---|
| Single estimate | 0.046 | 12.3 | 45.5 | 77.9 | 1,366 | 1,098 | 2,914 |
| A: 5th percentile | 0.053 | 10.7 | 39.5 | 67.5 | 1,183 | 952 | 2,525 |
| **A: median** | **0.061** | **9.4** | **34.6** | **59.2** | **1,038** | **835** | **2,216** |
| A: 95th percentile | 0.068 | 8.3 | 30.9 | 52.8 | 925 | 744 | 1,975 |
| A: maximum | 0.075 | 7.6 | 27.9 | 47.8 | 838 | 674 | 1,787 |
| B: 5th percentile | 0.053 | 10.7 | 39.5 | 67.6 | 1,186 | 954 | 2,530 |
| B: median | 0.068 | 8.3 | 30.8 | 52.7 | 924 | 743 | 1,972 |
| B: 95th percentile | 0.083 | 6.8 | 25.3 | 43.2 | 757 | 609 | 1,616 |

**N and P loads scale the same way**, by 0.046/n.

## 4. What is and isn't affected

- **Scaled by 0.046/n:**
  - all discharges, including the Qmin, Qmax and Qmid values in Table 5 of the article;
  - every sediment, N and P load;
  - specific sediment yield.
- **Unchanged with a constant n:**
  - HImid and the hysteresis classification, because Qmid scales with Qmin and Qmax and its timing doesn't change;
  - turbidity, concentrations and the turbidity QC;
  - the ranking of periods.
- **Event selection** depends on n only through the 1 m³/s thresholds, which are applied at the median n (`Event_analysis.md`).

## 5. Use in the load bootstrap

**Adopted for the bootstrap: Version B.**

| | n | Load factor (0.046/n) |
|---|---|---|
| 5th percentile | 0.053 | 0.87 |
| Median | 0.068 | 0.68 |
| 95th percentile | 0.083 | 0.55 |
| Range | 0.036–0.100 | 1.28–0.46 |

**How the bootstrap uses it.**
- Each bootstrap draw takes one n from `manningN(nDraws)` (seed `rng` first, for reproducibility) and multiplies that draw's loads by 0.046/n.
- This is exact for a constant n, because loads are computed at the reference n = 0.046 (`nRef`) and discharge is proportional to 1/n. The rating doesn't need recomputing.
- The draw is independent of the turbidity–SSC calibration draw and the QC draw. It is shared by every period and event within a replicate.
- `results/diagnostics/manning_n_samples.csv` holds 10,000 example draws (column `n_adopted_B`).

**Effect on the loads.** On the same basis as section 3, loads at the median of the adopted distribution are about 32% lower than at n = 0.046:

| | At n = 0.046 | At median n = 0.068 | Across 5th–95th percentile n |
|---|---|---|---|
| TIMS-period sediment | 2,900 t | about 1,970 t | 1,600–2,500 t |

Total N and total P scale by the same factors. The bootstrap combines this with the calibration, QC and gap-flow uncertainty, giving 2,100 t (1,600–2,900) for the TIMS period (`Load_bootstrap.md`).

## 6. Limits of this assessment

- **Only n is considered.** Slope (a single surveyed value), the cross-section (including the LIDAR extension and the datum tie) and stage also affect discharge. They are left out.
- **Single-section Manning is only indicative out of bank.** At the highest stages, flow spreads onto ground where roughness differs from the channel. A divided-channel calculation, or checking the rating against gauged flows, would constrain both n and the out-of-bank discharge far better than any choice of n from tables. The comparison with the Weetwood Bridge gauge (`Gauge_comparison.md`, section 1) is consistent with the Version B range.

## 7. Where each number comes from

Page numbers are the printed pages of Arcement and Schneider (1989), WSP 2339.

| Item | Value used | Source | Measured, published or assumed |
|---|---|---|---|
| Single-value n and its components | 0.046 = 0.028 + 0.011 + 0 + 0.005 + 0.002, m = 1 | Cowan values chosen from field descriptions of the channel (Table A1 of the article) | Field judgement |
| Base n for gravel (2–64 mm) | 0.028–0.035 | WSP 2339, Table 1, p. 4 (Benson and Dalrymple column) | Published |
| Base n for cobble (64–256 mm) | 0.030–0.050 | WSP 2339, Table 1, p. 4 | Published (used only in Version B) |
| n1, n2, n3, n4 and m class ranges | as in section 1 | WSP 2339, Table 2, p. 7 | Published |
| Vegetation cap of about 0.005 in wide channels | 0.005 | WSP 2339, p. 7–8 | Published |
| "Adjustments to Benson and Dalrymple base values should be reduced slightly" | (qualitative) | WSP 2339, p. 6 | Published |
| Verified n of 0.024–0.075 for stable channels | (comparison only) | Barnes (1967), as summarised in WSP 2339, p. 3 | Published |
| Uniform sampling within each class | | Analysis choice; the method gives class ranges, not distributions | Assumed |
| Which classes count as "adjacent" (Version B) | gravel or cobble; moderate or severe; and so on | Reading of the channel descriptions ("some ... boulders", "eroded banks") | Assumed |
| Slope | 0.0062 | Channel survey | Measured |
| Discharges and loads | | Computed by `channelRating.m`, `p04_sediment_loads.m` and `p08_discharge_uncertainty.m` | Computed |

## References

- Arcement, G.J. and Schneider, V.R. (1989) *Guide for selecting Manning's roughness coefficients for natural channels and flood plains.* USGS Water-Supply Paper 2339. https://pubs.usgs.gov/wsp/2339/report.pdf
- Barnes, H.H. (1967) *Roughness characteristics of natural channels.* USGS Water-Supply Paper 1849.
- Benson, M.A. and Dalrymple, T. (1967) General field and office procedures for indirect discharge measurements. *USGS Techniques of Water-Resources Investigations*, Book 3, Chapter A1.
- Cowan, W.L. (1956) Estimating hydraulic roughness coefficients. *Agricultural Engineering* 37(7), 473–475.
