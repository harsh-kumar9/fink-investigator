# A six-sector eclipse clock and a test of two dwarf-nova periods

**TESS measured 18 primary eclipses of CSS_J081641.0+102032 at a period of 6.980990 days.** With the measured eclipse width, this clock identified 27 deep dates in 27 orbits among 190 later ZTF dates. It agrees with the earlier two-eclipse solution from Gaia DR3. The second target, the known dwarf nova MGAB-V562, failed to repeat either of its two published candidate periods on later nights. [Binary timings](timing.json) · [ZTF transfer](transfer.json) · [Dwarf-nova measurements](dwarf.json)

## Why the brighter detections recur

ZTF18aaaxsnp lies 0.16″ from the known binary. Drake et al. reported a 6.980520-day period in 2014. Gaia subsequently measured 6.980991 ± 0.000050 days and modeled two eclipses. A blind search on the first two thirds of pre-anchor red dates selected 3.49030 days, close to half the orbit. Applying that shorter period to alerts alone misses a feature that matters for identifying the orbit. [Catalina measurements](https://doi.org/10.1088/0067-0049/213/1/9) · [Gaia eclipse models](https://doi.org/10.1051/0004-6361/202245330) · [Catalog positions and published fits](../catalog/README.md) · [Blind search](results.json)

![TESS shows a deep primary eclipse and a shallower secondary where ZTF missed the minimum. The timing errors of the old Catalina period grow across the four later TESS sectors.](eclipse.png)

In the top panel the line and band are the median and 10th–90th percentile of the TESS aperture flux in orbital phase bins. Each survey and band uses its own high-flux normalization. Among 152 red and 129 green validation measurements, ZTF sampled within 0.01 cycle of the primary center on nine red and six green dates. Neither band sampled that close to the secondary center. TESS caught both minima in **16 individual orbits**. The secondary was brighter in all 16 by 30.5–35.5% of the sector's high flux in the 3 × 3 aperture. The single central pixel gave the same ordering. This unequal pair resolves the half-period ambiguity. [Phase coverage by orbit](coverage.json)

### Primary timing and predictions

We measured the ingress and egress crossings at half the local eclipse depth, then took their midpoint on each usable orbit. The median width between these crossings is **13.13 hours**. The six TESS sectors span January 2019 to February 2023 and contain 24,334 good cadences. In all six, the brightest pixel of the out-of-eclipse minus in-eclipse image lies within 0.63 pixel of the target for both minima. A TESS pixel spans about 21″. Flux from nearby sources can dilute the observed depth. [TESSCut data service](https://mast.stsci.edu/tesscut/) · [Acquisition and observing windows](archives.json) · [Difference images and fits](eclipse.json)

For integer cycle number E, the all-sector primary time in barycentric dynamical days is **BJD_TDB = 2458005.25329 + 6.9809902 × E**. The residual RMS is 4.19 minutes. The 2.5th–97.5th percentiles from 2,499 valid whole-sector bootstrap draws are 6.980976–6.981090 days. This interval describes the selected six sectors. A single-pixel extraction gives 6.980996 days. Changing the 3 × 3 crossing level to 35% or 65% shifts the fitted period by less than 0.3 seconds. The additional correction using four trends from outer pixels substantially changed some eclipse depths and retained 16 primary timings with 31 minutes RMS. We use the registered local-background aperture for the ephemeris and report the trend correction as a sensitivity check. [Timing rules](timing-protocol.md) · [Individual measurements and sensitivity checks](timing.json)

The dashed line in the lower panel separates the six training eclipses in sectors 7 and 34 from 12 later eclipses in sectors 44, 45, 46 and 61. Each period used an epoch calibrated on the same six training events. The full six-sector fit is reserved for the separate transfer to ZTF.

| Clock | Median absolute error on 12 later TESS eclipses |
| --- | ---: |
| Catalina period | 81.63 min |
| First two TESS sectors | 8.86 min |
| Gaia DR3 period | 3.91 min |

The Gaia period already accounts for the primary timing. A linear correction to the older Catalina period suffices, so this comparison supplies no evidence of secular period change. [Published periods](../catalog/literature.json) · [Timing residuals](timing.json)

### Transfer to the ground-based survey

The absolute TESS epoch and period predicted the central 13.13-hour window on every clean ZTF date after the training cutoff of February 6, 2021. We defined a deep measurement as flux at or below 70% of its filter's training 85th percentile. There were **44 deep filter measurements on 27 distinct dates**, with zero missed events or false positives, unchanged at thresholds of 60% and 65%. Of these, nine red and eight green measurements followed the March 1, 2024 anchor. We approximated the conversion of ZTF heliocentric UTC dates to barycentric dynamical dates and repeated the calculation on the unconverted dates. The absolute TESS prediction uses no fitted offset from ZTF. The alternative period tests learned an epoch from early red deep nights. Even the recalibrated half-period model caught all 44 and gave just one false positive because of the missing secondary coverage. [Transfer definition and controls](timing-protocol.md) · [All counts and thresholds](transfer.json)

A second comparison used the full brightness profile. We learned each period's shape by interpolating 48 phase bins on early red data and fitted a green scale and offset on early green dates. After the March anchor the TESS period reduced squared error relative to the training mean by 97.2% in red and 97.4% in green. The Gaia period agreed to 0.01 percentage point. The Catalina period gave 90.2% and 91.7%, and its half-period gave 87.7% and 91.5%. These tests use 68 red and 54 green dates after the anchor. [Predictions by epoch and band](timing.json)

### Does the secondary arrive halfway through the orbit?

Seven secondary eclipses in four sectors had measured primary eclipses on both sides in the same sector. At half depth their median phase was 0.50070, or **7.05 minutes after the adjacent-primary midpoint**. Individual offsets ranged from −46 to +30 minutes. Resampling sectors gave a nominal 95% interval of +2.50 to +17.52 minutes for that extraction. At 35% and 65% depth the median delays were +18.73 and −3.12 minutes. The central pixel at half depth gave +2.81 minutes, with an interval of −2.68 to +12.91 minutes. The four-mode correction retained only four pairs and showed large scatter. The observed delay depends on the extraction and threshold. [Paired crossings and controls](secondary.json)

A separate two-Gaussian fit at the published Catalina period gave secondary phase separations of 0.5065 and 0.5077 in ZTF red and green. The corresponding within-survey TESS and ASAS-SN cycle-bootstrap ranges include 0.5, at 0.4973–0.5073 and 0.4990–0.5131. The photometry is consistent with the secondary occurring halfway through the orbit within the timing scatter. [Registered shape comparison](eclipse-protocol.md) · [Fits by band and sector](eclipse.json)

## The candidate periods of MGAB-V562

ZTF18abckrpd lies 0.16″ from MGAB-V562. Chen et al. listed the source as a suspected variable with tentative periods 24.0599 days in red and 0.9600 days in green. The daily sampling alias of 0.9600 day is 24 days. We fitted the candidate periods on 2018–2019 ZTF dates and kept all coefficients fixed for the later tests. [Chen et al., Table 3](https://doi.org/10.3847/1538-4365/ab9cae) · [Source identification and historical Pan-STARRS states](../catalog/README.md) · [Transfer rules](dwarf-protocol.md)

| Candidate | Training dates | 2020–2023 dates and error reduction | Dates after July 3, 2024 and error reduction |
| --- | ---: | ---: | ---: |
| Red, 24.0599 d | 230 | 240, +1.65% | 91, −6.47% |
| Green, 0.9600 d | 139 | 154, +2.54% | 60, −21.73% |

The candidate waveforms failed to predict a persistent phase. A weaker question asks whether light levels are more alike 22–26 days apart than at 10–14 or 34–38 days. Four of six eligible red seasons passed, alongside one of three green seasons and zero of five ASAS-SN seasons. Each required ten dates with observations in all three lag windows. The separate 17–23-day test transferred from the earlier cohort passed in three of six red years, one of three green years and zero of five ASAS-SN years. [Seasonal and fixed-period tests](dwarf.json)

At the registered brightness threshold we identified six bright runs spanning 10–11 observed days, bounded by faint measurements 18–24 days apart. A stricter 1.75-mag contrast reduced the count to zero, and a looser 1.25-mag cut gave eight. Only three primary runs had independent ASAS-SN flux on both bright and bracketing dates. Two showed positive contrasts and one was negative. The observed sampling and thresholds limit conclusions about event duration or a repeatable interval. [Bright groups and neighboring dates](dwarf.json)

## Offline replay

The original measurement plan and direct-source selections are archived with the cohort. The data folder contains approximately 6.5 MiB of losslessly compressed TESS pixel data and ASAS-SN responses, with query and checksum receipts. The original TESS comparison uses the earliest six eligible sectors, ending in 2023. Additional sectors in the inventory are outside that test. [Initial plan](protocol.md) · [Source records](sources/) · [Direct-source checks](../results/direct.json)

Run inside this directory with Python 3.10 or newer, NumPy, SciPy, Astropy, PyArrow, Requests and Matplotlib. Each command reads frozen inputs and sends its output to a separate file. The archive program accepts `--fetch` for missing public survey responses. [Sky Patrol data](https://asas-sn.github.io/skypatrol/lightcurves.html) · [TESS sector inventory](sources/ZTF18aaaxsnp-tess-sectors.json)

```sh
python measure.py --out /tmp/b2-2024-results.json
python archives.py --out /tmp/b2-2024-archives.json
python eclipse.py --out /tmp/b2-2024-eclipse.json
python timing.py --out /tmp/b2-2024-timing.json
python transfer.py --out /tmp/b2-2024-transfer.json
python coverage.py --out /tmp/b2-2024-coverage.json
python secondary.py --out /tmp/b2-2024-secondary.json
python dwarf.py --out /tmp/b2-2024-dwarf.json
python figure.py --out /tmp/b2-2024-eclipse.png
```
