# What changed in the sky around the alerts?

**One of 198 neighboring sources passed both infrared tests.** AllWISE J224136.29−125344.6 faded between May 2015 and November 2021. Its old AllWISE variability flags were low and the SIMBAD search returned no nearby entry. The newer VarWISE catalog already identifies it as a variable and suggests an active galactic nucleus. We recovered a cataloged signal. The new lead is how its color evolved. The source got **redder in visible light and bluer in the infrared** over the same multi-year comparison. We have not established that we are the first to measure these changes. [VarWISE release](https://irsa.ipac.caltech.edu/data/WISE/VarWISE/overview.html) · [Paz et al. 2026](https://arxiv.org/abs/2605.19059) · [Search registered before downloading light curves](protocol.md)

![The source fades in both infrared bands, with the biggest drop in W2 after 2020. Two ZTF fields show more fading in green than red. The optical color changes by +0.097 and +0.161 mag while the infrared color changes by −0.226 mag.](fading.png)

The upper panel shows visit medians relative to each infrared band’s 2018–20 median. The middle panel uses annual medians of the optical magnitude minus a nearby star’s magnitude, relative to each field and band’s 2018–20 baseline. Higher magnitudes correspond to less light. The color panel uses only matched observations. [Figure code](figure.py) · [Color measurements and sensitivity checks](colors.json)

## Looking for sources with fewer prior records

We used 19 Fink positions to choose fields, masked the alerts themselves and searched the surrounding sky using a different telescope. The field selection depends on month, Galactic latitude and separation. Every source had to be at least 20″ from the sampled 2024 and 2025 anchors. The parent archive contains 400,147 single-exposure source rows, including unrelated objects and repeated measurements. [Field selection and retrieval](archive.py) · [IRSA NEOWISE documentation](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html)

| Stage | Objects remaining |
|---|---:|
| AllWISE entries in the 19 fields | 1,961 |
| Isolated point sources passing brightness, position and quality cuts | 206 |
| Ten or more W1 visits with at least six good scans each | 199 |
| No high W1 or W2 variability flag in the original catalog | 198 |
| At least 0.25 mag between the brightest and faintest visits on alternating scans | 11 |
| At least 0.15 mag on the other scans of those same visits, in the same direction | **1** |

The rule recovered the known variable and rejected both comparison stars in a small [development set](../october-census/infrared/README.md). The threshold checks whether a change repeats within visits. It cannot remove a systematic error shared by the whole visit. A download timed out for ZTF24ablknoq. A complete retry passed the row and positional checks. All fields are included. [Complete ranking, exclusions and calibration](results.json) · [Raw tables and receipts](sources/)

**174 of the 198** had no entry within 5″ in either SIMBAD or the VarWISE Extended Catalog. Nine of those 174 passed the first cut. None passed the second. The search found 23 SIMBAD neighbors and one VarWISE neighbor. We used published records as a measure of prior attention after ranking. Neither archive measures who has looked at a light curve. These numbers describe a small, bright, isolated sample. Faint transients absent from AllWISE cannot enter it. [All positional checks, reference counts and missing matches](attention.json) · [Catalog requests](catalogs/)

## What survived the split?

J224136.29−125344.6 is 65.56″ from the original alert. The W1 selection scans gave a fade of 0.484 mag. The reserved scans gave 0.523 mag. Splitting visits by observing season still gave a fade in each group. Restricting the match to 0.5″ retained a 0.486-mag difference with only three faint scans. The positional scatter increases as the source fades. Unresolved light remains a concern. [Independent investigator](investigator.md) · [Independent skeptic](skeptic.md) · [Geometry and viewing seasons](geometry/README.md)

## Where did the light change?

The original W1 test used measurements with signal-to-noise of at least ten. Six comparison stars covered both selected visits. None changed by more than 0.067 mag, compared with 0.469 mag for the target. No W2 visit passed this strict coverage rule at the target. To check the faintest dates, we then allowed lower signal-to-noise detections with a measured uncertainty and otherwise clean flags. That recovered coverage through May 2024. Comparing 2014–16 with 2022–24 separately by observing season, the W1 medians faded by 0.476 and 0.485 mag. W2 faded by 0.712 and 0.674 mag. The weaker measurements make these estimates sensitive to the source-detection threshold. [Follow-up protocol](followup.md) · [Infrared visits and all comparison stars](followup.json)

For an independent telescope test, we located the counterpart in two overlapping ZTF fields. We kept the fields separate, subtracted the same nearby star on matched exposures, and compared nightly medians from **2018–20 and 2022–24**, leaving 2021 out of the comparison. A positive change means the target faded relative to the star. The two fields cover much of the same calendar and share a telescope. [DR24 queries and measurements](optical/) · [Dates, filters and comparison-star results](optical-field.json)

| Field and filter | Earlier nights | Later nights | Fade (mag) | Matched calendar months (mag) |
|---|---:|---:|---:|---:|
| 392 g | 73 | 54 | 0.272 | 0.319 |
| 393 g | 63 | 55 | 0.335 | 0.306 |
| 392 r | 120 | 142 | 0.124 | 0.116 |
| 393 r | 107 | 134 | 0.123 | 0.125 |

The comparison star changed by at most 0.006 mag. Keeping only deeper exposures left a fade of 0.300 and 0.346 mag in g, and 0.114 and 0.106 mag in r. Requiring red measurement errors ≤0.10 mag reduced the estimated change to 0.079 and 0.085 mag. A detection cut can discard the faintest observations.

### Opposite changes in color

We noticed the different amplitudes after comparing the individual bands. On 43 early and 40 late nights with both optical filters in each field, **g − r increased by 0.097 and 0.161 mag** relative to the comparison star. Using paired infrared scans in six early and five late visits, **W1 − W2 decreased by 0.226 mag**. Seven nearby sources had absolute infrared color changes below 0.063 mag. Dropping any one year kept both optical changes positive and the infrared change negative. This is an exploratory comparison with few independent seasons. [Per-year color and centroid tests](colors.json) · [Code](colors.py)

The green centroid shifted about 0.10″ away from a faint Pan-STARRS entry 1.60″ northwest in both fields. The red shift was smaller and in the opposite direction. Extended light or blending could contribute. We cannot assign the entire change to the nucleus. Assef et al. already selected this object as an active-galaxy candidate in 2018, and VarWISE flags its 354-day period as suspect. No matching spectrum turned up in our SDSS DR17 or DESI DR1 searches. The data establish changes in light at this position. The cause, redshift and publication priority remain open. [Catalog history and alternate identities](priors/README.md) · [Recorded catalog rows](priors/history.json)

## A check on a masked binary

One excluded anchor illustrates how a survey can pick half an orbit. VarWISE reports a first period of 3.490375 days for J081641.10+102031.9 and a second of 6.980600 days. We used the [TESS clock of 6.9809902 days](../compass-2024/batch-2/variables/README.md) without changing the period or phase. In W1, the light dipped by 0.383 and 0.325 mag relative to the off-eclipse median. W2 gave 0.322 and 0.339 mag. The two infrared minima are much closer in depth than in TESS, which makes the shorter photometric period plausible. Only three W1 primary orbits and two secondary orbits contribute within 0.02 cycles of center. The infrared measurements alone give weak evidence for which eclipse is deeper. [VarWISE row, scan magnitudes and time and width checks](binary.json)

## Replication on fresh fields

Two additional fields contributed 21 eligible sources. None passed the first cut. Across the 21 fields, 192 of 219 eligible neighbors had no nearby SIMBAD or VarWISE Extended entry. None of these 192 passed both tests. [Replication results, remaining fields and reusable commands](../infrared-neighbors-2025/README.md)

## Replay offline

Run from the repository root with Python 3.10 or later. The search and verification use the standard library. Regenerating the plot with `python3 experiments/infrared-neighbors/figure.py` requires Matplotlib. The initial rule and archive reader are frozen in [4e177da](https://github.com/harsh-kumar9/fink-investigator/commit/4e177da3bd10c6437ccaf5b348c2a077c929605e).

```sh
python3 experiments/infrared-neighbors/verify.py
```
