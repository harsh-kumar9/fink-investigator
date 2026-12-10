# What changed in the sky around the alerts?

**One of 198 neighboring sources passed both infrared tests.** AllWISE J224136.29−125344.6 faded between May 2015 and November 2021. Its old AllWISE variability flags were low and the SIMBAD search returned no nearby entry. The newer VarWISE catalog already identifies it as a variable and suggests an active galactic nucleus. We recovered a cataloged signal. Its evolution across filters is the useful follow-up question. [VarWISE release](https://irsa.ipac.caltech.edu/data/WISE/VarWISE/overview.html) · [Paz et al. 2026](https://arxiv.org/abs/2605.19059) · [Search registered before downloading light curves](protocol.md)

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

## A check on a masked binary

One excluded anchor illustrates how a survey can pick half an orbit. VarWISE reports a first period of 3.490375 days for J081641.10+102031.9 and a second of 6.980600 days. We used the [TESS clock of 6.9809902 days](../compass-2024/batch-2/variables/README.md) without changing the period or phase. In W1, the light dipped by 0.383 and 0.325 mag relative to the off-eclipse median. W2 gave 0.322 and 0.339 mag. The two infrared minima are much closer in depth than in TESS, which makes the shorter photometric period plausible. Only three W1 primary orbits and two secondary orbits contribute within 0.02 cycles of center. The infrared measurements alone give weak evidence for which eclipse is deeper. [VarWISE row, scan magnitudes and time and width checks](binary.json)

## Replay offline

Run from the repository root with Python 3.10 or later. The search uses the standard library. The initial rule and archive reader are frozen in [4e177da](https://github.com/harsh-kumar9/fink-investigator/commit/4e177da3bd10c6437ccaf5b348c2a077c929605e).

```sh
python3 experiments/infrared-neighbors/verify.py
```
