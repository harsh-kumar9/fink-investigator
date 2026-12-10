# Prior record of AllWISE J224136.29−125344.6

**A known infrared variable and candidate active galactic nucleus (AGN).** The visit contrast in this search recovers variability already cataloged from the same survey. No secure period, spectrum or redshift emerged from the checks below. ZTF21abkqzgr identifies the separate alert at the field center.

## Source history

- **1998 May 30.** 2MASS J22413632−1253449 is 0.611″ away. Its J, H and Ks magnitudes are 16.717, 16.240 and 15.486, with quality flags BDC. Gaia links the same 2MASS ID. These measurements use different passbands from WISE and give no W1 baseline.
- **2018.** [Assef et al., ApJS 234, 23, R90 catalog](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/234/23/r90cat) lists this exact AllWISE name and position in row 4197785. W1 = 14.699 ± 0.032 and W2 = 14.018 ± 0.043 give W1−W2 = 0.681 ± 0.054 mag assuming independent errors. The nominal 90% reliability applies to the color-selected sample. Source-specific variability is established separately below.
- **Gaia DR3 (2022).** Source 2598451503229038080 is 0.048″ away. It appears in both galaxy and quasar candidate tables. The combined classifier favors a galaxy (0.95745) over a quasar (0.01114). The quasar-template estimate of *z* = 3.4001 has `flagsQSOC = 26`, outside the recommended 0 or 16 selection in [Gaia Collaboration 2023, Appendix B.2](https://www.aanda.org/articles/aa/pdf/2023/06/aa43232-22.pdf). Do not infer a distance or rest-frame timescale from this fit.
- **2026.** [Paz et al., VarWISE](https://arxiv.org/abs/2605.19059) and the [IRSA release](https://irsa.ipac.caltech.edu/data/WISE/VarWISE/overview.html) supply the decisive prior. Both Pure and Extended include **VarWISE J224136.28−125344.8**, cluster 1299064127365296989, about 0.23″ away. The same 233 observations give class `agn`, model confidence 0.9999, variability S/N 6.220 and W1/W2 amplitudes 0.382/0.543 mag. The [column definitions](https://irsa.ipac.caltech.edu/data/WISE/VarWISE/gator_docs/varwise_colDescriptions.html) specify percentile amplitudes, unlike the selected visit differences here. The period candidates are 354.00 and 61.35 days. The catalog flags the leading estimate as suspect (`suspect_period = 1`). The 6.96 score measures periodogram power. Neither catalog supplies independent observations of the signal.

## Association and search limits

Pan-STARRS DR1 object 92523404011545510, also linked by Gaia, lies 0.062″ away with 81 detections. Mean PSF minus Kron magnitudes are +0.369, +0.377 and +0.374 in g, r and i. Extended or blended light is plausible. Two other entries at 1.595″ and 1.942″ each have only four detections, so their status as separate sources is uncertain.

No match appeared in the archived 12″ SIMBAD search or within 5″ in VSX, Gaia variable AGN, Milliquas VIII, ASAS-SN variables or ATLAS table 4. The 10″ SDSS DR17 primary and DESI DR1 zpix spectrum searches returned valid headers and no rows. Searches by exact source names yielded no dedicated period or classification paper. These are bounded searches. The unavailable VizieR names `I/356/qso` and `J/MNRAS/489/4741` count as unknown. The second request successfully retrieved the correct `I/356/qsocand` table.

## Replay

From this directory, run `python3 history.py | diff - history.json` offline. The script checks the recorded URLs and SHA-256 digests of the decompressed responses, reads the shared SIMBAD archive via [attention.py](../attention.py), and reproduces the [selected rows](history.json). Each compressed response has a JSON receipt with query and retrieval time. The two VizieR cones and the two IRSA cones cover 5″ around (340.4012156°, −12.8957413°). The online `--fetch` option fills missing local receipts and leaves existing ones intact.
