# The W1 fade repeats in both viewing seasons

A constant offset between alternating NEOWISE viewing directions cannot explain the full signal in **J224136.29−125344.6**. The final three eligible visits have W1 medians of 14.858, 14.906 and 14.871 mag and cross both observing seasons. The archived columns omit a scan direction flag. We use parity of the nearest half-year since MJD 57170.64 as a proxy. All eligible visits lie within 20.1 days of that grid. [Blind assessment](../skeptic.md) · [Registered checks](protocol.md)

| Viewing season | Eligible visits | Bright / faint MJD | Selection contrast | Check contrast |
| --- | ---: | --- | ---: | ---: |
| A | 9 | 57170.64 / 59728.67 | 0.456 mag | 0.481 mag |
| B | 8 | 56986.94 / 59524.70 | 0.474 mag | 0.385 mag |

The script repeats the original quality cuts and uses one median per scan. It checks the selection and reserved magnitudes against the parent search for all 17 visits, then reselects the extreme visits within each season. The table is a diagnostic of the selected source. Each season's two halves share observing conditions. [Visit records](results.json)

Between the original bright and faint visits the median position shifted **0.149″**, with a projection of −0.112″ toward the nearest AllWISE neighbor, which lies 17.80″ away. Subtracting the median pairwise drift in each coordinate gives 0.210″ of residual motion. The all-scan contrast is 0.469 mag. Retaining scans within 0.5″ of the catalog position gives 0.486 mag on 11 bright and three faint scans. At 0.8″ all 17 scans remain, while 0.3″ leaves just one faint scan. These cuts give little support to contamination from the nearest listed neighbor.

The median scan offset grows from 0.233″ to 0.549″ between extremes. Across visits, W1 magnitude has rank correlation +0.61 with radial centroid offset, −0.08 eastward and −0.45 northward. Faint-source astrometric scatter, an unresolved blend or a varying background remain plausible contributions. Four later visits retain only 5, 4, 4 and 2 scans under the original cuts, with median frame signal-to-noise below ten. The 17-visit record cannot establish the subsequent trajectory. [Field retrieval and checksums](../sources/ZTF21abkqzgr/visits.json) · [Neighbor catalog](../sources/ZTF21abkqzgr/catalog.json)

Run from this directory with Python 3.10 or newer for an offline comparison.

```sh
python3 check.py --out /tmp/infrared-geometry.json
cmp /tmp/infrared-geometry.json results.json
```
