# A second rise in the light of ROTSE3 J100932

**The dwarf nova ROTSE3 J100932.2−020155 brightened again in May 2024, after fading by about a factor of ten in four days.** Public alerts recorded the April eruption. Six additional ZTF i-band visits show that light had returned by May 17. A different telescope, NEOWISE, detected the eruption in the infrared on May 2–3. Our search of the checked observer reports found the April eruption and the initial May decline. Publication priority for the subsequent rise remains open. [Observer reports and earlier work](catalog/README.md) · [Measurement protocol](onset-protocol.md)

![The top panel marks the NEOWISE visit in gold during the initial decline in three ZTF filters. In the lower panel, i-band flux rises from 71 to 185 microjanskys between May 14 and 17. Red flux rises from 85 to 251 microjanskys between May 15 and 22. Open symbols show a smaller rise in the catalog measurements.](results/rotse.png)

## How much light returned?

Rykoff and colleagues saw this star erupt in 2005. The 2024 VSNET record includes an ASAS-SN measurement near g = 14.1 on April 23, ten days before the selected Fink packet. The April alert itself is a recovery. The question here is whether light returned after the initial decline. The available limits from a second observer were too shallow to resolve the later rise. [Discovery observations](https://rotseweb.physics.smu.edu/transients/j1009/) · [Archived VSNET measurements](catalog/priors.json) · [VSOLJ observations](catalog/ROTSE3J100932.2-020155-vsolj.txt.gz)

We measured **all 21 public science images** returned for this position from April 15 through July 31, including exposures without an alert. The last available image was May 22. The table gives total flux in a fixed four-pixel-radius aperture, calibrated separately in each filter. The rise in each row is measured against an earlier image in the same filter. [IRSA inventory and original cutouts](frames/) · [Fluxes, noise and comparison stars](results/frames.json)

| Filter and dates in 2024 | First flux (µJy) | Second flux (µJy) | Change (µJy) |
|---|---:|---:|---:|
| i, May 10 → 14 | 696 ± 17 | 71 ± 14 | −625 ± 22 |
| i, May 14 → 17 | 71 ± 14 | 185 ± 19 | **+114 ± 24** |
| r, May 15 → 22 | 85 ± 14 | 251 ± 19 | **+166 ± 24** |

**The amount of brightening depends on the measurement method.** In the apertures, light increased by a factor of 2.6 in i and 2.9 in r. In the ZTF DR24 catalog the same exposures give factors of 1.82 in i (0.651 ± 0.112 mag) and 2.69 in r (1.074 ± 0.087 mag). Subtracting the median change of four i and three r comparison stars gives factors of 1.84 and 2.66. The catalog gives nearly equal brightness on May 17 and 20 in i, resolving neither a decline nor another peak. Open symbols in the lower panel are shifted slightly right for visibility. [All 21 images matched to catalog and alert measurements](results/direct-check.json)

Across the 12 matched alerts, direct magnitudes and the broker’s reference-corrected measurements differ by a median absolute 0.025 mag. In the subtraction images the May 15 and 22 compact peaks are 0.25″ and 0.07″ from the Gaia position. Their difference magnitudes changed by 1.19 ± 0.20 mag. Direct ZTF catalog magnitudes changed from r = 19.058 ± 0.079 to 17.984 ± 0.035. These reductions share exposures. [Alert triplets and source positions](images/README.md) · [Direct exposure table](direct/ZTF24aaktwky/photometry.csv.gz) · [Signed broker photometry](results/transient.json)

One i-band calibration star changed by 0.30 mag relative to the others between May 17 and 20. Across three aperture sizes and after dropping any one standard, the May 14–17 i rise remained 82–114 µJy and the red rise remained 142–174 µJy. No equal-size blank aperture changed as much in absolute value on either date pair, among 61 sky pairs in i and 49 in r. The aperture radius and choice of sky sample change the flux estimate. These checks used the same images after the rise was noticed. [Full control results](results/apertures.json)

The gap after May 22 leaves the peak date, duration and number of late brightenings open. The apparent fall from May 17 to 20 in i depends on aperture size and is weak in the four-pixel measurement. The April 20 green excess is also weak. The Sky Patrol service returned HTTP 404 for both the target and a previously successful comparison query on December 10, so the independent April measurements come from archived observer reports. The star’s suggested WZ Sge subtype remains tentative.

## An infrared detection during the decline

On May 2–3, NEOWISE recorded **11 W1 detections in ten scans** within 3″ of the dwarf nova. The scan median was W1 = 15.47 (Vega) at 3.4 µm. The median offset was 0.77″. We required unflagged measurements with signal-to-noise of at least five on frames with positive quality. Tightening the radius to 1.5″ and requiring the highest frame quality kept nine scans, with a median of 15.45. No W2 detection passed. The nearest other Gaia source was 38.78″ away. [NEOWISE archive](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/index.html) · [Measurements by frame](results/infrared.json) · [Optical position and neighbors](images/README.md)

The surrounding 120″ field has source records on **261 earlier scans** going back to 2014. None had a qualifying W1 match at the target. Three optical comparison stars changed by at most 0.067 mag in their median W1 light. We also searched 376 positions on a 10″ grid around the source. One had at least ten matching scans during the eruption, and that position also had 237 earlier matches. The grid tests local confusion. It gives no survey-wide false alarm probability. [Full field archive](infrared/field.json) · [Scan counts and field comparisons](results/infrared-field.json)

These observations associate infrared light with the initial optical eruption. NEOWISE missed the later May rise. Earlier absences from the source list cannot establish a quiescent flux or a brightening factor. We found no description of the W1 sequence in the object reports we checked. A wider catalog or unpublished analysis could already include it.

## Which periods survived a second look?

**The eclipsing binary CSS_J081641.0+102032.** Survey cadence made half the orbital period look promising. TESS observed both eclipses in 16 orbits. Eighteen primary eclipse times gave a 6.9809902-day clock, agreeing with Gaia’s published period. The resulting timing and width picked out 27 deep dates among 190 held-out ZTF dates. The secondary eclipse timing varied with extraction and crossing depth, leaving a displacement from half an orbit unresolved. [Eclipse profiles and phase coverage](variables/README.md) · [Published periods and Gaia’s two-eclipse model](catalog/README.md#the-binary-has-an-earlier-two-eclipse-solution)

We then froze this clock and opened three further TESS sectors, 71, 72 and 88. Seven more primary eclipse times had a median absolute prediction error of **8.4 minutes**, versus **8.2 minutes** for Gaia, 96 minutes for Catalina and 155 minutes for ASAS-SN. Each comparison period used a zero point estimated on the same 18 earlier eclipses. Residuals change sign between events. This is a successful prediction for an already known orbital period. [Later TESS timings and sensitivity checks](variables/later.json) · [Transfer protocol](variables/timing-protocol.md)

**MGAB-V562.** Pan-STARRS measured this known dwarf nova 1.39 mag brighter in z and 1.17 mag brighter in y on August 7, 2012 than on July 25, 2013. Five comparison stars on the same images stayed within 0.073 mag. The long gaps leave the event duration unknown. Neither the 0.9600-day nor the 24.0599-day candidate period in the suspected-variable catalog predicted the later light curve. Red residuals also shifted by 0.263″ between signs on matched post-alert pairs, while the corresponding direct positions projected −0.066″ along the same direction. The subtraction centroid alone is unreliable evidence of motion. [Historical photometry](catalog/README.md) · [Period tests](variables/README.md) · [Paired centroid checks](images/README.md)

## What the historical plates could test

The Harvard DASCH catalogs yielded 54 photographic detections for the eclipsing binary in each of two reductions. After the quality and timing cuts, 14 APASS and 16 ATLAS measurements survived. Both reductions place the same two 1939 plates near primary eclipse under the modern linear clock. The APASS comparison had six usable off-eclipse detections. This falls short of the registered three primary and ten comparison detections. Projection over eight decades and unresolved neighboring light further limit the comparison. For MGAB-V562, all 8,260 returned ATLAS entries were limits, just 52 reaching magnitude 16. Neither catalog had a source within 3″ of ROTSE3 J100932. These gaps cannot rule out earlier eruptions. [DASCH data and selection flags](https://dasch.cfa.harvard.edu/dr7/reduce-lightcurve/) · [Counts and retained plates](results/plates.json) · [Archived requests](plate-sources/manifest.json)

## Coverage and reproduction

The fixed 2024 search covers 2,613 in-window packets on 265 dates from 1,314 ZTF IDs. It sampled 36 positions and verified 33 histories. Fourteen passed a route. Five positions overlapped earlier work or controls in this round, including the first three reviews. After both packets, **seven unique eligible positions remain**. The three new sources were previously cataloged. [Current queue](results/report.md) · [Investigator’s first reading](investigator.md) · [Skeptic’s first reading](skeptic.md) · [Resume the search](../../../DISCOVERY_COMPASS.md)

Run from the repository root. The science replay uses NumPy, SciPy, Astropy and PyArrow. Regenerating the figure requires Matplotlib.

```sh
make verify-compass
python3 experiments/compass-2024/batch-2/verify.py --science
python3 experiments/compass-2024/batch-2/figure.py
```
