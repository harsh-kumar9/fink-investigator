# A historical brightness change and two published events

**MGAB-V562 was brighter in August 2012 than in July 2013 by 1.39 mag in z and 1.17 mag in y.** These independent Pan-STARRS dates extend the source history beyond the ZTF observations plotted by Gabriel Murawski and used in the 2020 ZTF suspected-variable catalog. Neither checked record describes this pair of dates. The archive itself is public, and publication priority remains open. [Discoverer’s chart](https://sites.google.com/view/mgab-astronomy/mgab-v551-v600) · [chart checksum](MGAB-V562-discovery.json) · [Chen et al., Table 3](https://doi.org/10.3847/1538-4365/ab9cae)

| Date, UTC | Forced z, AB mag | Forced y, AB mag | Exposures used (z, y) |
|---|---:|---:|---:|
| 7 Aug 2012 | 17.835 | 17.721 | 2, 2 |
| 25 Jul 2013 | 19.223 | 18.887 | 1, 1 |
| 20 Oct 2013 | — | 17.837 | 0, 1 |

The published ZTF position of **ZTF18abckrpd** is 0.145″ from the only PS1 mean source within 1″, ID 180800070227497256. The seven accepted detections above lie within 0.17″. Fixed-position photometry on resampled images independently checks centroid fitting on the same exposures. Each of the three usable same-filter comparisons has five field stars measured on the same images, all within 0.073 mag of their own July levels. The July y aperture measurement differs from its detection PSF fit by 0.165 mag, small beside the observed contrast but a source of systematic uncertainty. The October z fixed-position fit has an unmasked fraction of 0.762, below the 0.85 cutoff. Only the y recovery is supported on that date. [Individual PS1 detections](180800070227497256.csv.gz) · [forced fluxes](field-forced.csv.gz) · [field comparisons](states.json)

The date contrasts are exploratory. The stricter test retained 38 exposures on 22 dates, and the relaxed test retained 43 on 24 dates. Neither had two shared filters 1–10 days apart. No strict date cleared the separate 1.5-mag threshold against the median of other dates in each of two bands. The historical measurements establish different brightness states over a 352-day interval and a subsequent y brightening in 87 days. Their timing cannot resolve the eruption duration or recurrence. [Protocol](protocol.md) · [coverage and threshold tests](historical.json)

VSX registered MGAB-V562 as a dwarf nova on 16 October 2019 with g = 18.4–21.3. Murawski’s web page now lists UGSS and g = 18.3–21.7. His chart shows ZTF g and r within reduced HJD 58000–59600. Chen et al. list ZTFJ002805.43+604019.5 at 0.22″ with suggested periods of 0.9600000 day in g and 24.0599000 days in r. Their frequencies differ by about 1.0001 cycles per day, consistent with a daily sampling alias. The authors placed this source among suspected variables. [VSX](https://vsx.aavso.org/index.php?view=detail.top&oid=1498911) · [catalog rows](literature.json)

## The ROTSE eruption was reported in April 2024

**ZTF24aaktwky** is 0.027″ from SDSS J100932.15−020154.5 and 0.32″ from ROTSE3 J100932.2−020155. The 2005 discovery team recorded a nondetection to 17.7 on 14 February, a bright source near magnitude 14.5 on 20 February and strong Hα on 21 February with the Hobby–Eberly Telescope. Two earlier quiescent 2dF spectra date from 2000 and 2001. Rykoff et al. followed a slow decline for 27 days. VSX marks the WZ Sge subtype tentative. [Original observations and spectra](https://rotseweb.physics.smu.edu/transients/j1009/) · [Rykoff et al., §4.1](https://www.phys.unsw.edu.au/~mcba/pubs/rykoff05a.pdf) · [VSX](https://vsx.aavso.org/index.php?view=detail.top&oid=132437)

The first matching VSNET outburst circular in the checked interval was sent on 23 April at 23:41 UTC (24 April in Japan). It flagged the ASAS-SN measurement of g = 14.112 on 23 April after a 16 April limit of g > 17.801. By 2 May the circulars also included the 22 April ZTF r = 18.025 measurement and 24 April ZTF g = 14.329. Both preceded the 3 May packet anchor. A total of 20 overlapping bulletins quote the event. The ASAS-SN sequence includes g = 15.646, 16.007 and 15.863 on 1, 3 and 5 May. The 0.144-mag difference between the final two entries alone is insufficient to establish a separate rebrightening. [First notice 30877](http://ooruri.kusastro.kyoto-u.ac.jp/mailarchive/vsnet-outburst/30877) · [early ZTF measurements in 30889](http://ooruri.kusastro.kyoto-u.ac.jp/mailarchive/vsnet-outburst/30889) · [last matching notice 30910](http://ooruri.kusastro.kyoto-u.ac.jp/mailarchive/vsnet-outburst/30910) · [extracted observations](priors.json)

Masayuki Moriyama’s four separate VSOLJ dates give clear-band 16.90 on 10 May, then limits of >17.2 on 13 May, >15.9 on 17 May and >17.5 on 29 May. The first two also appear in VSNET. The AAVSO archive returned zero rows under both the ROTSE name and AAVSO 1004-01 over 1 April–1 June. A search of the VSNET alerts and outburst lists over 15 April–1 June found no report of a 2024 period or resolved rebrightening under the searched names. The campaign list returned an empty mailbox for that interval. This coverage provides no time-resolved night for a superhump measurement. [VSOLJ rows](ROTSE3J100932.2-020155-vsolj.txt.gz) · [AAVSO queries](onset-aid.txt.json) · [alternate identifier](onset-alternate-aid.txt.json) · [VSNET search](priors.py)

## The binary has an earlier two-eclipse solution

**ZTF18aaaxsnp** is 0.16″ from CSS_J081641.0+102032. Drake et al. published P = 6.9805200 days and amplitude 1.13 mag in 2014. Gaia DR3 source 648583359264385024 at 0.34″ is G = 14.82. The only other Gaia entry within 5″ has G = 20.40 at 4.69″. Gaia’s geometric eclipse fit gives P = 6.980991 ± 0.000050 days, with G depths of 1.065 ± 0.458 and 0.252 ± 0.005 mag. The secondary follows the primary by 0.48955 cycle, with a nominal uncertainty of 0.00851 if phase errors are independent. The large reduced χ² of 23.99 limits the precision of the physical interpretation. Gaia already identified the second eclipse. VSX lists no epoch. An exact CSS identifier search of the original 2019 Catalina fit tables found no entry among 2,281 systems. [Papageorgiou et al.](https://doi.org/10.3847/1538-4365/ab13b8) · [table URLs, counts and hashes](catalina-2019.json) [Drake et al.](https://doi.org/10.1088/0067-0049/213/1/9) · [Gaia eclipse models](https://doi.org/10.1051/0004-6361/202245330) · [published parameters](literature.json) · [VSX](https://vsx.aavso.org/index.php?view=detail.top&oid=376286)

## Offline replay

From this directory, run with Python 3. The scripts verify stored response or extract hashes. The three full 2019 Catalina tables are represented by live-query receipts and retained hit counts. The checks use the earlier campaign’s catalog and Pan-STARRS routines. The full TNS scan covered 213,849 public entries staged on 26 November 2026, with no hits by 10″ position or ZTF ID for any case. The BTS search around the onset case was empty. [Registry results](results.json) · [TNS coverage](tns.csv.json)

```sh
python3 check.py | diff - results.json
python3 priors.py | diff - priors.json
python3 literature.py | diff - literature.json
python3 historical.py | diff - historical.json
python3 states.py | diff - states.json
```

The optional `--fetch` flag retrieves missing sources. Compressed mail extracts preserve the reports and measurements for this target. The hashes and request URLs for each original mailbox accompany each extract. The 90″ comparison cone uses a 5,000-row page and a three-detection minimum to avoid truncation in this crowded field.
