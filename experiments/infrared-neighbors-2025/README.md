# Independent pointings for the infrared search

The 2025 Fink ledger supplies the field centers. The infrared data still span the 2013–24 NEOWISE mission. The [22-field plan](../infrared-neighbors/next-fields.json) uses the [original rule](../infrared-neighbors/protocol.md), excluding centers within 320″ of the original 19 or another selected center. This tests fresh sky positions, with the same instrument and processing. The two January fields are the first replication.

The first pair returned 28,023 single-exposure source rows and 189 AllWISE entries. The position, isolation and brightness rules kept 22 sources. Of those, 21 had sufficient coverage and passed the catalog-flag screen. **None reached 0.25 mag on the selection scans.** Eighteen of the 21 had no SIMBAD or VarWISE Extended entry within 5″. There were three SIMBAD neighbors and one VarWISE neighbor, with one overlap. [Selection ledger](first-pair/results.json) · [Catalog matches](first-pair/attention.json) · [Coordinates](first-pair/plan.json)

Across the [first search](../infrared-neighbors/README.md) and this pair, 219 eligible sources in 21 fields included 192 without a nearby entry in either catalog. Nine of the 192 cleared the selection cut and zero survived the reserved scans. The one overall recovery was in VarWISE. Presence or absence in these two catalogs is only a proxy for previous attention. Neither this subset nor the alert pointings represent the whole sky.

## Repeat or extend

Run from the repository root. The first command prints the ordered plan. The second replays the first pair offline and checks its existing reports.

```sh
python3 experiments/infrared-neighbors/sweep.py
python3 experiments/infrared-neighbors/sweep.py --run experiments/infrared-neighbors-2025/first-pair --limit 2
```

Twenty fields remain, starting at zero-based offset 2. This example takes the next two, storing them separately.

```sh
python3 experiments/infrared-neighbors/sweep.py --start 2 --limit 2 --run runs/infrared-next --fetch
```

The plan is saved before the first query. Repeat the same command to resume a failed download. Omit `--fetch` for offline replay. The script checks the recorded URLs, checksums and existing reports. Use a different run directory for a different slice. A catalog outage leaves the prior record unknown. The infrared ranking is written before those lookups. For each admitted case, record independent [investigator and skeptic](../../agents/README.md) readings before checking identifications, field comparisons, viewing seasons and another telescope.
