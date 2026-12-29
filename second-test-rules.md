# Rules of the second test

**Status: fixed on 29 December 2026, before the closed files were opened.** Until now, only the download program has read them, to count the hours with a temperature. The code `second_test.py` reads the same values from `second_settings.json`. After this file is public, no rule changes.

## Why there is a second test

In the first test, wrong decisions were rare, but the method was not useful enough: only 32% of the healthy 14-day windows were accepted (28% after the correction in `correction-first-test.md`). The new method replaces the median of the neighbours by a learned reference and adds a check of the neighbours. It was developed on the data of the first test (2024 to 2026). It therefore needs a test on data that nobody has seen.

## Data

| Setting | Value |
| --- | --- |
| Source | NOAA USCRN hourly files (T_CALC) and GHCNh hourly files |
| Old locations | 66 of the 67 locations of the first test. Past years 2021 and 2022, judged in 2023. Left out because of gaps in the data of the station itself: CO_Cortez_8_SE |
| New locations | 21 US locations that the first test did not use, judged in 2023, 2024, 2025 and 2026 (to 21 December) |
| How the new ones were chosen | All 38 unused USCRN stations of the 48 states were tried. A location counts if its station and at least 4 neighbours within 150 km have a temperature in at least 80% of the hours of 2021, 2022 and 2023 |
| Past years | The two years before each judged year |
| Tested station | Has a temperature in at least 80% of the hours of each of the three years. Otherwise this station and year is left out |
| Neighbours | The rules of the first test (`settings.md`): at most 150 km away, at least 80% of the hours in each of the three years, and a stable difference to the others from the first to the second past year |
| Copies | A neighbour that shows the temperature of the tested station (within 0.06 °C) in more than half of the common hours of the past years is the same instrument under a second number. It is left out |
| Fewer than 3 trusted neighbours | No result in the marks 1, 3 and 5. The station counts as waiting in the marks 2 and 4 |
| Hours, days and windows | As in the first test: nearest report within 15 minutes; no overlap of windows; a window needs 80% of its hours and 80% complete days |

`closed_files.csv` holds the SHA-256 checksum of every data file. `closed_stations.csv` and `closed_new_locations_2024_2026.csv` list the stations with their share of hours, and `closed_locations_log.csv` says why a location was left out. These lists hold no temperatures. They were made by the download program, which compares no stations.

## Method

1. **Learn.** In the first past year, a regression learns the hourly temperature of the station from its neighbours. Its terms are the mean of the neighbours, each neighbour against this mean, the hour, the season, and the daily temperature range of the neighbours. Least squares with a penalty of 50 on all terms except the constant. If a neighbour has no reading in an hour, the mean of the others takes its place. An hour counts if at least 2 neighbours and at least half of them report.
2. **Measure the uncertainty.** The regression is checked in the second past year. u(N) is the root mean square of the window means (station minus expected value) over windows of N days.
3. **Compare.** The regression is learned again in the second past year and used in the judged year. D is the window mean of station minus expected value.
4. **Decide.** The guard band is g = t · u(N), where t is the one-sided 5% value of Student's t with 0.7 · n − 1 degrees of freedom and n is the number of past windows. Accept if |D| ≤ T − g. Reject if |D| ≥ T + g. Otherwise wait.
5. **Check the neighbours.** Each neighbour is also compared with the other neighbours in the same way. If its window mean is larger than its own u(N), it is suspicious. The decision then counts only if it stays the same without this neighbour.
6. **Tell the chance in advance.** 20,000 random windows with the spread and the relations of the past windows go through the same rule. The accepted share is the told chance. The told range holds 90% of 1,200 simulated years, in which windows next to each other have a correlation of 0.42.

| Setting | Value |
| --- | --- |
| Limit T | ±1 °C (main). 0.5, 0.75, 1.5 and 2 °C are also reported |
| Windows | 14 days (main) and 30 days. 1, 2, 3, 5, 7, 10, 21 and 45 days are also reported |
| Added errors | 0, 0.25, 0.5, 0.75, 0.9, 1.1, 1.25, 1.5, 2 and 3 times the limit, and 0.999 and 1.001 times it ("just inside" and "just outside"), in both directions |
| Wrong decision | A station just inside is rejected, or a station just outside is accepted. The share is taken over all windows that can be judged. Waiting is not wrong |
| Wrong neighbour | Each trusted neighbour in turn reads 1.5 °C too warm or too cold in the judged year |
| Average | Each location counts once: the mean over its stations and judged years |
| Interval | 95%, from 10,000 random draws of the locations, seed 20261229 |

## Pass marks

| Mark | Question | Rule |
| --- | --- | --- |
| Main 1 | Are wrong decisions rare? 14 days | Upper end of the interval at most 5%, just inside and just outside the limit |
| Main 2 | Does the new method decide more often than the first method with the same guard band? 14 days | Lower end of the gain above 0, for healthy stations accepted and for errors of 2 °C rejected |
| 3 | Is one wrong neighbour harmless? 14 days | As main mark 1, with one wrong neighbour |
| 4 | Is the method useful? 30 days | Lower end above 50%, for healthy stations accepted and for errors of 2 °C rejected |
| 5 | Is the chance of a decision told correctly in advance? 14 days | Average error between told and seen share: upper end at most 15 points |

The two main marks decide whether the test is passed. Marks 3 to 5 are reported as met or not met. A missed mark is reported and never repaired.

## Also reported, without a pass mark

Old and new locations separately, each judged year separately, the first method with its own guard band, one fixed limit for all stations, one common guard band, the Belgian rule (limits of 2.5, 2 and 2 °C for 7, 14 and 30 days), several looks at the same comparison, quiet and noisy locations, and stations at least 100 m above their neighbours.

## What was known before the test

Results of the same code on the open data of the first test (67 locations). These data were used to choose the method, so this is not a test.

| Mark | Judged 2026 | Judged 2024 (years in reverse order) |
| --- | --- | --- |
| Main 1 | 3.7% (2.7 to 4.8); 2.8% (2.0 to 3.7) | 2.9% (2.2 to 3.7); 2.2% (1.5 to 3.0) |
| Main 2 | +14.9 points (8.9 to 21.0); +11.2 (7.3 to 15.2) | +13.1 points (6.1 to 20.2); +9.0 (4.9 to 13.0) |
| 3 | 3.5% (2.8 to 4.4); 2.2% (1.6 to 2.8) | 3.7% (2.9 to 4.5); 2.4% (1.7 to 3.2) |
| 4 | 61.5% (52.3 to 70.6); 74.7% (67.0 to 81.8) | 61.1% (52.1 to 69.7); 76.4% (70.0 to 82.4) |
| 5 | 8.5 points (6.6 to 10.5) | 11.6 points (8.6 to 14.7) |

If 87 locations behave like the old ones, the chance to pass is about 87% for both main marks together and about 56% for all five marks. The full reports are `open-data-judged-2026.md` and `open-data-judged-2024.md`.

## The run

1. These files go on GitHub. GitHub sets the public date.
2. The public files are compared with the local ones. Only then are the closed files opened.
3. The test runs once. The first author repeats it on a second computer.
4. If the code has an error, only the error is corrected, and both results are reported.

```
python second_test.py check-files KEEP_CLOSED_*.zip
python second_test.py run KEEP_CLOSED_*.zip --out second-test-results
```

`run` stops unless the settings are frozen, the checksums of the code and settings are right, and every data file is the published one.

## Checksums (SHA-256)

| File | Checksum |
| --- | --- |
| `second_test.py` | `667910d86e4f14ce0f3d0dc37f9ba445f392308b9519153e8f8457116440d025` |
| `second_settings.json` | `fbe9ebeeb670cdbd40f47291df564217fe786119077b2c5788c44e2304375e38` |
| `run_test.py` | `22603b157f4818ddb236f1ed4fe1bfc5e55178a984792e49b9c32a9b46d3b7c1` |
| `settings.json` | `52bfe7dcba377a9da2ebe129e181ed82c31e2a7b4b7ceee72ed1f45d10243eb2` |
| `closed_files.csv` | `02a04d16143d5d20353aaf48802555fbbe8bb12149e0a6cd2f5b0fe0b637aff1` |
| `closed_stations.csv` | `1542ab5a8444ede5488cbfbe8283dfd4c1ba21be7dc80c522cc4039bb0f45a0f` |
