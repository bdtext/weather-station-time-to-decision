# Settings and pass marks

**Status: frozen on 28 December 2026.** The author has confirmed all settings, pass marks and definitions. The test on the 67 locations has not been run. No difference between stations, no error and no decision has been calculated for any of them.

The same values are in `settings.json`, which the code reads.

## Steps before the test

1. Settings, pass marks, the seven open points and the small definitions: confirmed 28 December 2026.
2. Final test code: written and checked on Oklahoma, 28 December 2026. All 22 checks passed (`oklahoma-check.txt`).
3. Test files: completeness checked with `run_test.py check-files`, 28 December 2026 (`test-files-completeness.txt`). All files can be read, and the code did not have to change. The checksums are at the end of this file.
4. This file and the code go online. GitHub and Zenodo set the public date.
5. The public copy is compared with these checksums. Only then is the test run, once.

## What the completeness check found

- 67 locations, 74 targets and 328 neighbours, as planned.
- Three neighbours have less than 80% of hours in a year and are not used: USW00054752 and USW00014787 (Kingston) and USI0000K1A9 (Selma). Every location keeps at least four complete neighbours.
- Five Canadian neighbours have no height: four at single locations and CAN04036844 at Wolf Point.

## Data

| Setting | Value |
| --- | --- |
| Years | 2024: first offset. 2025: uncertainty, then a new offset. 2026: decisions, to 21 December |
| Time matching | Nearest report within 15 minutes of the hour (UTC); if two are equally near, the later one |
| Quality codes removed | 2, 3, 4, 6, 7 and A |
| Possible temperatures | −60 to 55 °C |
| Neighbour completeness | At least 80% of hours in every year |
| Neighbour stability | Median same-month change from 2024 to 2025 of at most 0.5 °C, against all others in the group, over at least 6 shared months |
| Trusted neighbours needed | At least 3; otherwise "reference cannot support a decision" |

## Decision

- **Reference:** median of the trusted neighbours, after each one's offset is removed.
- **D:** mean of target minus reference in the window, minus the offset.
- **u(N):** root mean square of the 2025 window means, after the 2024 offset is removed.
- **k:** Student's t with the coverage of two standard deviations. It is 2.05, 2.11, 2.25 and 2.43 for 7, 14, 30 and 45 days when every 2025 window can be judged. The code calculates it from the actual number of windows.
- **Accept** if |D| ≤ T − k·u. **Reject** if |D| ≥ T + k·u. Otherwise **wait**.
- **Disagreement check:** the spread of the neighbours gives u_s = 1.253·s/√n. If it is above its 95th percentile in 2025, the larger of u and u_s is used.
- **Offset:** one for the whole year.

| Setting | Value |
| --- | --- |
| Tolerance T | ±1 °C (main), ±0.5 °C (hard case); 0.5 to 2 °C also reported, without a pass mark |
| Windows | 1, 2, 3, 5, 7, 10, **14 (main)**, 21, 30 and 45 days; no overlap; starting at the first hour of the year |
| Complete day | At most 4 hours missing, and at most 3 in a row |
| A window is judged if | At least 80% of its hours are present and at least 80% of its days are complete |
| Predicted chance of accepting a healthy station | 2·Φ((T − k·u)/u) − 1, not below 0 |

## Pass marks

A failed mark is reported, not repaired.

| No. | Question | Pass mark | Oklahoma |
| --- | --- | --- | --- |
| 1 (main) | Are wrong decisions rare? At ±1 °C and 14 days, just inside and just outside the tolerance | Average over the 67 locations, with the upper end of its 95% interval at or below 5%, for each | 3.6% |
| 2 | Is the chance of a decision predictable? ±1 °C, all windows | Average error at most 15 points | 11.4 |
| 3 (new) | Is the prediction better than a simple guess? | Lower error than the curve below, with the 95% interval below zero | 11.4 against 22.2 |
| 4 | Is ±0.5 °C beyond these references? | More than half of locations do not reach 95% acceptance within 45 days | 99% |
| 5 | Does the method beat simple acceptance? | Fewer wrong decisions, with the 95% interval below zero | 3.6% against 50% |
| 6 | Does the method beat fixed-threshold MDSVA? 14 days, 5% false rejections | More faults rejected, with the 95% interval above zero | 1.5 °C: 94% against 25%; 2 °C: 99% against 47%. With the confirmed definition (point 3): 93% against 21%; 98% against 41% |
| 7 (new) | Is the method useful? At ±1 °C and 14 days, healthy stations accepted and a 2 °C bias rejected | Average over the 67 locations, with the lower end of its 95% interval above 50%, for each | 57% and 75% |

The study design gives 11.5 and 22.3 points for marks 2 and 3. The small difference comes from the complete-days rule, which was added later.

Correction: 2026 ends on 21 December, so it holds 7 windows of 45 days, not 8 as the study design says. 95% acceptance at 45 days therefore means all 7.

**The simple guess (mark 3).** The average share of healthy windows accepted in Oklahoma at ±1 °C, with equal weight for each station-year:

| Days | 1 | 2 | 3 | 5 | 7 | 10 | 14 | 21 | 30 | 45 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Accepted | 1.6% | 13.4% | 22.8% | 38.8% | 48.5% | 52.3% | 60.8% | 65.1% | 65.9% | 64.2% |

## Reported without a pass mark

- Wrong decisions by season.
- Wrong decisions as a share of the decisions made, for every size of bias.
- Failing locations: at least 4 wrong windows in the same direction, at ±1 °C and 14 days.
- Question 3: rank correlation of u(14) with distance, height difference and number of trusted neighbours.
- Sun-driven bias and slow drift.
- Daily checking that stops at the first decision.
- Kingston without Providence, and Selma without Selma 6 SSE.

## Added faults

- Constant bias of 0, 0.25, 0.5, 0.75, 0.9, 1.1, 1.25, 1.5, 2 and 3 times the tolerance, and 0.999 and 1.001 times it ("just inside" and "just outside"), in both directions.
- Slow drift of ±0.1 and ±0.25 °C per month.
- Sun-driven bias from 10:00 to 17:00 local time: daytime mean 0.8 °C in summer and 0.3 °C in winter, and twice that size.

## Baselines, tuned on Oklahoma

| Baseline | Setting |
| --- | --- |
| Simple acceptance | Accept if \|D\| < T |
| 2u guard band | k = 2, no disagreement check |
| Risk-optimal guard band | 1.645 × u |
| Lorenc–Hammon rule | Prior fault probability 5%; faults spread evenly over ±5 °C; decide at 95% certainty |
| Fixed 0.5 °C limit | Flag if the 5-day mean is beyond ±0.5 °C |
| Delaine's method | Lowest compatible share 85%, 88% and 89% for 7, 14 and 30 days; the published 75% is also reported |
| MDSVA with neighbour median | Hourly limit at the 2025 99th percentile; highest flagged share 4.8%, 3.9% and 3.0% for 7, 14 and 30 days |
| Published MDSVA | Temperature only, other factors neutral; decay 0.25; 1% cut-off set on 2025 |
| CUSUM on daily means | Allowance 0.5 °C, limit 15.5 °C-days |

The EPA sample-size rule is reported for Oklahoma only.

## If the run has a coding error

Only the error is corrected. No setting or pass mark changes, and both results are reported.

## The seven open points, confirmed 28 December 2026

| No. | Point | Definition |
| --- | --- | --- |
| 1 | Location with fewer than 3 trusted neighbours | No result in marks 1, 2, 3, 5 and 6; waiting in mark 7; "not reached" in mark 4. The same holds for a station with no window that can be judged. The number is always reported, and marks 4 and 7 are also given for the other locations only, without a pass mark |
| 2 | Confidence intervals | Resample the locations that have a result for the mark, 10,000 times, seed 20261228, 2.5th and 97.5th percentiles |
| 3 | Mark 6 | Both cut-offs are set on the healthy windows of the test year, with equal weight for each location. Windows exactly at the cut-off are counted in part, so both methods have exactly 5% false rejections. The cut-offs are set again in every resample |
| 4 | Season of a window | Season of its middle day (day 8 of 14). Winter is December to February |
| 5 | Distance and height (question 3) | Mean over the trusted neighbours. The height difference is taken without its sign. Neighbours without a height are left out of the height mean only |
| 6 | Main result | Median of the trusted neighbours. Partner station (seven paired locations) and nearest trusted neighbour are reported beside it, without the disagreement check, which needs several neighbours |
| 7 | WMO's 0.5 K target | The 0.5 °C limit is a fixed choice of this study. It has no pass mark and does not follow later changes by WMO. The wording is checked in WMO's User Guide before submission |

**Effect of point 1 on mark 7, from Oklahoma.** Chance of passing mark 7 if a share of the 67 locations has no result (rough, it rests on eight station-years):

| Locations without a result | 0% | 3% | 5% | 10% |
| --- | --- | --- | --- | --- |
| Counted as waiting (confirmed) | 85% | 65% | 47% | 20% |
| Left out | 84% | 85% | 82% | 84% |

In Oklahoma, 13% of the neighbours were dropped as not stable. This left fewer than 3 in 4% of the groups of four and in none of the groups of five.

## Small definitions, needed by the code, confirmed 28 December 2026

| Subject | Definition |
| --- | --- |
| Marks 1, 5, 6 and 7 | Must be met for each case separately (just inside and just outside; 1.5 and 2 °C; accepted and rejected) |
| Paired location with one usable station | That station alone in marks 1, 2, 3, 5 and 6; the average of both in marks 4 and 7 |
| Failing paired location | Fails if either of its two stations fails; exact binomial interval |
| Partner station | Not used to decide which neighbours are trusted (as in development) |
| Tolerances reported without a pass mark | 0.5, 0.75, 1, 1.25, 1.5, 1.75 and 2 °C |
| Slow drift | Zero at the first hour of 2026, then even growth; one month is 730.5 hours |
| Sun-driven bias | Readings at 10, 11, ... 17 hours; local time is UTC plus longitude/15, rounded to the hour; 0.55 °C in spring and autumn |
| Daily checking | Start at each separate 45-day block, add one day at a time, stop at the first accept or reject |
| One faulty neighbour (new, no pass mark) | Every trusted neighbour in turn is made wrong by 1.5 °C, both signs, averaged. In development this was tested on Oklahoma only |

## Checksums (SHA-256)

| File | Checksum |
| --- | --- |
| `run_test.py` | `22603b157f4818ddb236f1ed4fe1bfc5e55178a984792e49b9c32a9b46d3b7c1` |
| `noaa_test_data_for_chat.zip` | `45a7711b997b3131b14feabacd0cfbb6372ec6ed86ce23d0fdaea24ec6399134` |
| `noaa_wide_test_part1.zip` | `3f96abda804bdbd78e4453ac75095472296faf18b291f457c5ccaee9fbfb92ab` |
| `noaa_wide_test_part2.zip` | `008ce327b8248a9fcccdf0cc15245e937e530a0e35147c17edff70a0eb719a44` |
| `noaa_wide_test_part3.zip` | `109a6c300aad25a65dadbca2c12342554654326a1ffd49ab2d92ded81aaf00cf` |
| `noaa_wide_test_part4.zip` | `3e18dccef0a2f162141f5843305e694526e514e0c61079bcd54e2c9063f02d32` |
| `noaa_data_for_chat.zip` (Oklahoma, development) | `283de40ea6e922293d444cedac90cde5421a1e03d33c56ca0cc82c9bf79d729f` |
