# Correction of the second test

30 December 2026

The code of the second test counted the missing hours of a window in another way than its published rules. This was found after the test. No answer to a pass mark changes.

## What went wrong

The rules (`second-test-rules.md`) say: "As in the first test: nearest report within 15 minutes; no overlap of windows; a window needs 80% of its hours and 80% complete days". In the first test, an hour was missing if the tested station had no reading or if too few neighbours reported. `second_test.py` counts an hour as missing only if too few neighbours report. A gap of the tested station itself does not count, and neither does a gap of a neighbour that is checked against the others. The mean difference of such a window is calculated correctly, but it can rest on fewer hours than the rules ask for.

The second program (`results-second-test/independent-check`) reads the rule in the same way. The comparison of the two programs could therefore not show the mistake.

## How many windows it concerns

3,397 of the 14-day windows could be judged in the official result. With all gaps counted, it is 3,364. The other 33 windows belong to 19 station-years. In 31 of them, there is no mean difference any more: in 17 the station has less than 80% of its hours, in 7 of these less than half (the lowest share is 16%). In the other 14, the gaps of the station and of its neighbours together leave too few hours or too few complete days. In the last two of the 33, the station can no longer be compared without a suspicious neighbour. `results-second-test-corrected/windows-left-out.csv` lists the 31 windows.

## Effect on the result

The official result stays as it is. The second column is the same calculation with all gaps counted, those of the tested station and those of every neighbour that is checked.

| Mark | Question | Official result | With all gaps counted | Met |
| --- | --- | --- | --- | --- |
| Main 1 | Are wrong decisions rare? (14 days) | 3.5% (2.7 to 4.3); 2.6% (1.9 to 3.4) | 3.6% (2.9 to 4.5); 2.8% (2.1 to 3.5) | yes, both |
| Main 2 | Does it decide more often than the first method with the same guard band? (14 days) | 16.0 points (11.2 to 21.0); 11.5 (8.5 to 14.5) | 15.5 points (10.9 to 20.3); 10.9 (8.0 to 13.9) | yes, both |
| 3 | Is one wrong neighbour harmless? (14 days) | 3.6% (3.0 to 4.2); 2.2% (1.7 to 2.8) | 4.0% (3.4 to 4.7); 2.5% (2.0 to 3.1) | yes, both |
| 4 | Is it useful? (30 days) | 59.5% (52.1 to 66.7); 74.6% (69.1 to 79.8) | 58.0% (50.6 to 65.2); 73.3% (67.8 to 78.4) | yes, both |
| 5 | Is the chance of a decision told correctly in advance? (14 days) | 9.6 points (7.5 to 11.9) | 9.8 points (7.7 to 12.2) | yes, both |

After 14 days, 51.8% of the healthy windows are accepted instead of 52.3%, and 69.4% of the errors of 2 °C are rejected instead of 70.0%. The folder `results-second-test-corrected` holds the full report and all tables.

If only the gaps of the tested station are counted, and not those of the neighbours that are checked, all marks are met as well: 3.5% (2.8 to 4.3) and 2.7% (2.0 to 3.4); 15.5 points (10.8 to 20.3) and 10.9 (8.0 to 13.9); 3.6% (3.0 to 4.2) and 2.2% (1.7 to 2.7); 57.8% (50.4 to 65.0) and 73.1% (67.6 to 78.3); 9.8 points (7.7 to 12.1).

## How to repeat it

```
python correction_second_test.py KEEP_CLOSED_*.zip --out results-with-all-gaps
python correction_second_test.py KEEP_CLOSED_*.zip --out results-with-the-gaps-of-the-tested-station --only-tested-station
```

`correction_second_test.py` uses `second_test.py`, `run_test.py` and the settings unchanged. Only the count of the missing hours is different.
