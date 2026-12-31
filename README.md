# How long must a weather station be compared before it can be judged?

Code, settings and rules of two tests. Each test had its rules and pass marks fixed in public before its data were used.

| Test | Rules | Fixed on | Data |
| --- | --- | --- | --- |
| First | `settings.md` | 28 December 2026 | 67 locations, judged in 2026 |
| Second | `second-test-rules.md` | 29 December 2026 | Old locations judged in 2023, new locations judged in 2023 to 2026 |

Each test has a correction. No answer to a pass mark changes.

- First test (`correction-first-test.md`): at 8 locations, one neighbour was the tested station itself.
- Second test (`correction-second-test.md`): the code did not count the gaps of the tested station as missing hours, as the rules say.

## Results

Each test ran once with the public code. The first author repeated both on a second computer and got the same marks.

| | First test | Second test |
| --- | --- | --- |
| Run | 29 December 2026, commit `d389f05` | 29 December 2026, commit `05c6cb0` |
| Pass marks | 1 to 6 met, 7 (useful) not met | all five met |
| Wrong decisions, 14 days, just inside and just outside ±1 °C | 1.2% and 0.8% | 3.5% and 2.6% |
| Healthy stations accepted, 14 days | 32.2% (without the copies 28.3%) | 52.3% |
| Errors of 2 °C rejected, 14 days | 50.8% (without the copies 47.3%) | 70.0% |
| Folder | `results-first-test` | `results-second-test` |

At the 21 new locations alone, the second test accepted 48.4% of the healthy 30-day windows (95% interval 34.7 to 62.3%), against 59.5% (52.1 to 66.7%) for all 87 locations. In 16 of the 76 station-years at the new locations, fewer than 3 neighbours could be trusted. The pass mark holds for all locations together.

## Files of the first test (frozen, not changed)

| File | What it is |
| --- | --- |
| `settings.md` | Settings, pass marks and definitions, for reading |
| `settings.json` | The same values, read by the code |
| `run_test.py` | The test code: reading, method, baselines, pass marks, report |
| `check_oklahoma.py` | Checks the code on the Oklahoma development data |
| `oklahoma_reference.csv` | Oklahoma results of the development scripts, used by the check |
| `oklahoma-check.txt` | Output of the check, 28 December 2026 |
| `test-files-completeness.txt` | Share of hours and longest gap of every test station; no station is compared with another |

## Files of the second test

| File | What it is |
| --- | --- |
| `second-test-rules.md` | Data, method, settings and pass marks, for reading |
| `second_settings.json` | The same values, read by the code |
| `second_test.py` | The test code. It uses `run_test.py` and `settings.json` unchanged |
| `closed_files.csv` | SHA-256 checksum of every closed data file |
| `closed_stations.csv` | Stations of the closed files, with their share of hours |
| `closed_locations_log.csv` | Every location that was tried, and why some were left out |
| `closed_new_locations_2024_2026.csv` | Share of hours of the new locations in 2024 to 2026 |
| `open-data-judged-2026.md`, `open-data-judged-2024.md` | Results of the same code on the data of the first test (development, not a test) |

## Corrections

Made after the tests. The official results stay as they are.

| File | What it is |
| --- | --- |
| `correction-first-test.md`, `correction-second-test.md` | What went wrong, and both results side by side |
| `correction_first_test.py` | Repeats the first test without the 8 copies |
| `correction_second_test.py` | Repeats the second test with all gaps counted as missing hours |

## Files of the results

| File | What it is |
| --- | --- |
| `report.md`, `marks.json` | The official result |
| `marks-second-computer.json` | The marks from the repeat on the second computer |
| `tables.zip` | All result tables |
| `report-without-copies.md`, `marks-without-copies.json`, `tables-without-copies.zip` | First test without the 8 copies |
| `report-without-Providence.md`, `report-without-Selma-6-SSE.md`, and their marks | First test: the two repeats that `settings.md` names. They were part of the official run |
| `stations.csv`, `told.csv` | Second test: every station and judged year, and its told chance |
| `second-test-files-completeness.txt` | Share of hours of every station of the second test |
| `independent-check` | Second test: a separately written calculation and its comparison with the official result |
| Folder `results-second-test-corrected` | Second test with all gaps counted: report, marks, tables, and the list of the windows that are left out |

## Files of the paper

Added after both tests. They change no rule and no official result.

| Folder | What it is |
| --- | --- |
| `exploratory` | Calculations made after the second test, with their results. Its README says which script belongs to which table |
| `figures` | Numbers behind the plots of the paper, the Veusz projects, and the source of the method diagram |
| `download` | Programs that get the data from NOAA |

## Use

```
pip install -r requirements.txt

# first test
python check_oklahoma.py noaa_data_for_chat.zip          # about one minute
python run_test.py check-files DATA.zip [DATA.zip ...]    # completeness only, compares no stations
python run_test.py run DATA.zip [DATA.zip ...] --out results
python correction_first_test.py DATA.zip [DATA.zip ...] --out results-without-copies

# second test
python second_test.py open-data DATA.zip [DATA.zip ...] --out open-data          # data of the first test
python second_test.py check-files KEEP_CLOSED.zip [KEEP_CLOSED.zip ...]          # compares no stations
python second_test.py run KEEP_CLOSED.zip [KEEP_CLOSED.zip ...] --out second-test-results
python correction_second_test.py KEEP_CLOSED.zip [KEEP_CLOSED.zip ...] --out results-with-all-gaps
```

Data: NOAA USCRN hourly files (T_CALC) and GHCNh hourly files, packed as zip files with `stations_chosen.csv`.

## Safety

- Both tests stop unless their settings are frozen, the public address and date are filled in, and the SHA-256 checksums of the code and of the data files are right.
- An existing results folder is never overwritten.
- If the code has an error, only the error is corrected, and both results are reported.

Used with Python 3.13, numpy 2.5.3, pandas 3.0.5 and scipy 1.18.1.
