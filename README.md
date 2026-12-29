# How long must a weather station be compared before it can be judged?

Code, settings and rules of two tests. Each test had its rules and pass marks fixed in public before its data were used.

| Test | Rules | Fixed on | Data |
| --- | --- | --- | --- |
| First | `settings.md` | 28 December 2026 | 67 locations, judged in 2026 |
| Second | `second-test-rules.md` | 29 December 2026 | Old locations judged in 2023, new locations judged in 2023 to 2026 |

A correction of the first test is in `correction-first-test.md`. At 8 locations, one neighbour was the tested station itself. No answer to a pass mark changes.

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

## Correction of the first test

| File | What it is |
| --- | --- |
| `correction-first-test.md` | What went wrong, and both results side by side |
| `correction_first_test.py` | Repeats the first test without the 8 copies |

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
```

Data: NOAA USCRN hourly files (T_CALC) and GHCNh hourly files, packed as zip files with `stations_chosen.csv`.

## Safety

- Both tests stop unless their settings are frozen, the public address and date are filled in, and the SHA-256 checksums of the code and of the data files are right.
- An existing results folder is never overwritten.
- If the code has an error, only the error is corrected, and both results are reported.

Used with Python 3.13, numpy 2.5.3, pandas 3.0.5 and scipy 1.18.1.
