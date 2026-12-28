# How long must a weather station be compared before it can be judged?

Final test code and settings for the study. The settings and pass marks were frozen on 28 December 2026, before the test on the 67 locations was run.

| File | What it is |
| --- | --- |
| `settings.md` | Settings, pass marks and definitions, for reading |
| `settings.json` | The same values, read by the code |
| `run_test.py` | The test code: reading, method, baselines, pass marks, report |
| `check_oklahoma.py` | Checks the code on the Oklahoma development data |
| `oklahoma_reference.csv` | Oklahoma results of the development scripts, used by the check |
| `oklahoma-check.txt` | Output of the check, 28 December 2026 |
| `test-files-completeness.txt` | Share of hours and longest gap of every test station; no station is compared with another |

## Use

```
pip install -r requirements.txt
python check_oklahoma.py noaa_data_for_chat.zip          # about one minute
python run_test.py check-files DATA.zip [DATA.zip ...]    # completeness only, compares no stations
python run_test.py run DATA.zip [DATA.zip ...] --out results
```

Data: NOAA USCRN hourly files (T_CALC) and GHCNh hourly files, packed as zip files with `stations_chosen.csv`.

## Safety

- For any station outside Oklahoma, `run` stops unless the settings file has the status FROZEN, a public address and date, and the right SHA-256 checksums of the code and of all five test files.
- An existing results folder is never overwritten.
- If the code has an error, only the error is corrected, and both results are reported.

Used with Python 3.13, numpy 2.5.3, pandas 3.0.5 and scipy 1.18.1.
