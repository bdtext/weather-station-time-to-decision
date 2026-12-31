# Exploratory calculations

Made after the second test. They change no rule, no setting and no official result. The scripts use the published `second_test.py` and `run_test.py` one folder up. The folder `results` holds what they wrote and printed.

| Script | What it calculates | In the paper | Data files |
| --- | --- | --- | --- |
| `numbers_in_the_text.py` | Numbers that follow from the official tables | Tables 3 and 4, Sections 4.1, 5.2 to 5.4, 6.3 and 7.2 | none |
| `budget.py` | Uncertainty budget, uncertainty against time | Table 6, Sections 6.1 and 6.2 | second test |
| `parts.py` | What holds the risk, and what each part contributes | Tables 5 and S5 | second test |
| `extra_checks.py` | A degrees of freedom, B old and new locations, C locations with many wrong decisions, D nearest and farthest neighbors, E neighbors from the past years only, F counting as a rival of the prediction, G distance, height and season, H gradient boosting | Sections 5.2, 5.4, 5.5, 6.3 and 7.4, Table S7 | second test |
| `later_checks.py` | A change of the mean difference from one year to the next, B wrong decisions by season and height, C predicted chance of rejecting 2 °C, D judged years and correlation of the windows, E part A with all complete neighbors, F a whole year of comparisons, G the median without the extra widening of its guard band, H one neighbor as the only reference, I the failed neighbor at Newton, J the plain comparison where nothing was rejected | Sections 3.6, 4.6, 5.2, 5.4, 5.5, 5.7, 7.1 and S4, note of Table 6 | A to D none, E to J second test |
| `textbook_and_advice.py` | K textbook formulas for the uncertainty in place of Eq. (4), L the advised comparison time, M answers and warnings by size of the error, N single numbers of Sections 5.2 and 5.3 | Sections 5.2 to 5.6 and 7.1, Tables 5, S6, S8 and S9 | the check of the neighbors in part K: second test; everything else: none |
| `risks_and_regions.py` | O the pass marks if states or regions are drawn for the intervals, P the predicted chance by size, with the locations without support, and in the first test, Q the guard band by comparison time, R how often the check of the neighbors acts, S other stated risks than 5%, T what the method answered where the plain comparison shows a change, U neighbors that report whole degrees C, V Camilla day by day | Sections 3.7, 3.8, 5.1 to 5.4, 5.7, 6.1, 6.2 and S8, Table S13 | O to R none, S to V second test |
| `handbook_rule.py` | The number of samples that a handbook of 1989 asks for two weather instruments side by side, applied to neighbors: W for the stations of the second test, X for Oklahoma, as the rules of the first test announce (`settings.md`) | Sections 5.5 and S4 | W second test, X Oklahoma |
| `counts_and_example.py` | Y locations that reach a chance of 50, 80 or 90% of a decision, by the predicted chance and by the observed share, Z the measurement capability index of JCGM 106, E the four steps of the method at one station (Holly Springs, Mississippi) | Sections 3.8, 5.3 and 7.1, Table 7 | none |
| `sensitivity.py` | Other settings, one at a time | Table S7 | second test |
| `seasons.py` | Wrong decisions by season | Section 5.2 | second test |
| `airport_stations.py` | Every neighbor judged as if it were the tested station | Section 5.7, Table S10 | second test |
| `cases.py` | The three stations named as examples | Section 5.7, Fig. 6 | second test |
| `real_cases.py` | Perryton and Stillwater | Section 5.8, Fig. 7 | Oklahoma |
| `night_and_season.py` | Uncertainty by hour, season and month | Section 6.3, Fig. 9b | second test |
| `clear_nights.py` | Clear against cloudy nights | Section 6.3, Fig. 9a | first test and weather columns |
| `independent-check/independent_ordinary.py` | Second program for the ordinary stations | Section 5.7 | second test |
| `independent-check/textbook_and_advice_again.py` | Second program for `textbook_and_advice.py`: guard band alone, advised comparison time, warnings | Tables S6, S8 and S9 | none |

`common.py` is shared by the scripts and is not run on its own.

```
python exploratory/numbers_in_the_text.py
python exploratory/counts_and_example.py
python exploratory/later_checks.py
python exploratory/later_checks.py KEEP_CLOSED_*.zip
python exploratory/textbook_and_advice.py
python exploratory/independent-check/textbook_and_advice_again.py
python exploratory/textbook_and_advice.py KEEP_CLOSED_*.zip
python exploratory/risks_and_regions.py
python exploratory/risks_and_regions.py KEEP_CLOSED_*.zip
python exploratory/handbook_rule.py KEEP_CLOSED_*.zip
python exploratory/handbook_rule.py --oklahoma noaa_data_for_chat.zip
python exploratory/budget.py KEEP_CLOSED_*.zip
python exploratory/real_cases.py noaa_data_for_chat.zip
python exploratory/clear_nights.py noaa_test_data_for_chat.zip noaa_wide_test_part*.zip --weather weather_2024_2026.zip
```

The other scripts are started like `budget.py`. New results go into the folder `my-exploratory-results`, so the given results stay as they are. `extra_checks.py` needs scikit-learn, and only for part H. With Linux the scripts use several processors; elsewhere they need more time. `later_checks.py` uses six processes everywhere and needs about three minutes with the data files. Without them it calculates parts A to D. `risks_and_regions.py` works in the same way and calculates parts O to R without data files.
