# Data from NOAA

| Program | What it gets |
| --- | --- |
| `download_second_test.py` | All data files of the second test (`KEEP_CLOSED_*.zip`) and the weather columns for Fig. 9a (`weather_2024_2026.zip`) |
| `download_first_test.py` | 60 of the 67 locations of the first test (`noaa_wide_test_part*.zip`) |

The other 7 locations of the first test (`noaa_test_data_for_chat.zip`) and the Oklahoma files (`noaa_data_for_chat.zip`) were downloaded before from the same NOAA folders. `download_second_test.py` lists their stations.

The programs choose the stations by position and completeness only. They read the temperatures to count the hours and compare no stations with each other. Twelve airports that belong to another study are not chosen as neighbors; their positions stand in the programs. One of them, Providence (`USW00014765`), is a neighbor all the same, because the stations of the location Kingston had been chosen before.

NOAA adds data to its files and may correct them. A new download can therefore differ from the files that were used. For the second test, `closed_files.csv` shows it: it holds the checksum of every file.

Here, only comments, messages and file names were changed for readers, and helpers for a repeated start on the first author's computer were taken out. The choice of the stations and the handling of the files are the same as in the programs that were used.
