# Figures

| Place | What it is |
| --- | --- |
| `data` | One table for each plot. `states.csv`: borders of the states from the US Census Bureau, taken from the package us-atlas (`states-10m.json`) and moved to the map projection of Fig. 2 |
| `veusz` | One Veusz project for each plot, as in the paper. Each one holds its own data and opens without other files. The final format was set by hand in Veusz 4.2.1 |
| `export_data.py` | Makes the tables again from the official tables and the exploratory results |
| `make_plots.py` | Draws the plots from the tables in their first format, before the work by hand. The numbers are the same. It needs Veusz 3.6.2 |
| `Figure_1.tex` | Source of the method diagram |

| Figure | Tables |
| --- | --- |
| 2 | `map.csv`, `states.csv` |
| 3 | `errors.csv` |
| 4a, 4b | `days_accept.csv`, `days_reject.csv` |
| 5a, 5b | `told_groups.csv`, `told_single.csv`; `told_u.csv`, `told_line.csv` |
| 6a, 6b | `cape_canaveral.csv`, `charlottesville.csv` |
| 7a, 7b | `perryton.csv`, `stillwater_05.csv` |
| 8 | `time.csv` |
| 9a, 9b | `nights.csv`, `month.csv` |
