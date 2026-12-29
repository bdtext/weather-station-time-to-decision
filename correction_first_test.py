"""Correction of the first test: the same calculation without the copies of the tested stations.

NOAA lists the USCRN stations a second time in GHCNh, under the letters USW and their WBAN number. At 8 of the 67
locations such a second listing had been chosen as a neighbour, so the tested station was compared with itself.
This script leaves these 8 neighbours out and repeats the first test. The frozen code (run_test.py), the settings
(settings.json) and the official result are not changed.

  python correction_first_test.py DATA.zip [DATA.zip ...] --out RESULTS

DATA.zip: the five data files of the first test. Keep run_test.py and settings.json in the same folder.
"""
import argparse
import glob
import json
from pathlib import Path

import run_test as first

COPIES = {"CA_Fallbrook_5_NE": "USW00053151", "CA_Santa_Barbara_11_W": "USW00053152", "CA_Yosemite_Village_12_W": "USW00053150",
          "GA_Brunswick_23_S": "USW00063856", "MT_Dillon_18_WSW": "USW00004137", "PA_Avondale_2_N": "USW00003761",
          "SD_Pierre_24_S": "USW00094085", "TX_Palestine_6_WNW": "USW00053968"}

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("zips", nargs="+", type=Path)
p.add_argument("--out", type=Path, required=True)
a = p.parse_args()
if a.out.exists():
    raise SystemExit("Give a new folder with --out. Results are never overwritten.")
S = json.loads((Path(__file__).resolve().parent / "settings.json").read_text(encoding="utf-8"))
data = first.Data([Path(q) for z in a.zips for q in (sorted(glob.glob(str(z))) or [str(z)])], S)      # Windows does not expand *.zip itself
for location, copy in COPIES.items():
    near = data.locations[location]["neighbours"]
    same = abs(data.T[data.locations[location]["targets"][0]] - data.T[copy])
    same = same[same == same]
    print(f"{location}: {copy} shows the same value in {100 * (same < 0.06).mean():.0f}% of the common hours")
    near.remove(copy)
first.save(a.out, *first.summarise(first.run(data, first.units_of(data, S), S), S), S,
           "First test without the eight copies of the tested stations (correction, not the official result)")
print((a.out / "report.md").read_text(encoding="utf-8").split("\n## ")[0])
