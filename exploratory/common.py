"""Shared by the exploratory scripts: finds the published test code one folder up, reads the official tables, runs jobs in parallel."""
import glob
import multiprocessing
import os
import sys
import zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")             # one thread per process; several would slow each other down
ROOT = Path(__file__).resolve().parents[1]                  # folder with second_test.py, run_test.py and their settings
sys.path.insert(0, str(ROOT))
import pandas as pd
import second_test as t2                                    # published code of the second test, used unchanged

RESULTS = ROOT / "results-second-test"                      # official results
NEW = "my-exploratory-results"                              # where the scripts write, so that the given results stay as they are


def table(name, folder=None):
    """Official table of the second test: NAME.csv in the folder, or in its tables.zip."""
    folder = Path(folder or RESULTS)
    if (folder / f"{name}.csv").exists():
        return pd.read_csv(folder / f"{name}.csv")
    with zipfile.ZipFile(folder / "tables.zip") as z:
        return pd.read_csv(z.open(f"{name}.csv"))


def files(patterns):
    """All data files; a pattern such as KEEP_CLOSED_*.zip is allowed."""
    found = sorted(z for p in patterns for z in glob.glob(p))
    if not found:
        raise SystemExit("No data file found.")
    return found


def parallel(function, jobs):
    """Results of function for every job. Several processes where they can share the loaded data (Linux), otherwise one after the other."""
    jobs = list(jobs)
    if sys.platform.startswith("linux") and (os.cpu_count() or 1) > 1:
        with ProcessPoolExecutor(min(8, os.cpu_count()), mp_context=multiprocessing.get_context("fork")) as ex:
            return list(ex.map(function, jobs, chunksize=4))
    return [function(j) for j in jobs]
