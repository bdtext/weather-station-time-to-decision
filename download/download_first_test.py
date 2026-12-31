"""Download the NOAA data of 60 locations of the first test, 2024 to 2026.

What it does
  1. Reads NOAA's list of US Climate Reference Network (USCRN) stations.
  2. Puts them in a fixed order that spreads the locations over the country.
     Only the map position is used, never the temperatures.
  3. Goes down that order until 60 locations are complete. A location counts
     when its USCRN station and at least 4 nearby GHCNh stations have a
     temperature for 80% of the hours in 2024, 2025 and 2026.
  4. Keeps only the columns the study needs. The big originals are deleted.
  5. Packs zip files of about 20 MB each.

It compares no stations with each other. The other 7 locations of the first
test and the Oklahoma files were downloaded before from the same NOAA folders;
the stations used there are listed below and are left out here.

  python download_first_test.py

Needs Python 3.8 or later, no extra packages. It can be stopped and started
again: finished files are not downloaded twice.
"""
import csv
import datetime as dt
import gzip
import io
import math
import os
import re
import sys
import time
import urllib.error
import urllib.request
import zipfile
import zlib
from concurrent.futures import ThreadPoolExecutor

# ---- Settings you can change ------------------------------------------------
LOCATIONS = 60        # how many locations to collect
AT_ONCE = 4           # downloads at the same time (use 1 or 2 if NOAA refuses)
OUT = "noaa_wide_test_data"           # folder that will be created
ZIP = "noaa_wide_test_part{}.zip"     # names of the zip files
ZIP_MB = 20                           # start a new zip file at this size
# ---- Study rules -------------------------------------------------------------
YEARS = [2024, 2025, 2026]
LAST_HOUR = dt.datetime(2026, 12, 21, 18)   # 2026 is judged up to here
MAX_KM = 150          # how far away a GHCNh neighbour may be
NEIGHBOURS = 5        # neighbours to keep for each location
MIN_NEIGHBOURS = 4    # a location with fewer is skipped
MAX_TRIES = 15        # nearest stations tried before a location is skipped
MIN_COVER = 80        # percent of hours needed in every year
# -----------------------------------------------------------------------------

NCEI = os.environ.get("NCEI_BASE", "https://www.ncei.noaa.gov")
CRN = NCEI + "/pub/data/uscrn/products"
GHCNH = NCEI + "/oa/global-historical-climatology-network/hourly"
BAD_CODES = {"2", "3", "4", "6", "7", "A"}

# USCRN stations already used: Oklahoma and the first 7 test locations
USED_CRN = {
    "OK_Goodwell_2_E", "OK_Goodwell_2_SE", "OK_Stillwater_2_W",
    "OK_Stillwater_5_WNW", "AL_Selma_13_WNW", "AL_Selma_6_SSE",
    "GA_Newton_11_SW", "GA_Newton_8_W", "MT_Wolf_Point_29_ENE",
    "MT_Wolf_Point_34_NE", "NC_Asheville_13_S", "NC_Asheville_8_SSW",
    "NE_Lincoln_11_SW", "NE_Lincoln_8_ENE", "NH_Durham_2_N",
    "NH_Durham_2_SSW", "RI_Kingston_1_NW", "RI_Kingston_1_W"}
# GHCNh neighbours already used there
USED_GHCNH = set("""
USW00003965 USW00053993 USW00053913 USW00053936 USW00013969 USW00053986
USW00000212 USW00013909 USI0000KHSD USW00003954 USW00003030 USW00093076
USI0000KE42 USI0000KHQG USW00023020 USW00003045 USW00003070 USW00000213
USW00003024 USI0000KSEM USI0000K1A9 USW00063893 USW00013895 USW00013821
USW00063874 USI0000KCXU USW00053882 USW00013869 USW00063835 USW00000267
USW00053817 USW00094017 USI0000KPWD CAN040318MN CAN04036844 USW00094028
USW00094099 USW00003812 USW00053890 USI0000K24A USW00013886 USW00003870
USW00000271 USW00014939 USW00000323 USW00094947 USW00004992 USW00000470
USW00014949 USW00004743 USW00054791 USW00064709 USW00014710 USW00014745
USW00094723 USW00054752 USW00014787 USW00014794 USW00014765 USW00094793
USW00014707
""".split())
# 12 airports that belong to another study and are left out here (latitude, longitude)
OTHER_STUDY = [(42.361, -71.010), (42.271, -71.873), (41.723, -71.432),
          (41.937, -72.682), (40.639, -73.764), (40.779, -73.880),
          (40.683, -74.169), (40.794, -73.102), (41.164, -73.127),
          (42.747, -73.799), (41.333, -75.723), (41.062, -73.705)]


def fetch(url, path, tries=5):
    """Download url to path. True = ready, False = NOAA has no such file."""
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return True
    part = path + ".part"
    for attempt in range(1, tries + 1):
        try:
            ask = urllib.request.Request(url, headers={"Accept-Encoding": "gzip"})
            with urllib.request.urlopen(ask, timeout=90) as r:
                want = r.headers.get("Content-Length")
                packed = r.headers.get("Content-Encoding", "").lower() == "gzip"
                unpack = zlib.decompressobj(31) if packed else None
                got = 0
                with open(part, "wb") as f:
                    while True:
                        block = r.read(1 << 16)
                        if not block:
                            break
                        got += len(block)
                        f.write(unpack.decompress(block) if packed else block)
                    if packed:
                        f.write(unpack.flush())
            if (want and int(want) != got) or (packed and not unpack.eof):
                raise OSError("download was cut off")
            with open(part, "rb") as f:
                page = f.read(1) == b"<"     # a web page instead of data
            if page:
                os.remove(part)
                return False
            os.replace(part, path)
            return True
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):   # some NOAA folders answer 403 for "no such file"
                return False
            problem = e
        except (OSError, zlib.error) as e:   # includes URLError, timeouts, resets
            problem = e
        if attempt > 1:
            print(f"      try {attempt} of {tries} failed: {problem}")
        if attempt < tries:
            time.sleep(4 * attempt)
    raise SystemExit(f"\nCould not download:\n  {url}\n"
                     "Check the connection and run the script again. "
                     "It continues where it stopped.")


def km(lat1, lon1, lat2, lon2):
    a, b = math.radians(lat1), math.radians(lat2)
    h = (math.sin((b - a) / 2) ** 2 + math.cos(a) * math.cos(b)
         * math.sin(math.radians(lon2 - lon1) / 2) ** 2)
    return 12742 * math.asin(math.sqrt(h))


def hours_in(year):
    end = min(dt.datetime(year, 12, 31, 23), LAST_HOUR)
    return int((end - dt.datetime(year, 1, 1)).total_seconds() // 3600) + 1


def read_crn_list(path):
    """Return every USCRN and regional station as a dictionary."""
    out = []
    with open(path, encoding="utf-8", errors="replace", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            r = {(k or "").strip(): (v or "").strip()
                 for k, v in r.items() if not isinstance(v, list)}
            try:
                lat, lon = float(r["LATITUDE"]), float(r["LONGITUDE"])
            except (KeyError, ValueError):
                continue
            feet = r.get("ELEVATION", "")
            out.append({
                "name": "_".join((r["STATE"], r["LOCATION"], r["VECTOR"])
                                 ).replace(" ", "_"),
                "lat": lat, "lon": lon,
                "elev": round(float(feet) * 0.3048, 1) if feet else "",
                "use": (r["COUNTRY"] == "US" and r["STATE"] not in ("AK", "HI")
                        and r["NETWORK"] == "USCRN"
                        and r["STATUS"] == "Commissioned"
                        and r["OPERATION"] == "Operational")})
    if sum(s["use"] for s in out) < LOCATIONS:
        raise SystemExit(f"The USCRN list could not be read as expected: {path}")
    return out


def spread_order(crn):
    """Order the unused stations: each next one is the farthest from all others
    already used or chosen. The result depends on positions only."""
    near = [s for s in crn if s["name"] in USED_CRN]
    if len(near) != len(USED_CRN):
        raise SystemExit("Some stations used earlier are missing from NOAA's list.")
    left = sorted((s for s in crn if s["use"] and s["name"] not in USED_CRN),
                  key=lambda s: s["name"])
    gap = [min(km(s["lat"], s["lon"], u["lat"], u["lon"]) for u in near)
           for s in left]
    order = []
    while left:
        i = max(range(len(left)), key=lambda j: gap[j])
        s = left.pop(i)
        gap.pop(i)
        order.append(s)
        gap = [min(g, km(s["lat"], s["lon"], t["lat"], t["lon"]))
               for g, t in zip(gap, left)]
    return order


def read_ghcnh_list(path):
    """Return [(id, lat, lon, name)]; accepts spaced or comma-separated lists."""
    raw = open(path, "rb").read()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    row = re.compile(r"^\s*\"?([A-Z]{2}[A-Z0-9_\-]{9})\"?[\s,]+(-?\d+\.\d+)[\s,]+"
                     r"(-?\d+\.\d+)[\s,]+(-?\d+(?:\.\d+)?)?[\s,]*(.*)$")
    out = []
    for line in raw.decode("utf-8", "replace").splitlines():
        m = row.match(line)
        if m:
            name = re.sub(r"[\s,]+", " ", m.group(5)).strip()
            out.append((m.group(1), float(m.group(2)), float(m.group(3)), name))
    if not out:
        raise SystemExit(f"Could not read the station list: {path}")
    return out


def finished(small):
    """Return (percent of hours, elevation, path) if this file is ready."""
    if os.path.exists(small) and os.path.exists(small + ".info"):
        p = open(small + ".info", encoding="utf-8").read().split()
        return float(p[0]), p[1] if len(p) > 1 else "", small
    return None


def finish(small, percent, height=""):
    with open(small + ".info", "w", encoding="utf-8") as f:
        f.write(f"{percent:.1f} {height}")
    os.replace(small + ".part", small)
    return round(percent, 1), height, small


def get_crn(name, year):
    fn = f"CRNH0203-{year}-{name}.txt"
    small = os.path.join(OUT, "uscrn", fn)
    done = finished(small)
    if done:
        return done
    raw = small + ".raw"
    if not fetch(f"{CRN}/hourly02/{year}/{fn}", raw):
        return None
    hours = set()
    with open(raw, encoding="latin-1") as f, \
            open(small + ".part", "w", encoding="utf-8") as out:
        out.write("UTC_DATE|UTC_TIME|T_CALC|T_HR_AVG\n")
        for line in f:
            p = line.split()
            if "\0" in line or len(p) < 10:     # damaged line
                continue
            out.write("|".join((p[1], p[2], p[8], p[9])) + "\n")
            t = dt.datetime.strptime(p[1] + p[2], "%Y%m%d%H%M")
            if t.year == year and t <= LAST_HOUR and float(p[8]) > -9000:
                hours.add(t)
    os.remove(raw)
    return finish(small, 100 * len(hours) / hours_in(year))


def get_ghcnh(sid, year):
    name = f"GHCNh_{sid}_{year}"
    small = os.path.join(OUT, "ghcnh", name + ".txt")
    done = finished(small)
    if done:
        return done
    raw = small + ".raw"
    if not fetch(f"{GHCNH}/access/by-year/{year}/psv/{name}.psv", raw):
        return None
    keep = ("DATE", "temperature", "temperature_Quality_Code",
            "temperature_Source_Code", "dew_point_temperature")
    hours, height = set(), ""
    with open(raw, encoding="utf-8", errors="replace", newline="") as f:
        rows = csv.reader((x.replace("\0", "") for x in f), delimiter="|",
                          quoting=csv.QUOTE_NONE)
        head = [h.strip().strip('"') for h in next(rows, [])]
        if any(k not in head for k in keep):
            raise SystemExit(f"\nThe file layout has changed: {raw}")
        cols = [head.index(k) for k in keep]
        elev = head.index("ELEVATION") if "ELEVATION" in head else None
        with open(small + ".part", "w", encoding="utf-8") as out:
            out.write("|".join(keep) + "\n")
            for r in rows:
                if len(r) <= max(cols) or not r[cols[1]].strip():
                    continue
                if not height and elev is not None:
                    height = r[elev].strip()
                out.write("|".join(r[i].strip() for i in cols) + "\n")
                if r[cols[2]].strip() in BAD_CODES:
                    continue
                try:
                    t = dt.datetime.strptime(r[cols[0]].strip()[:16],
                                             "%Y-%m-%dT%H:%M")
                except ValueError:
                    continue
                # a reading counts for an hour when it is within 15 minutes
                if t.minute <= 15 or t.minute >= 45:
                    h = t.replace(minute=0) + dt.timedelta(hours=t.minute >= 45)
                    if h.year == year and h <= LAST_HOUR:
                        hours.add(h)
    os.remove(raw)
    return finish(small, 100 * len(hours) / hours_in(year), height)


def good(files):
    return all(f is not None and f[0] >= MIN_COVER for f in files)


def find_neighbours(pool, near):
    """Go through the nearest stations in order and keep the complete ones."""
    kept, near = [], near[:MAX_TRIES]
    while near and len(kept) < NEIGHBOURS:
        batch, near = near[:NEIGHBOURS - len(kept)], near[NEIGHBOURS - len(kept):]
        # newest year first: it fails most often, which saves downloads
        new = list(pool.map(lambda s: get_ghcnh(s[1], YEARS[-1]), batch))
        batch = [(s, f) for s, f in zip(batch, new) if good([f])]
        jobs = [(s[1], y) for s, _ in batch for y in YEARS[:-1]]
        old = list(pool.map(lambda j: get_ghcnh(*j), jobs))
        n = len(YEARS) - 1
        for i, (s, f) in enumerate(batch):
            files = old[i * n:(i + 1) * n] + [f]
            if good(files):
                kept.append((s, files))
    return kept


def pack(chosen, log):
    """Write the zip files; every part has the full station table."""
    table = io.StringIO()
    wr = csv.writer(table, lineterminator="\n")
    wr.writerow(["area", "station_id", "name", "lat", "lon", "elevation_m",
                 "km_to_uscrn"] + [f"hours_pct_{y}" for y in YEARS])
    for s, crn, kept in chosen:
        wr.writerow([s["name"], s["name"], "USCRN", s["lat"], s["lon"],
                     s["elev"], 0] + [f[0] for f in crn])
        for (d, sid, lat, lon, name), files in kept:
            wr.writerow([s["name"], sid, name, lat, lon, files[0][1],
                         round(d, 1)] + [f[0] for f in files])
    skipped = io.StringIO()
    wr = csv.writer(skipped, lineterminator="\n")
    wr.writerow(["order", "location", "result"])
    wr.writerows(log)

    parts, z = [], None
    for s, crn, kept in chosen:
        if z is None or z.fp.tell() > ZIP_MB * 1e6:
            if z:
                z.close()
            parts.append(ZIP.format(len(parts) + 1))
            z = zipfile.ZipFile(parts[-1], "w", zipfile.ZIP_DEFLATED,
                                compresslevel=9)
            z.writestr("stations_chosen.csv", table.getvalue())
            z.writestr("locations_log.csv", skipped.getvalue())
        for f in crn:
            z.write(f[2], "uscrn/" + os.path.basename(f[2]))
        for _, files in kept:
            for f in files:
                z.write(f[2], "ghcnh/" + os.path.basename(f[2]))
    z.close()
    return parts


def main():
    for d in ("uscrn", "ghcnh"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    start = time.time()

    print("1. Station lists")
    a = os.path.join(OUT, "uscrn-stations.tsv")
    b = os.path.join(OUT, "ghcnh-station-list.txt")
    if not (fetch(f"{CRN}/stations.tsv", a)
            and fetch(f"{GHCNH}/doc/ghcnh-station-list.txt", b)):
        raise SystemExit("A NOAA station list has moved.")
    crn = read_crn_list(a)
    order = spread_order(crn)
    # leave out stations used before, the airports of the other study, and the
    # USCRN stations themselves, which GHCNh lists again
    free = [s for s in read_ghcnh_list(b) if s[0] not in USED_GHCNH
            and not any(abs(s[1] - p[0]) < .05 and km(s[1], s[2], *p) < 3
                        for p in OTHER_STUDY)
            and not any(abs(s[1] - c["lat"]) < .02
                        and km(s[1], s[2], c["lat"], c["lon"]) < 1 for c in crn)]
    print(f"   {len(order)} unused USCRN stations, {len(free)} GHCNh stations")

    print(f"2. Downloading {LOCATIONS} locations (this is the slow part)")
    chosen, log, taken = [], [], set()
    with ThreadPoolExecutor(max_workers=AT_ONCE) as pool:
        for number, s in enumerate(order, 1):
            if len(chosen) == LOCATIONS:
                break
            files = list(pool.map(lambda y: get_crn(s["name"], y), YEARS))
            if not good(files):
                log.append((number, s["name"], "skipped: USCRN data incomplete"))
                print(f"   skip  {s['name']}: USCRN data incomplete")
                continue
            near = sorted((km(g[1], g[2], s["lat"], s["lon"]), *g) for g in free
                          if g[0] not in taken and abs(g[1] - s["lat"]) < 1.5)
            near = [g for g in near if g[0] <= MAX_KM]
            kept = find_neighbours(pool, near)
            if len(kept) < MIN_NEIGHBOURS:
                log.append((number, s["name"],
                            f"skipped: only {len(kept)} complete neighbours"))
                print(f"   skip  {s['name']}: only {len(kept)} complete neighbours")
                continue
            chosen.append((s, files, kept))
            taken.update(k[0][1] for k in kept)
            log.append((number, s["name"], f"chosen: {len(kept)} neighbours"))
            print(f"   {len(chosen):2d} of {LOCATIONS}  {s['name']}: "
                  f"{len(kept)} neighbours, up to {kept[-1][0][0]:.0f} km  "
                  f"({(time.time() - start) / 60:.0f} min)")
    if not chosen:
        raise SystemExit("No location was complete.")

    print("3. Packing the zip files")
    parts = pack(chosen, log)
    print(f"\nDone. {len(chosen)} locations and "
          f"{sum(len(c[2]) for c in chosen)} neighbours.")
    if len(chosen) < LOCATIONS:
        print(f"Only {len(chosen)} of {LOCATIONS} locations were complete.")
    print("Zip files:")
    for p in parts:
        print(f"  {os.path.abspath(p)} ({os.path.getsize(p) / 1e6:.1f} MB)")


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit("\nStopped. Run it again to continue.")
