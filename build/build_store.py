#!/usr/bin/env python
"""Build time-series-optimized Zarr stores from NASA NEX-GDDP-CMIP6 v2.0.

Reads the public NetCDF files in s3://nex-gddp-cmip6 over HTTPS (no AWS account needed) and
writes, for one model and scenario, one store per variable:

    <out>/daily/<model>/<scenario>/<variable>.zarr     daily values, lossless, chunked along time
    <out>/monthly/<model>/<scenario>/<variable>.zarr   monthly means of the daily values

Example (the sample in this repository):

    python build/build_store.py --model ACCESS-CM2 --scenario ssp245 --years 2041-2045 \
        --variables tasmax tasmin pr --bbox 45 50 -125 -120 --out sample --workdir work --verify

Without --bbox the whole grid is written. A full global store holds about 11 years of one
variable in memory while it is written (about 14 GB), so use a machine with 32 GB or more.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import datetime as dt
import json
import re
import shutil
import sys
import time
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import cftime
import numpy as np
import requests
import xarray as xr
import zarr
from zarr.codecs import BloscCodec

# Ocean cells are all-NaN, so their monthly mean is NaN by design
warnings.filterwarnings("ignore", message="Mean of empty slice")
# zarr-python's consolidated metadata for format 3 is an extension; xarray and zarr-python read it
warnings.filterwarnings("ignore", message="Consolidated metadata is currently not part")

SOURCE_URL = "https://nex-gddp-cmip6.s3.us-west-2.amazonaws.com/"
S3_NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"

# Layout. Daily: each chunk holds about ten years of daily values for a 5 x 5 cell tile
# (1.25 degrees); chunks are grouped into shards of 60 x 120 cells (15 x 30 degrees), so a
# global store has 120 objects per ten years while each chunk can still be read on its own.
TIME_CHUNK = {  # days in ten years for each CF calendar
    "standard": 3653, "gregorian": 3653, "proleptic_gregorian": 3653, "julian": 3653,
    "noleap": 3650, "365_day": 3650, "all_leap": 3660, "366_day": 3660, "360_day": 3600,
}
TILE = 5
SHARD_LAT, SHARD_LON = 60, 120
MONTHLY_TILE = 10
COMPRESSORS = (BloscCodec(cname="zstd", clevel=5, shuffle="shuffle"),)
DATASET_NAME = "NEX-GDDP-CMIP6 Time-Series Zarr"
CITATION = ("Thrasher, B., Wang, W., Michaelis, A. et al. NASA Global Daily Downscaled Projections, "
            "CMIP6. Sci Data 9, 262 (2022). https://doi.org/10.1038/s41597-022-01393-4")


def log(msg: str) -> None:
    print(f"{dt.datetime.now():%H:%M:%S} {msg}", flush=True)


# ----------------------------------------------------------------------------- source files
def list_source_files(model: str, scenario: str, variable: str, grid: str | None) -> dict[int, dict]:
    """Year -> {key, size, member, grid} for the v2.0 files of one model, scenario and variable."""
    prefix = f"NEX-GDDP-CMIP6/{model}/{scenario}/"
    file_model = re.sub(r"_gr\d+$", "", model)  # the GFDL-CM4_gr2 folder holds GFDL-CM4 files
    pattern = re.compile(
        rf"^{re.escape(prefix)}([^/]+)/{variable}/{variable}_day_{re.escape(file_model)}_{scenario}_"
        rf"([^_]+)_([^_]+)_(\d{{4}})_v2\.0\.nc$")
    files: dict[tuple, dict[int, dict]] = {}
    token = None
    session = requests.Session()
    while True:
        params = {"list-type": "2", "prefix": prefix, "max-keys": "1000"}
        if token:
            params["continuation-token"] = token
        root = ET.fromstring(get_with_retries(session, SOURCE_URL, params=params).content)
        for c in root.iter(S3_NS + "Contents"):
            key = c.find(S3_NS + "Key").text
            m = pattern.match(key)
            if m:
                member, g, year = m.group(2), m.group(3), int(m.group(4))
                files.setdefault((member, g), {})[year] = {
                    "key": key, "size": int(c.find(S3_NS + "Size").text), "member": member, "grid": g}
        if root.find(S3_NS + "IsTruncated").text != "true":
            break
        token = root.find(S3_NS + "NextContinuationToken").text
    if grid:
        files = {k: v for k, v in files.items() if k[1] == grid}
    if not files:
        sys.exit(f"No v2.0 files found for {model}/{scenario}/{variable}" + (f" on grid {grid}" if grid else ""))
    if len(files) > 1:
        sys.exit(f"{model}/{scenario}/{variable} has several member/grid combinations {sorted(files)}; "
                 "choose one with --grid")
    return next(iter(files.values()))


def get_with_retries(session, url, attempts=5, **kw):
    for i in range(attempts):
        try:
            r = session.get(url, timeout=120, **kw)
            r.raise_for_status()
            return r
        except requests.RequestException:
            if i == attempts - 1:
                raise
            time.sleep(2 * (i + 1))


def download(info: dict, workdir: Path) -> Path:
    """Stream one source file to disk (skipped if already complete)."""
    path = workdir / Path(info["key"]).name
    if path.exists() and path.stat().st_size == info["size"]:
        return path
    tmp = path.with_suffix(".part")
    for i in range(5):
        try:
            with requests.get(SOURCE_URL + info["key"], stream=True, timeout=300) as r:
                r.raise_for_status()
                with open(tmp, "wb") as f:
                    for block in r.iter_content(8 << 20):
                        f.write(block)
            if tmp.stat().st_size != info["size"]:
                raise IOError(f"size mismatch for {info['key']}")
            tmp.replace(path)
            return path
        except (requests.RequestException, IOError) as e:
            if i == 4:
                raise
            log(f"  retrying download of {path.name}: {e}")
            time.sleep(5 * (i + 1))
    return path


# ----------------------------------------------------------------------------- grid helpers
def lon_slices(lon_min: float, lon_max: float) -> list[slice]:
    """Source longitudes are 0..360. Convert a -180..180 box, splitting it if it crosses 0."""
    lo, hi = lon_min % 360, lon_max % 360
    if lon_max - lon_min >= 360:
        return [slice(None)]
    return [slice(lo, hi)] if lo <= hi else [slice(lo, 360), slice(0, hi)]


def read_year(path: Path, variable: str, bbox) -> xr.Dataset:
    """One year of one variable, optionally cut to a lat/lon box. Times stay as stored (numbers)."""
    with xr.open_dataset(path, engine="h5netcdf", decode_times=False) as src:
        ds = src
        if bbox:
            lat_min, lat_max, lon_min, lon_max = bbox
            ds = ds.sel(lat=slice(lat_min, lat_max))
            parts = [ds.sel(lon=s) for s in lon_slices(lon_min, lon_max)]
            ds = parts[0] if len(parts) == 1 else xr.concat(parts, dim="lon")
        ds = ds.load()  # read everything before the file is closed
    ds[variable] = ds[variable].astype("float32")
    return ds


def year_times(units: str, calendar: str, year: int) -> np.ndarray:
    """Noon of every day in a year, as numbers in the source time units (for missing years)."""
    start = cftime.datetime(year, 1, 1, 12, calendar=calendar)
    end = cftime.datetime(year + 1, 1, 1, 12, calendar=calendar)
    first, last = cftime.date2num([start, end], units, calendar=calendar)
    return np.arange(first, last, 1.0)


def monthly_means(values: np.ndarray, times: np.ndarray, units: str, calendar: str):
    """Monthly means (NaN where a cell has no data) and month-start times in the source units."""
    dates = cftime.num2date(times, units, calendar=calendar)
    keys = np.array([d.year * 100 + d.month for d in dates])
    out, starts = [], []
    for k in np.unique(keys):
        block = values[keys == k]
        with np.errstate(invalid="ignore"):
            mean = np.nanmean(block, axis=0) if not np.isnan(block).all() else np.full(block.shape[1:], np.nan)
        out.append(mean.astype("float32"))
        starts.append(cftime.date2num(cftime.datetime(k // 100, k % 100, 1, calendar=calendar), units, calendar=calendar))
    return np.stack(out), np.array(starts, dtype="float64")


def clean_attrs(attrs: dict) -> dict:
    """JSON-safe copy of NetCDF attributes."""
    out = {}
    for k, v in attrs.items():
        # Fill values become NaN; time_bnds and the scalar height coordinate are not copied,
        # so references to them would dangle
        if k in ("_FillValue", "missing_value", "bounds", "coordinates"):
            continue
        if isinstance(v, bytes):
            v = v.decode("utf-8", "replace")
        elif isinstance(v, np.ndarray):
            v = v.tolist()
        elif isinstance(v, np.generic):
            v = v.item()
        out[k] = v
    return out


# ----------------------------------------------------------------------------- store writing
def create_store(path: Path, variable: str, nt: int, lat, lon, time_chunk: int, tile: int,
                 var_attrs: dict, coord_attrs: dict, global_attrs: dict):
    if path.exists():
        shutil.rmtree(path)
    root = zarr.open_group(str(path), mode="w", zarr_format=3)
    root.attrs.update(global_attrs)
    ny, nx = len(lat), len(lon)
    shard_lat = SHARD_LAT if ny % SHARD_LAT == 0 else ny  # small boxes: one shard across the box
    shard_lon = SHARD_LON if nx % SHARD_LON == 0 else nx
    chunk_lat = tile if shard_lat % tile == 0 else shard_lat
    chunk_lon = tile if shard_lon % tile == 0 else shard_lon
    data = root.create_array(
        variable, shape=(nt, ny, nx), dtype="float32", chunks=(time_chunk, chunk_lat, chunk_lon),
        shards=(time_chunk, shard_lat, shard_lon), compressors=COMPRESSORS, fill_value=np.nan,
        dimension_names=("time", "lat", "lon"), attributes=var_attrs)
    for name, values in (("lat", lat), ("lon", lon)):
        arr = root.create_array(name, shape=(len(values),), dtype="float64", chunks=(len(values),),
                                dimension_names=(name,), attributes=coord_attrs[name])
        arr[:] = values
    times = root.create_array("time", shape=(nt,), dtype="float64", chunks=(nt,),
                              dimension_names=("time",), attributes=coord_attrs["time"])
    return root, data, times


def build_variable(args, variable: str, years: list[int], workdir: Path, out: Path) -> dict:
    files = list_source_files(args.model, args.scenario, variable, args.grid)
    available = [y for y in years if y in files]
    missing = [y for y in years if y not in files]
    if not available:
        sys.exit(f"No source files for {variable} in {years[0]}-{years[-1]}")
    first = files[available[0]]
    log(f"{variable}: {len(available)} source files ({sum(files[y]['size'] for y in available) / 1e9:.1f} GB), "
        f"member {first['member']}, grid {first['grid']}" + (f", missing years {missing}" if missing else ""))

    pool = cf.ThreadPoolExecutor(max_workers=args.downloads)
    futures = {y: pool.submit(download, files[y], workdir) for y in available}

    # First file: grid, calendar and attributes
    ds0 = read_year(futures[available[0]].result(), variable, args.bbox)
    units, calendar = ds0.time.attrs["units"], ds0.time.attrs.get("calendar", "standard")
    time_chunk = TIME_CHUNK[calendar]
    nt = sum(len(year_times(units, calendar, y)) for y in years)
    # Coordinates are kept exactly as in the source: longitudes run 0..360 east
    lat, lon = ds0.lat.values, ds0.lon.values
    var_attrs = clean_attrs(ds0[variable].attrs)
    coord_attrs = {"lat": clean_attrs(ds0.lat.attrs), "lon": clean_attrs(ds0.lon.attrs),
                   "time": clean_attrs(ds0.time.attrs)}
    global_attrs = {
        "title": f"{DATASET_NAME}: {args.model} {args.scenario} {variable} (daily)",
        "summary": "Time-series-optimized (chunked along time) copy of NASA NEX-GDDP-CMIP6 v2.0. "
                   "Values are identical to the source NetCDF files.",
        "source": f"NASA NEX-GDDP-CMIP6 v2.0, {SOURCE_URL}NEX-GDDP-CMIP6/{args.model}/{args.scenario}/",
        "source_member": first["member"], "source_grid": first["grid"],
        "model": args.model, "scenario": args.scenario, "variable": variable,
        "years": f"{years[0]}-{years[-1]}", "missing_source_years": missing,
        "bbox_lat_lon": list(args.bbox) if args.bbox else "global",
        "license": "CC0-1.0 (as the source dataset)",
        "citation": CITATION,
        "disclaimer": "Derived copy produced by Radbridge Incorporated. Not produced or endorsed by NASA. "
                      "Provided as is, without warranty.",
        "history": f"{dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%MZ} rechunked by build_store.py",
        "Conventions": "CF-1.8",
        "source_global_attributes": clean_attrs(ds0.attrs),
    }
    daily_path = out / "daily" / args.model / args.scenario / f"{variable}.zarr"
    root, data, times = create_store(daily_path, variable, nt, lat, lon, time_chunk, TILE,
                                     var_attrs, coord_attrs, global_attrs)

    buf_vals, buf_times, pos = [], [], 0
    month_vals, month_times = [], []
    checked = 0

    def flush(final=False):
        nonlocal pos, buf_vals, buf_times, checked
        if not buf_vals:
            return
        vals, tms = np.concatenate(buf_vals), np.concatenate(buf_times)
        n = len(tms) if final else (len(tms) // time_chunk) * time_chunk  # whole chunks only
        if n == 0:
            return
        data[pos:pos + n] = vals[:n]
        times[pos:pos + n] = tms[:n]
        if args.verify:  # read back and compare bit for bit
            back = data[pos:pos + n]
            if not np.array_equal(back, vals[:n], equal_nan=True):
                sys.exit(f"Verification failed for {variable} at time index {pos}")
            checked += n
        pos += n
        buf_vals, buf_times = [vals[n:]], [tms[n:]]

    for y in years:
        if y in futures:
            ds = ds0 if y == available[0] else read_year(futures[y].result(), variable, args.bbox)
            vals, tms = ds[variable].values, ds.time.values.astype("float64")
            if not args.keep_downloads:
                Path(workdir / Path(files[y]["key"]).name).unlink(missing_ok=True)
        else:
            tms = year_times(units, calendar, y)
            vals = np.full((len(tms), len(lat), len(lon)), np.nan, dtype="float32")
        m_vals, m_times = monthly_means(vals, tms, units, calendar)
        month_vals.append(m_vals)
        month_times.append(m_times)
        buf_vals.append(vals)
        buf_times.append(tms)
        flush()
        log(f"  {variable} {y}: done")
    flush(final=True)
    pool.shutdown()
    if pos != nt:
        sys.exit(f"{variable}: wrote {pos} days, expected {nt}")
    zarr.consolidate_metadata(str(daily_path))

    # Monthly means: all months in one chunk along time, 10 x 10 cell tiles
    mv, mt = np.concatenate(month_vals), np.concatenate(month_times)
    m_attrs = dict(var_attrs, cell_methods="time: mean (monthly mean of daily values)")
    m_global = dict(global_attrs, title=f"{DATASET_NAME}: {args.model} {args.scenario} {variable} (monthly means)")
    m_coord = dict(coord_attrs, time=dict(coord_attrs["time"], note="Start of each month"))
    monthly_path = out / "monthly" / args.model / args.scenario / f"{variable}.zarr"
    _, mdata, mtimes = create_store(monthly_path, variable, len(mt), lat, lon, len(mt), MONTHLY_TILE,
                                    m_attrs, m_coord, m_global)
    mdata[:] = mv
    mtimes[:] = mt
    zarr.consolidate_metadata(str(monthly_path))

    size = lambda p: sum(f.stat().st_size for f in p.rglob("*") if f.is_file())
    return {"variable": variable, "days": int(nt), "months": int(len(mt)), "grid_cells": [len(lat), len(lon)],
            "calendar": calendar, "source_GB": round(sum(files[y]["size"] for y in available) / 1e9, 2),
            "daily_MB": round(size(daily_path) / 1e6, 2), "monthly_MB": round(size(monthly_path) / 1e6, 2),
            "verified_days": int(checked)}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--model", required=True)
    p.add_argument("--scenario", required=True, choices=["historical", "ssp126", "ssp245", "ssp370", "ssp585"])
    p.add_argument("--variables", nargs="+", required=True)
    p.add_argument("--years", required=True, help="e.g. 2041-2045")
    p.add_argument("--bbox", nargs=4, type=float, metavar=("LAT_MIN", "LAT_MAX", "LON_MIN", "LON_MAX"),
                   help="optional box in degrees (longitude -180..180); default: whole grid")
    p.add_argument("--grid", help="grid label, only needed for models with two grids (GFDL-CM4)")
    p.add_argument("--out", default="out", type=Path)
    p.add_argument("--workdir", default="work", type=Path, help="where source files are downloaded")
    p.add_argument("--downloads", type=int, default=3, help="parallel downloads")
    p.add_argument("--keep-downloads", action="store_true")
    p.add_argument("--verify", action="store_true", help="read back every block and compare bit for bit")
    args = p.parse_args()
    y0, y1 = (int(x) for x in args.years.split("-"))
    years = list(range(y0, y1 + 1))
    args.workdir.mkdir(parents=True, exist_ok=True)
    results = [build_variable(args, v, years, args.workdir, args.out) for v in args.variables]
    print(json.dumps({"model": args.model, "scenario": args.scenario, "years": args.years, "results": results}, indent=1))


if __name__ == "__main__":
    main()
