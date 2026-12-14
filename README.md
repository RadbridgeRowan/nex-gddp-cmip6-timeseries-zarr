# NEX-GDDP-CMIP6 Time-Series Zarr

A time-series-optimized copy of NASA's [NEX-GDDP-CMIP6](https://www.nccs.nasa.gov/services/data-collections/land-based-products/nex-gddp-cmip6)
v2.0 daily downscaled climate projections, stored as [Zarr](https://zarr.dev). It holds the same values as NASA's
files, rearranged so that one location's full daily series can be read in a fraction of a second instead of
downloading whole global files.

> **Status:** proposal and working sample. This repository contains the build script, documentation, a tutorial
> notebook and a small sample (one model, three variables, two five-year periods, a 5° × 5° area). The full
> dataset is proposed for the [AWS Open Data Sponsorship Program](https://aws.amazon.com/opendata/open-data-sponsorship-program/).

Maintained by [Radbridge Incorporated](https://www.radbridge.com), which also runs
[Climate Data Download](https://www.climatedatadownload.com), a free tool that delivers NEX-GDDP-CMIP6
projections for any location as Excel-ready CSV files.

## Why

NASA distributes NEX-GDDP-CMIP6 on AWS (`s3://nex-gddp-cmip6`) as one NetCDF file per model, variable,
scenario and year. Inside each file, every chunk holds **one day for the whole globe** (600 × 1440 cells).
That layout is ideal for maps, but a point time series has to read and decompress every file in full:

| To get one location's daily series for… | NASA's NetCDF files | This dataset |
|---|---|---|
| one model, variable and year | ~230 MB | ~0.2 MB (one ten-year chunk) |
| one model, variable and scenario, 2015–2100 | ~20 GB | ~2 MB |
| a typical request: 9 models × 4 variables × 2 scenarios | ~1 TB | ~150 MB |

## Contents

The full dataset mirrors NASA's v2.0 release:

- **Models:** all 35 model configurations in the release (ACCESS-CM2 … UKESM1-0-LL, including GFDL-CM4 and
  GFDL-CM4_gr2). Some models lack some variables or scenarios, exactly as in the source; see NASA's
  [technical note](https://www.nccs.nasa.gov/sites/default/files/NEX-GDDP-CMIP6-Tech_Note_4.pdf).
- **Scenarios:** `historical` (1950–2014), `ssp126`, `ssp245`, `ssp370`, `ssp585` (2015–2100).
- **Variables:**

  | Variable | Description | Units |
  |---|---|---|
  | `tas` | Daily near-surface air temperature | K |
  | `tasmax` | Daily maximum near-surface air temperature | K |
  | `tasmin` | Daily minimum near-surface air temperature | K |
  | `pr` | Precipitation (mean daily rate) | kg m⁻² s⁻¹ (× 86400 = mm/day) |
  | `hurs` | Near-surface relative humidity | % |
  | `huss` | Near-surface specific humidity | kg kg⁻¹ |
  | `rlds` | Surface downwelling longwave radiation | W m⁻² |
  | `rsds` | Surface downwelling shortwave radiation | W m⁻² |
  | `sfcWind` | Daily-mean near-surface wind speed | m s⁻¹ |

- **Grid:** 0.25° × 0.25°, 60°S–90°N, as in the source. Cells over the ocean contain no data (NaN).
- **Two products:** `daily` (the source values) and `monthly` (monthly means of the daily values).
- **Size:** about 28 TB daily and about 1 TB monthly. NASA's v2.0 files total 30.9 TB; on full global
  years this layout measured 8–11% smaller (`tasmax` 247 → 219 MB, `pr` 203 → 187 MB).

## Layout

```
<root>/daily/<model>/<scenario>/<variable>.zarr
<root>/monthly/<model>/<scenario>/<variable>.zarr
```

Each store is a Zarr v3 group with one data variable `<variable>(time, lat, lon)` (float32) and the
coordinates `time`, `lat` and `lon`. Metadata is consolidated, so a store opens with a single request.

| | Daily | Monthly |
|---|---|---|
| Chunk (the unit you read) | ~10 years × 5 × 5 cells (1.25°) | all months × 10 × 10 cells |
| Shard (the stored object) | ~10 years × 60 × 120 cells (15° × 30°) | all months × 60 × 120 cells |
| Compression | Blosc zstd level 5 with byte shuffle (lossless) | same |

- **Ten-year chunks** are 3653 days for standard calendars, 3650 for `noleap` and 3600 for `360_day`
  (the calendar is in the `time` attributes). Chunks are counted from the first day of the scenario.
- **Sharding** groups chunks into larger objects: a global daily store has about 120 objects per ten years,
  and each chunk inside a shard is read with an HTTP range request.

### Values and conventions

- **Identical values.** Daily values are bit-for-bit identical to NASA's v2.0 NetCDF files; the build reads
  every block back and compares it. The source fill value (1e20) is stored as NaN.
- **Coordinates as in the source.** Longitude runs **0–360° east** (use `lon % 360` for negative
  longitudes); latitude runs south to north; cell centres are at .125 and .375 etc.
- **Time as in the source.** Numbers in `days since 1850-01-01` with the model's CF `calendar`
  (several models use `noleap` or `360_day`). xarray decodes them automatically. Daily values are stamped at
  noon; monthly values at the start of the month.
- **Monthly means** are plain means of the daily values (for `pr`, the mean daily rate). Months where a cell
  has no data are NaN.
- **Missing source files.** In the rare cases where NASA's release lacks a year, that year is stored as NaN
  and listed in the store attribute `missing_source_years`.
- **Provenance.** Each store's attributes record the source path, ensemble member, grid label, years, the
  source file's own global attributes, the licence and the citation.

## Quick start

```python
import xarray as xr

# Sample in this repository (the full dataset will be at s3://<bucket>/daily/...)
ds = xr.open_zarr("sample/daily/ACCESS-CM2/ssp245/tasmax.zarr")

# Seattle, WA: 47.61° N, 122.33° W  ->  lon = -122.33 % 360 = 237.67
series = ds.tasmax.sel(lat=47.61, lon=-122.33 % 360, method="nearest") - 273.15  # °C
print(series.to_series().describe())
```

From S3, once hosted (no AWS account needed):

```python
ds = xr.open_zarr("s3://<bucket>/daily/ACCESS-CM2/ssp245/tasmax.zarr",
                  storage_options={"anon": True})
```

The notebook [`notebooks/quickstart.ipynb`](notebooks/quickstart.ipynb) walks through reading a point,
comparing a future period with the historical baseline, and using the monthly product.

## Sample in this repository

`sample/` holds a small, real extract built with the script below:

- **Model:** ACCESS-CM2 (`r1i1p1f1`, grid `gn`)
- **Variables:** `tasmax`, `tasmin`, `pr`
- **Periods:** `historical` 2010–2014 and `ssp245` 2041–2045
- **Area:** 45–50° N, 235–240° E (125–120° W; western Washington and Oregon, including Seattle and Portland)

It was built from 30 of NASA's files (7.1 GB) and every block was verified against them. The 12 stores total
about 9.5 MB:

| Store | Shape (time × lat × lon) | Size |
|---|---|---|
| `daily/ACCESS-CM2/{historical,ssp245}/{tasmax,tasmin,pr}.zarr` | 1826 × 20 × 20 | ~1.5 MB each |
| `monthly/ACCESS-CM2/{historical,ssp245}/{tasmax,tasmin,pr}.zarr` | 60 × 20 × 20 | ~0.08 MB each |

About 10% of the sample area is ocean, stored as NaN. Because the sample covers only five years, each daily
store holds one partial ten-year chunk.

## How it is built

[`build/build_store.py`](build/build_store.py) builds the stores for one model and scenario:

1. Lists the v2.0 files for the model, scenario and variable in NASA's public bucket (no account needed)
   and downloads them over HTTPS.
2. Reads each year (optionally cut to a latitude/longitude box) and appends it to a buffer.
3. Writes whole ten-year chunks into a sharded Zarr v3 store, then reads each block back and compares it bit
   for bit with the source (`--verify`).
4. Computes monthly means from the same daily values and writes the monthly store.

```bash
pip install -r build/requirements.txt
python build/build_store.py --model ACCESS-CM2 --scenario ssp245 --years 2041-2045 \
    --variables tasmax tasmin pr --bbox 45 50 -125 -120 --out sample --workdir work --verify
```

Without `--bbox` the script writes the whole grid. That holds about eleven years of one variable in memory
(~14 GB), so use a machine with 32 GB or more. For the full dataset the build runs inside AWS `us-west-2`, next
to NASA's bucket; it reads 30.9 TB once and takes roughly 800 CPU-hours.

## Validation

- Every block written is read back and compared bit for bit with the values read from NASA's NetCDF files.
- Spot checks against NASA's THREDDS subset service (the service NASA runs for point extraction) match to
  within the 5 decimal places that service prints in its CSV output.

## Licence and citation

The data is released under **CC0 1.0**, the same terms NASA uses for NEX-GDDP-CMIP6 (see
[`DATA_LICENSE.md`](DATA_LICENSE.md)). The code is under the MIT licence (see [`LICENSE`](LICENSE)).

This is a derived copy produced by Radbridge Incorporated. It is not produced or endorsed by NASA and is provided
as is, without warranty. Please cite the source dataset:

> Thrasher, B., Wang, W., Michaelis, A. et al. NASA Global Daily Downscaled Projections, CMIP6.
> *Sci Data* 9, 262 (2022). https://doi.org/10.1038/s41597-022-01393-4

## Contact

Radbridge Incorporated · info@radbridge.com · https://www.radbridge.com
