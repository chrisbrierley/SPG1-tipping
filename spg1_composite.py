"""Composite global SST anomaly pattern of SPG1 events in MPI-ESM-TRSF.

For each event in the SPG1 events CSV (produced by spg1_events.py), take the
global winter (DJFM) SST field of the event's middle winter and subtract the
mean winter SST field of the 10 winters before it. Average these anomaly
fields over all events and map the result.

Usage:
  python spg1_composite.py
"""

import calendar
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from spg1_events import DATADIR, FIGDIR

REPO = Path(__file__).parent
SST_FILE = (
    REPO / "holocene_transients" / "MPI_ESM_TRSF"
    / "sst_Amon_MPI_ESM_TRSF_slo0043_100101_885012.nc"
)
EVENTS_CSV = DATADIR / "SPG1_MPI_ESM_TRSF_slo0043_100101_885012_events.csv"
FIRST_YEAR = 1001  # first (partial-winter) year in the file
BASELINE_YEARS = 10

LAT_BOUNDS = (50.0, 60.0)
LON_BOUNDS = (-60.0, 0.0)


def month_index(year, month):
    return (year - FIRST_YEAR) * 12 + (month - 1)


def winter_months(year):
    """(year, month) tuples making up winter DJFM labelled by its JFM year."""
    return [(year - 1, 12), (year, 1), (year, 2), (year, 3)]


def load_winter_fields(ds, winters):
    """DJFM day-weighted mean SST field for each requested winter year."""
    needed = sorted({month_index(y, m) for w in winters
                     for y, m in winter_months(w)})
    fields = ds["sst"].isel(time=needed).load()
    by_index = dict(zip(needed, fields.values))

    out = {}
    for w in winters:
        months = winter_months(w)
        days = np.array([calendar.monthrange(y, m)[1] for y, m in months])
        stack = np.stack([by_index[month_index(y, m)] for y, m in months])
        out[w] = (stack * days[:, None, None]).sum(axis=0) / days.sum()
    return out


def main():
    events = pd.read_csv(EVENTS_CSV)
    events["mid"] = ((events["start"] + events["end"]) / 2).round().astype(int)
    # need the 10 winters before the middle, so the middle must be >= 1012
    usable = events[events["mid"] - BASELINE_YEARS >= FIRST_YEAR + 1]
    if len(usable) < len(events):
        print(f"Skipping {len(events) - len(usable)} event(s) too early "
              f"for a {BASELINE_YEARS}-winter baseline")

    ds = xr.open_dataset(SST_FILE, decode_times=False)
    winters_needed = sorted({w for m in usable["mid"]
                             for w in range(m - BASELINE_YEARS, m + 1)})
    print(f"Loading {len(winters_needed)} winters for {len(usable)} events")
    fields = load_winter_fields(ds, winters_needed)

    anomalies = []
    for m in usable["mid"]:
        baseline = np.mean(
            [fields[w] for w in range(m - BASELINE_YEARS, m)], axis=0
        )
        anomalies.append(fields[m] - baseline)
    composite = np.mean(anomalies, axis=0)

    comp = xr.DataArray(
        composite,
        coords={"lat": ds["lat"], "lon": ds["lon"]},
        name="sst_anomaly",
        attrs={
            "units": "degC",
            "long_name": "composite winter (DJFM) SST anomaly, "
                         "SPG1 event middle minus preceding decade",
            "n_events": len(usable),
        },
    )
    comp.to_netcdf(DATADIR / "SPG1_composite_MPI_ESM_TRSF.nc")

    # sanity check: box mean should be a cooling of roughly the SPG1 magnitude
    box = comp.sel(
        lat=slice(LAT_BOUNDS[1], LAT_BOUNDS[0]),
        lon=slice(LON_BOUNDS[0] % 360, 360),
    )
    box_mean = box.weighted(np.cos(np.deg2rad(box["lat"]))).mean()
    print(f"SPG-box mean composite anomaly: {float(box_mean):.3f} degC")

    proj = ccrs.Robinson(central_longitude=-30)
    fig, ax = plt.subplots(
        figsize=(11, 6), subplot_kw={"projection": proj}
    )
    vmax = float(np.nanpercentile(np.abs(composite), 99.5))
    pcm = ax.pcolormesh(
        ds["lon"], ds["lat"], composite,
        transform=ccrs.PlateCarree(),
        cmap="RdBu_r", vmin=-vmax, vmax=vmax,
    )
    ax.coastlines(lw=0.5)
    ax.plot(
        [LON_BOUNDS[0], LON_BOUNDS[1], LON_BOUNDS[1],
         LON_BOUNDS[0], LON_BOUNDS[0]],
        [LAT_BOUNDS[0], LAT_BOUNDS[0], LAT_BOUNDS[1],
         LAT_BOUNDS[1], LAT_BOUNDS[0]],
        transform=ccrs.PlateCarree(), color="k", lw=1.2,
    )
    ax.set_global()
    fig.colorbar(pcm, ax=ax, shrink=0.7,
                 label="SST anomaly (\N{DEGREE SIGN}C)")
    ax.set_title(
        f"Composite winter SST anomaly of {len(usable)} SPG1 events, "
        "MPI-ESM-TRSF\n(event middle minus preceding 10 winters; "
        "box = SPG region)"
    )
    fig.tight_layout()
    fig.savefig(FIGDIR / "SPG1_composite_MPI_ESM_TRSF.png", dpi=150)
    print("Wrote SPG1_composite_MPI_ESM_TRSF.nc and .png")


if __name__ == "__main__":
    main()
