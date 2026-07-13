"""SPG1/SPG1P events in the MPI-ESM1-2-LR grand ensemble (hist+ssp245).

The local MPI-GE holding (/data/oacd/smiles/MPI) has only daily tas, pr and
sfcWind — no tos — so, as for the UKESM ts-based analysis, events are
detected from the SPG-box cos(lat)-weighted mean of (daily) tas, averaged
over each DJFM winter. 30 members, winters 1851-2100.

Outputs:
  SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble_events.csv
  SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble_timeseries.csv
  SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble.png

Usage:
  python spg1_events_mpige.py
"""

import re
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from spg1_events import (
    DATADIR, FIGDIR, LAT_BOUNDS, LON_BOUNDS, THRESHOLD, find_events,
)

MPIGE = Path("/data/oacd/smiles/MPI")
STEM = "SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble"


def members():
    files = (MPIGE / "historical" / "tas_day").glob("tas_day_*.nc")
    ms = {re.search(r"_(r\d+)i1p1f1_", f.name).group(1) for f in files}
    return sorted(ms, key=lambda m: int(m[1:]))


def winter_series(member):
    """DJFM SPG-box mean tas (degC) per winter, from the daily files."""
    files = sorted(
        (MPIGE / "historical" / "tas_day").glob(f"*_{member}i1p1f1_*.nc")
    ) + sorted((MPIGE / "ssp245" / "tas_day").glob(f"*_{member}i1p1f1_*.nc"))
    ds = xr.open_mfdataset(
        files, combine="by_coords", use_cftime=True,
        data_vars="minimal", coords="minimal", compat="override",
    )
    box = ds["tas"].sel(
        lat=slice(*LAT_BOUNDS),
        lon=slice(LON_BOUNDS[0] % 360, (LON_BOUNDS[1] - 1e-6) % 360 + 1e-6),
    )
    weights = np.cos(np.deg2rad(box["lat"]))
    daily = box.weighted(weights).mean(("lat", "lon")).load()

    years = daily["time"].dt.year.values
    monthsv = daily["time"].dt.month.values
    wyear = np.where(monthsv == 12, years + 1, years)
    mask = np.isin(monthsv, [12, 1, 2, 3])
    winter = (pd.Series(daily.values[mask] - 273.15, index=wyear[mask])
              .groupby(level=0).mean())
    return winter.loc[1851:2100]  # complete DJFM winters only


def process_member(member):
    t0 = time.time()
    winter = winter_series(member)
    running, change, events = find_events(winter)
    events.insert(0, "member", member)
    series = pd.DataFrame(
        {
            "member": member,
            "winter_year": winter.index,
            "winter_sst_degC": winter.values,
            "decadal_running_mean_degC": running.values,
            "change_over_10yr_degC": change.values,
            "spg1_event": (change.values < THRESHOLD).astype(int),
        }
    )
    print(f"{member}: {len(events)} events "
          f"({int(events.persistent.sum())} persistent) "
          f"[{time.time() - t0:.0f}s]", flush=True)
    return series, events


def main():
    ms = members()
    print(f"{len(ms)} members", flush=True)
    with ProcessPoolExecutor(max_workers=6) as pool:
        results = list(pool.map(process_member, ms))

    series = pd.concat([r[0] for r in results], ignore_index=True)
    events = pd.concat([r[1] for r in results], ignore_index=True)
    events.to_csv(DATADIR / f"{STEM}_events.csv", index=False)
    series.to_csv(DATADIR / f"{STEM}_timeseries.csv", index=False)
    print(f"\nTotal: {len(events)} events, "
          f"{int(events.persistent.sum())} persistent")

    ncols, nrows = 2, (len(ms) + 1) // 2
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(16, 1.4 * nrows), sharex=True, sharey=True,
    )
    for ax, member in zip(axes.T.ravel(), ms):
        s = series[series.member == member]
        ax.plot(s.winter_year, s.winter_sst_degC, color="0.8", lw=0.3)
        ax.plot(s.winter_year, s.decadal_running_mean_degC, color="k",
                lw=0.8)
        for ev in events[events.member == member].itertuples():
            ax.axvspan(
                ev.start, ev.end,
                color="tab:purple" if ev.persistent else "tab:red",
                alpha=0.45 if ev.persistent else 0.3,
            )
        ax.set_ylabel(member, rotation=0, ha="right", va="center",
                      fontsize=8)
    fig.suptitle(
        "SPG1 events, MPI-ESM1-2-LR grand ensemble hist+ssp245 "
        "(SPG-box winter tas):\nred = SPG1 event, purple = persistent "
        "(SPG1P)",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(FIGDIR / f"{STEM}.png", dpi=150)
    print(f"Wrote {STEM}_events.csv, {STEM}_timeseries.csv, {STEM}.png")


if __name__ == "__main__":
    main()
