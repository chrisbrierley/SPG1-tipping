"""Composite maps around SPG1 events in the MPI-ESM1-2-LR grand ensemble.

Reads the events found by spg1_events_mpige.py (hist+ssp245, 30 members) and
builds, from the local daily fields:

  A. global winter (DJFM) tas and pr composites: mid-event winter minus the
     preceding 10 winters, averaged over all events;
  B. RX5day and frost-day changes (xclim, annual): 10 years from event start
     minus the 10 years before, averaged over all events, on the same
     Atlantic/Europe sector as the UKESM ensemble analysis. NOTE: the MPI-GE
     holding has no daily tasmin, so frost days use daily-mean tas < 0 degC
     (an undercount), as in the original r1-only UKESM analysis.

Usage:
  python spg1_mpige_composites.py
"""

import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
import xclim

from spg1_events import DATADIR, LAT_BOUNDS, LON_BOUNDS
from spg1_ukesm_composites import decade_mean, plot_pair
from spg1_ukesm_extremes_ensemble import (
    DOMAIN_LAT, DOMAIN_LON_E, DOMAIN_LON_W, plot_map,
)

MPIGE = Path("/data/oacd/smiles/MPI")
STEM = "SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble"
BASELINE_YEARS = 10

xclim.set_options(cf_compliance="log", data_validation="log")


def open_var(member, var):
    files = sorted(
        (MPIGE / "historical" / f"{var}_day").glob(f"*_{member}i1p1f1_*.nc")
    ) + sorted(
        (MPIGE / "ssp245" / f"{var}_day").glob(f"*_{member}i1p1f1_*.nc")
    )
    return xr.open_mfdataset(
        files, combine="by_coords", use_cftime=True,
        data_vars="minimal", coords="minimal", compat="override",
    )[var]


def to_sector(da):
    da = da.sel(lat=slice(*DOMAIN_LAT))
    west = da.sel(lon=slice(*DOMAIN_LON_W))
    west = west.assign_coords(lon=west["lon"] - 360.0)
    return xr.concat([west, da.sel(lon=slice(*DOMAIN_LON_E))], dim="lon")


def winter_field(da, w):
    """DJFM mean field for the winter labelled by its JFM year w."""
    return da.sel(time=slice(f"{w - 1}-12-01", f"{w}-03-31")).mean("time")


def member_task(args):
    member, starts, mids = args
    t0 = time.time()
    tas = open_var(member, "tas")
    pr = open_var(member, "pr")

    ts_anoms, pr_anoms = [], []
    for m in mids:
        winters = list(range(m - BASELINE_YEARS, m + 1))
        for da, out in ((tas, ts_anoms), (pr, pr_anoms)):
            fields = {w: winter_field(da, w).load() for w in winters}
            out.append(
                fields[m] - sum(fields[w] for w in winters[:-1])
                / BASELINE_YEARS
            )

    tas_sec, pr_sec = to_sector(tas), to_sector(pr)
    rx_diffs, fd_diffs = [], []
    for start in starts:
        y0, y1 = start - BASELINE_YEARS, start + BASELINE_YEARS - 1
        pr_win = pr_sec.sel(time=slice(f"{y0}-01-01", f"{y1}-12-31")).load()
        tas_win = (tas_sec.sel(time=slice(f"{y0}-01-01", f"{y1}-12-31"))
                   .load().rename("tasmin"))
        rx5day = xclim.indicators.atmos.max_n_day_precipitation_amount(
            pr=pr_win, window=5, freq="YS"
        )
        frost = xclim.indicators.atmos.frost_days(tasmin=tas_win, freq="YS")
        rx_diffs.append(decade_mean(rx5day, start, y1)
                        - decade_mean(rx5day, y0, start - 1))
        fd_diffs.append(decade_mean(frost, start, y1)
                        - decade_mean(frost, y0, start - 1))

    print(f"{member}: {len(mids)} winter + {len(starts)} extreme events "
          f"[{time.time() - t0:.0f}s]", flush=True)
    return ts_anoms, pr_anoms, rx_diffs, fd_diffs


def main():
    events = pd.read_csv(DATADIR / f"{STEM}_events.csv")
    events["mid"] = ((events.start + events.end) / 2).round().astype(int)
    # winter composites need winters mid-10..mid within 1851-2100;
    # extremes need start-10..start+9 within 1851-2100
    events = events[(events.mid - BASELINE_YEARS >= 1851)
                    & (events.start - BASELINE_YEARS >= 1851)
                    & (events.start + BASELINE_YEARS - 1 <= 2100)]
    tasks = [
        (member, grp.start.astype(int).tolist(), grp.mid.tolist())
        for member, grp in events.groupby("member", sort=False)
    ]
    print(f"{len(events)} usable events from {len(tasks)} members",
          flush=True)

    ts_all, pr_all, rx_all, fd_all = [], [], [], []
    with ProcessPoolExecutor(max_workers=6) as pool:
        for ts_a, pr_a, rx_d, fd_d in pool.map(member_task, tasks):
            ts_all += ts_a
            pr_all += pr_a
            rx_all += rx_d
            fd_all += fd_d

    ts_comp = sum(ts_all) / len(ts_all)
    pr_comp = sum(pr_all) / len(pr_all) * 86400.0
    rx_comp = sum(rx_all) / len(rx_all)
    fd_comp = sum(fd_all) / len(fd_all)

    xr.Dataset({"tas_anomaly": ts_comp, "pr_anomaly": pr_comp}).to_netcdf(
        DATADIR / "SPG1_composite_MPIGE_ensemble_winter.nc")
    xr.Dataset({"rx5day_diff": rx_comp, "frost_days_diff": fd_comp}
               ).to_netcdf(
        DATADIR / "SPG1_composite_MPIGE_extremes_ensemble.nc")

    n = len(ts_all)
    plot_pair(
        [ts_comp, pr_comp],
        ["winter SST (tas) anomaly", "winter precipitation anomaly"],
        ["\N{DEGREE SIGN}C", "mm day$^{-1}$"],
        "SPG1_composite_MPIGE_ensemble_winter.png",
        f"Composite of {n} SPG1 events, MPI-ESM1-2-LR grand ensemble "
        "hist+ssp245\n(mid-event winter minus preceding 10 winters)",
    )
    plot_map(
        rx_comp,
        f"RX5day change, {len(rx_all)} SPG1 events, MPI-ESM1-2-LR grand "
        "ensemble\n(event decade minus preceding decade)",
        "mm", "BrBG",
        "SPG1_composite_MPIGE_extremes_ensemble_rx5day.png",
    )
    plot_map(
        fd_comp,
        f"Frost days change, {len(fd_all)} SPG1 events, MPI-ESM1-2-LR "
        "grand ensemble\n(event decade minus preceding decade; from "
        "daily-mean tas)",
        "days yr$^{-1}$", "RdBu_r",
        "SPG1_composite_MPIGE_extremes_ensemble_frostdays.png",
    )


if __name__ == "__main__":
    main()
