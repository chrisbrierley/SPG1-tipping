"""Ensemble composites of extreme indices around SPG1 events in UKESM1-0-LL.

For every event in the historical+ssp370 ensemble detection (33 events from
13 members, results/data/SPG1_UKESM1-0-LL_historical-ssp370_ensemble_events.csv),
annual RX5day (max 5-day precipitation) and frost days (tasmin < 0 degC) are
computed with xclim for the 10 years from the event start and the 10 years
beforehand, and the decade differences averaged over all events.

Daily pr and *true* tasmin are streamed from the CEDA THREDDS server via
OPeNDAP (URLs in esgf_missing_files.csv); only r1's historical pr is local.
At ~2 MB/s per connection a global pull is impractical, so the analysis is
restricted to an Atlantic/Europe sector (90W-40E, 20-85N) that contains the
coherent signal seen in the r1-only maps. Members are processed in parallel.

Usage:
  python spg1_ukesm_extremes_ensemble.py
"""

import time
from concurrent.futures import ProcessPoolExecutor

import matplotlib

matplotlib.use("Agg")
import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
import xclim

from spg1_events import DATADIR, FIGDIR, LAT_BOUNDS, LON_BOUNDS, REPO

UKESM = REPO / "UKESM1_geog0121"
MANIFEST = REPO / "esgf_missing_files.csv"
EVENTS_CSV = DATADIR / "SPG1_UKESM1-0-LL_historical-ssp370_ensemble_events.csv"
BASELINE_YEARS = 10
DOMAIN_LAT = (20.0, 85.0)  # Atlantic/Europe sector
DOMAIN_LON_W = (270.0, 360.0)  # 90W-0
DOMAIN_LON_E = (0.0, 40.0)  # 0-40E

xclim.set_options(cf_compliance="log", data_validation="log")


def sources(member, variable):
    """Local paths (r1 historical pr only) + OPeNDAP URLs, in time order."""
    if member == "r1" and variable == "pr":
        local = sorted(
            (UKESM / "additional_files").glob("pr_day_*_historical_*.nc")
        )
        man = pd.read_csv(MANIFEST)
        remote = man[
            (man.variable == "pr") & (man.table == "day")
            & (man.member == "r1i1p1f2") & (man.experiment == "ssp370")
        ].sort_values("filename").opendap_url.tolist()
        return list(local) + remote
    man = pd.read_csv(MANIFEST)
    sel = man[
        (man.variable == variable) & (man.table == "day")
        & (man.member == f"{member}i1p1f2")
        & (man.experiment.isin(["historical", "ssp370"]))
    ].sort_values("filename")
    return sel.opendap_url.tolist()


def open_domain(member, variable):
    """Lazy dataset over historical+ssp370, cut to the Atlantic sector."""
    # 5-year time chunks keep each DAP request well under the THREDDS
    # 500 MB response limit (a whole-file request for the domain is ~503 MB)
    da = xr.open_mfdataset(
        sources(member, variable), combine="by_coords", use_cftime=True,
        data_vars="minimal", coords="minimal", compat="override",
        chunks={"time": 1800},
    )[variable].sel(lat=slice(*DOMAIN_LAT))
    west = da.sel(lon=slice(*DOMAIN_LON_W))
    west = west.assign_coords(lon=west["lon"] - 360.0)
    east = da.sel(lon=slice(*DOMAIN_LON_E))
    return xr.concat([west, east], dim="lon")


def decade_mean(annual, y0, y1):
    sel = annual.sel(time=annual["time"].dt.year.isin(range(y0, y1 + 1)))
    return sel.mean("time")


def load_window(da, y0, y1, attempts=3):
    for attempt in range(attempts):
        try:
            return da.sel(time=slice(f"{y0}-01-01", f"{y1}-12-30")).load()
        except (OSError, RuntimeError) as err:
            if attempt == attempts - 1:
                raise
            print(f"    retry {attempt + 1} after error: {err}", flush=True)
            time.sleep(15)


def member_diffs(args):
    """Per-event decade differences of RX5day and frost days for one member."""
    member, starts = args
    pr = open_domain(member, "pr")
    tasmin = open_domain(member, "tasmin")
    rx_diffs, fd_diffs = [], []
    for start in starts:
        t0 = time.time()
        y0, y1 = start - BASELINE_YEARS, start + BASELINE_YEARS - 1
        pr_win = load_window(pr, y0, y1)
        tn_win = load_window(tasmin, y0, y1)
        rx5day = xclim.indicators.atmos.max_n_day_precipitation_amount(
            pr=pr_win, window=5, freq="YS"
        )
        frost = xclim.indicators.atmos.frost_days(tasmin=tn_win, freq="YS")
        rx_diffs.append(decade_mean(rx5day, start, y1)
                        - decade_mean(rx5day, y0, start - 1))
        fd_diffs.append(decade_mean(frost, start, y1)
                        - decade_mean(frost, y0, start - 1))
        print(f"  {member} event {start}: {time.time() - t0:.0f}s",
              flush=True)
    return rx_diffs, fd_diffs


def plot_map(field, title, unit, cmap, fname):
    proj = ccrs.PlateCarree()
    fig, ax = plt.subplots(
        figsize=(9, 6), subplot_kw={"projection": proj}
    )
    vmax = float(np.nanpercentile(np.abs(field.values), 99.5))
    pcm = ax.pcolormesh(
        field["lon"], field["lat"], field.values, transform=proj,
        cmap=cmap, vmin=-vmax, vmax=vmax,
    )
    ax.coastlines(lw=0.5)
    ax.plot(
        [LON_BOUNDS[0], LON_BOUNDS[1], LON_BOUNDS[1],
         LON_BOUNDS[0], LON_BOUNDS[0]],
        [LAT_BOUNDS[0], LAT_BOUNDS[0], LAT_BOUNDS[1],
         LAT_BOUNDS[1], LAT_BOUNDS[0]],
        transform=proj, color="k", lw=1.2,
    )
    ax.set_extent([-90, 40, 20, 85], crs=proj)
    gl = ax.gridlines(draw_labels=True, lw=0.2)
    gl.top_labels = gl.right_labels = False
    fig.colorbar(pcm, ax=ax, shrink=0.8, label=unit)
    ax.set_title(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(FIGDIR / fname, dpi=150, bbox_inches="tight")
    print(f"Wrote {fname}", flush=True)


def main():
    events = pd.read_csv(EVENTS_CSV)
    events["start"] = events["start"].astype(int)
    tasks = [
        (member, grp.start.tolist())
        for member, grp in events.groupby("member", sort=False)
    ]
    print(f"{len(events)} events from {len(tasks)} members", flush=True)

    rx_all, fd_all = [], []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for rx_diffs, fd_diffs in pool.map(member_diffs, tasks):
            rx_all += rx_diffs
            fd_all += fd_diffs

    rx_comp = sum(rx_all) / len(rx_all)
    fd_comp = sum(fd_all) / len(fd_all)
    xr.Dataset(
        {"rx5day_diff": rx_comp, "frost_days_diff": fd_comp},
        attrs={"n_events": len(rx_all)},
    ).to_netcdf(DATADIR / "SPG1_composite_UKESM_extremes_ensemble.nc")

    n = len(rx_all)
    plot_map(
        rx_comp,
        f"RX5day change, {n} SPG1 events, UKESM1-0-LL hist+ssp370 ensemble\n"
        "(event decade minus preceding decade)",
        "mm", "BrBG",
        "SPG1_composite_UKESM_extremes_ensemble_rx5day.png",
    )
    plot_map(
        fd_comp,
        f"Frost days change, {n} SPG1 events, UKESM1-0-LL hist+ssp370 "
        "ensemble\n(event decade minus preceding decade; true daily tasmin)",
        "days yr$^{-1}$", "RdBu_r",
        "SPG1_composite_UKESM_extremes_ensemble_frostdays.png",
    )


if __name__ == "__main__":
    main()
