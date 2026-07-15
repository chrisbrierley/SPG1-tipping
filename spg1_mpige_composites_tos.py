"""Composite maps for the MPI-ESM1-2-LR grand ensemble, tos-based events.

Recomputes the MPI-GE composites keyed off the SPG1 events found from true
SST (spg1_events_mpige_tos.py), superseding spg1_mpige_composites.py. The
winter temperature panel is now a genuine SST (tos) composite streamed from
ESGF over OPeNDAP (native curvilinear grid), not the tas proxy. Precipitation
and the xclim extreme indices come from the local daily fields as before.

  A. winter (DJFM) tos SST and pr composites: mid-event winter minus the
     preceding 10 winters, averaged over all events;
  B. RX5day and frost-day changes (xclim, annual): 10 years from event start
     minus the 10 years before, on the Atlantic/Europe sector. Frost days
     still use daily-mean tas < 0 degC (no tasmin in the local holding).

Usage:
  python spg1_mpige_composites_tos.py
"""

import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
import xclim

from spg1_events import DATADIR, FIGDIR, LAT_BOUNDS, LON_BOUNDS
from spg1_ukesm_composites import decade_mean, plot_pair
from spg1_ukesm_extremes_ensemble import (
    DOMAIN_LAT, DOMAIN_LON_E, DOMAIN_LON_W, plot_map,
)
from spg1_events_mpige_tos import STEM as TOS_STEM, member_urls

MPIGE = Path("/data/oacd/smiles/MPI")
STEM = "SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble_tos"
BASELINE_YEARS = 10

xclim.set_options(cf_compliance="log", data_validation="log")


def open_daily(member, var):
    r = member.replace("i1p1f1", "")
    files = sorted(
        (MPIGE / "historical" / f"{var}_day").glob(f"*_{r}i1p1f1_*.nc")
    ) + sorted(
        (MPIGE / "ssp245" / f"{var}_day").glob(f"*_{r}i1p1f1_*.nc")
    )
    return xr.open_mfdataset(
        files, combine="by_coords", use_cftime=True,
        data_vars="minimal", coords="minimal", compat="override",
    )[var]


def open_tos(member):
    """Concatenated hist+ssp245 monthly tos for one member, over OPeNDAP.

    A physical-range mask removes sea-ice sentinel values that the CF fill
    decoding misses in some winters (they otherwise contaminate the
    high-Arctic composite; the SPG box itself is ice-free).
    """
    tos = xr.open_mfdataset(
        member_urls(member), combine="by_coords", use_cftime=True,
        data_vars="minimal", coords="minimal", compat="override",
        chunks={"time": 240},
    )["tos"]
    return tos.where((tos > -5) & (tos < 100))


def to_sector(da):
    da = da.sel(lat=slice(*DOMAIN_LAT))
    west = da.sel(lon=slice(*DOMAIN_LON_W))
    west = west.assign_coords(lon=west["lon"] - 360.0)
    return xr.concat([west, da.sel(lon=slice(*DOMAIN_LON_E))], dim="lon")


def winter_mean(da, w, timedim="time"):
    """DJFM mean field for the winter labelled by its JFM year w."""
    return da.sel({timedim: slice(f"{w - 1}-12-01", f"{w}-03-31")}).mean(
        timedim)


def member_task(args):
    member, starts, mids = args
    t0 = time.time()

    # winter tos SST composite (streamed), per event: mid minus prior decade
    tos = open_tos(member)
    tos_anoms = []
    for m in mids:
        winters = list(range(m - BASELINE_YEARS, m + 1))
        fields = {w: winter_mean(tos, w).load() for w in winters}
        tos_anoms.append(
            fields[m] - sum(fields[w] for w in winters[:-1]) / BASELINE_YEARS)

    # winter pr composite from local daily pr
    pr = open_daily(member, "pr")
    pr_anoms = []
    for m in mids:
        winters = list(range(m - BASELINE_YEARS, m + 1))
        fields = {w: winter_mean(pr, w).load() for w in winters}
        pr_anoms.append(
            fields[m] - sum(fields[w] for w in winters[:-1]) / BASELINE_YEARS)

    # extremes on the Atlantic sector from local daily pr and tas
    pr_sec = to_sector(pr)
    tas_sec = to_sector(open_daily(member, "tas"))
    rx_diffs, fd_diffs = [], []
    for start in starts:
        y0, y1 = start - BASELINE_YEARS, start + BASELINE_YEARS - 1
        pr_win = pr_sec.sel(time=slice(f"{y0}-01-01", f"{y1}-12-31")).load()
        tas_win = (tas_sec.sel(time=slice(f"{y0}-01-01", f"{y1}-12-31"))
                   .load().rename("tasmin"))
        rx5day = xclim.indicators.atmos.max_n_day_precipitation_amount(
            pr=pr_win, window=5, freq="YS")
        frost = xclim.indicators.atmos.frost_days(tasmin=tas_win, freq="YS")
        rx_diffs.append(decade_mean(rx5day, start, y1)
                        - decade_mean(rx5day, y0, start - 1))
        fd_diffs.append(decade_mean(frost, start, y1)
                        - decade_mean(frost, y0, start - 1))

    print(f"{member}: {len(mids)} winter + {len(starts)} extreme events "
          f"[{time.time() - t0:.0f}s]", flush=True)
    return tos_anoms, pr_anoms, rx_diffs, fd_diffs


def plot_tos_pr(tos_comp, pr_comp, n, fname):
    """Two-panel: curvilinear tos SST + regular-grid pr."""
    proj = ccrs.Robinson(central_longitude=-30)
    fig, axes = plt.subplots(1, 2, figsize=(15, 5),
                             subplot_kw={"projection": proj})
    specs = [
        (tos_comp, "winter SST (tos) anomaly", "\N{DEGREE SIGN}C", "RdBu_r",
         tos_comp["longitude"], tos_comp["latitude"]),
        (pr_comp, "winter precipitation anomaly", "mm day$^{-1}$", "BrBG",
         pr_comp["lon"], pr_comp["lat"]),
    ]
    for ax, (field, title, unit, cmap, x, y) in zip(axes, specs):
        vmax = float(np.nanpercentile(np.abs(field.values), 99.5))
        pcm = ax.pcolormesh(x, y, field.values, transform=ccrs.PlateCarree(),
                            cmap=cmap, vmin=-vmax, vmax=vmax, shading="auto")
        ax.coastlines(lw=0.5)
        ax.plot([LON_BOUNDS[0], LON_BOUNDS[1], LON_BOUNDS[1], LON_BOUNDS[0],
                 LON_BOUNDS[0]],
                [LAT_BOUNDS[0], LAT_BOUNDS[0], LAT_BOUNDS[1], LAT_BOUNDS[1],
                 LAT_BOUNDS[0]], transform=ccrs.PlateCarree(), color="k",
                lw=1.0)
        ax.set_global()
        ax.set_title(title, fontsize=10)
        fig.colorbar(pcm, ax=ax, shrink=0.6, label=unit)
    fig.suptitle(
        f"Composite of {n} SPG1 events, MPI-ESM1-2-LR grand ensemble "
        "hist+ssp245\n(true SST index; mid-event winter minus preceding "
        "10 winters)", fontsize=12)
    fig.savefig(FIGDIR / fname, dpi=150, bbox_inches="tight")
    print(f"Wrote {fname}", flush=True)


def main():
    events = pd.read_csv(DATADIR / f"{TOS_STEM}_events.csv")
    events["mid"] = ((events.start + events.end) / 2).round().astype(int)
    events = events[(events.mid - BASELINE_YEARS >= 1851)
                    & (events.start - BASELINE_YEARS >= 1851)
                    & (events.start + BASELINE_YEARS - 1 <= 2100)]
    tasks = [
        (member, grp.start.astype(int).tolist(), grp.mid.tolist())
        for member, grp in events.groupby("member", sort=False)
    ]
    print(f"{len(events)} usable events from {len(tasks)} members", flush=True)

    tos_all, pr_all, rx_all, fd_all = [], [], [], []
    with ProcessPoolExecutor(max_workers=6) as pool:
        for tos_a, pr_a, rx_d, fd_d in pool.map(member_task, tasks):
            tos_all += tos_a
            pr_all += pr_a
            rx_all += rx_d
            fd_all += fd_d

    tos_comp = sum(tos_all) / len(tos_all)
    pr_comp = sum(pr_all) / len(pr_all) * 86400.0
    rx_comp = sum(rx_all) / len(rx_all)
    fd_comp = sum(fd_all) / len(fd_all)

    xr.Dataset({"tos_anomaly": tos_comp}).to_netcdf(
        DATADIR / "SPG1_composite_MPIGE_tos_winter_sst.nc")
    xr.Dataset({"pr_anomaly": pr_comp}).to_netcdf(
        DATADIR / "SPG1_composite_MPIGE_tos_winter_pr.nc")
    xr.Dataset({"rx5day_diff": rx_comp, "frost_days_diff": fd_comp}
               ).to_netcdf(DATADIR / "SPG1_composite_MPIGE_tos_extremes.nc")

    n = len(tos_all)
    plot_tos_pr(tos_comp, pr_comp, n,
                "SPG1_composite_MPIGE_tos_winter.png")
    plot_map(
        rx_comp,
        f"RX5day change, {len(rx_all)} SPG1 events (SST index), "
        "MPI-ESM1-2-LR grand ensemble\n(event decade minus preceding decade)",
        "mm", "BrBG", "SPG1_composite_MPIGE_tos_extremes_rx5day.png")
    plot_map(
        fd_comp,
        f"Frost days change, {len(fd_all)} SPG1 events (SST index), "
        "MPI-ESM1-2-LR grand ensemble\n(event decade minus preceding decade; "
        "from daily-mean tas)",
        "days yr$^{-1}$", "RdBu_r",
        "SPG1_composite_MPIGE_tos_extremes_frostdays.png")


if __name__ == "__main__":
    main()
