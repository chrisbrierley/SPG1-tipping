"""Composite maps of SPG1 events in the UKESM1-0-LL historical ensemble.

Part A (13 historical members, 1850-2014, monthly ts and pr):
  SPG1 events are detected per member from the SPG-box mean of ts (skin
  temperature; = SST over ocean; no per-member tos is available). For every
  event the winter (DJFM) field of the event's middle winter minus the mean
  of the 10 winters before it is formed, and all events from all members are
  averaged: composite winter SST (ts) and precipitation maps.

Part B (r1i1p1f2 only, daily pr and tas, historical+ssp245):
  For the three r1i1p1f2 events found by spg1_events_ukesm.py, xclim is used
  to compute annual RX5day (max 5-day precipitation) and frost days for the
  10 years from the event start and the 10 years beforehand. Composite maps
  of the decade differences. NOTE: no daily tasmin is available, so frost
  days are computed from daily *mean* temperature (tas < 0 degC), an
  underestimate of true frost days.

Usage:
  python spg1_ukesm_composites.py
"""

import matplotlib

matplotlib.use("Agg")
import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
import xclim

from spg1_events import (
    DATADIR, FIGDIR, LAT_BOUNDS, LON_BOUNDS, REPO, find_events,
    winter_djfm_mean,
)

UKESM = REPO / "UKESM1_geog0121"
BASELINE_YEARS = 10
FIRST_WINTER = 1851

xclim.set_options(cf_compliance="log", data_validation="log")


def open_member(member_dir, var):
    return xr.open_mfdataset(
        sorted(member_dir.glob(f"{var}_Amon_*.nc")),
        combine="by_coords", use_cftime=True,
        data_vars="minimal", coords="minimal", compat="override",
    )[var]


def box_mean(da):
    """cos(lat)-weighted mean over the SPG box (land not masked)."""
    box = da.sel(
        lat=slice(*LAT_BOUNDS),
        lon=slice(LON_BOUNDS[0] % 360, (LON_BOUNDS[1] - 1e-6) % 360 + 1e-6),
    )
    return box.weighted(np.cos(np.deg2rad(box["lat"]))).mean(("lat", "lon"))


def member_events(ts):
    """SPG1 events from the SPG-box winter mean of a member's ts (degC)."""
    monthly = pd.DataFrame(
        {
            "year": ts["time"].dt.year.values,
            "month": ts["time"].dt.month.values,
            "sst": box_mean(ts).load().values - 273.15,
            "days": 30,  # 360-day calendar
        }
    )
    winter = winter_djfm_mean(monthly)
    _, _, events = find_events(winter)
    return events


def winter_fields(da, winters):
    """Equal-weight DJFM mean field per requested winter (360-day calendar)."""
    key = da["time"].dt.year.values * 100 + da["time"].dt.month.values
    pos = {k: n for n, k in enumerate(key)}
    out = {}
    for w in winters:
        idx = [pos[(w - 1) * 100 + 12]] + [pos[w * 100 + m] for m in (1, 2, 3)]
        out[w] = da.isel(time=idx).mean("time").load()
    return out


def event_anomalies(da, mids):
    """Mid-event winter minus the preceding 10 winters, for each event."""
    winters = sorted({w for m in mids
                      for w in range(m - BASELINE_YEARS, m + 1)})
    fields = winter_fields(da, winters)
    return [
        fields[m]
        - sum(fields[w] for w in range(m - BASELINE_YEARS, m)) / BASELINE_YEARS
        for m in mids
    ]


def ensemble_winter_composites():
    members = sorted(
        (UKESM / "historical").glob("ens-r*"),
        key=lambda p: int(p.name.split("-r")[1]),
    )
    ts_anoms, pr_anoms, n_events = [], [], 0
    for mdir in members:
        ts = open_member(mdir, "ts")
        events = member_events(ts)
        mids = ((events["start"] + events["end"]) / 2).round().astype(int)
        mids = [m for m in mids if m - BASELINE_YEARS >= FIRST_WINTER]
        print(f"{mdir.name}: {len(events)} events, {len(mids)} usable "
              f"(mid years: {mids})")
        if not mids:
            continue
        n_events += len(mids)
        ts_anoms += event_anomalies(ts, mids)
        pr_anoms += event_anomalies(open_member(mdir, "pr"), mids)

    ts_comp = sum(ts_anoms) / len(ts_anoms)  # K difference == degC
    pr_comp = sum(pr_anoms) / len(pr_anoms) * 86400.0  # kg m-2 s-1 -> mm/day
    print(f"Ensemble composite over {n_events} events "
          f"from {len(members)} members")
    return ts_comp, pr_comp, n_events


def decade_mean(annual, y0, y1):
    sel = annual.sel(time=annual["time"].dt.year.isin(range(y0, y1 + 1)))
    return sel.mean("time")


def extreme_composites(events_csv):
    events = pd.read_csv(events_csv)
    pr_files = sorted((UKESM / "additional_files").glob("pr_day_*_historical_*.nc")) \
        + sorted((UKESM / "additional_files").glob("pr_day_*_ssp245_*.nc"))
    tas_files = sorted((UKESM / "additional_files").glob("tas_day_*_historical_*.nc")) \
        + sorted((UKESM / "additional_files").glob("tas_day_*_ssp245_*.nc"))
    opts = dict(combine="by_coords", use_cftime=True,
                data_vars="minimal", coords="minimal", compat="override")
    pr = xr.open_mfdataset(pr_files, **opts)["pr"]
    tas = xr.open_mfdataset(tas_files, **opts)["tas"]

    rx_diffs, fd_diffs = [], []
    for start in events["start"]:
        y0, y1 = start - BASELINE_YEARS, start + BASELINE_YEARS - 1
        print(f"Event starting {start}: decades {y0}-{start - 1} vs "
              f"{start}-{y1}")
        window = slice(f"{y0}-01-01", f"{y1}-12-30")
        pr_win = pr.sel(time=window).load()
        tas_win = tas.sel(time=window).load().rename("tasmin")

        rx5day = xclim.indicators.atmos.max_n_day_precipitation_amount(
            pr=pr_win, window=5, freq="YS"
        )
        frost = xclim.indicators.atmos.frost_days(tasmin=tas_win, freq="YS")

        rx_diffs.append(decade_mean(rx5day, start, y1)
                        - decade_mean(rx5day, y0, start - 1))
        fd_diffs.append(decade_mean(frost, start, y1)
                        - decade_mean(frost, y0, start - 1))

    return (sum(rx_diffs) / len(rx_diffs),
            sum(fd_diffs) / len(fd_diffs), len(events))


def plot_pair(fields, titles, units, fname, suptitle):
    proj = ccrs.Robinson(central_longitude=-30)
    fig, axes = plt.subplots(
        1, 2, figsize=(15, 5), subplot_kw={"projection": proj}
    )
    for ax, field, title, unit in zip(axes, fields, titles, units):
        vmax = float(np.nanpercentile(np.abs(field.values), 99.5))
        pcm = ax.pcolormesh(
            field["lon"], field["lat"], field.values,
            transform=ccrs.PlateCarree(),
            cmap="RdBu_r" if "SST" in title or "frost" in title else "BrBG",
            vmin=-vmax, vmax=vmax,
        )
        ax.coastlines(lw=0.5)
        ax.plot(
            [LON_BOUNDS[0], LON_BOUNDS[1], LON_BOUNDS[1],
             LON_BOUNDS[0], LON_BOUNDS[0]],
            [LAT_BOUNDS[0], LAT_BOUNDS[0], LAT_BOUNDS[1],
             LAT_BOUNDS[1], LAT_BOUNDS[0]],
            transform=ccrs.PlateCarree(), color="k", lw=1.0,
        )
        ax.set_global()
        ax.set_title(title, fontsize=10)
        fig.colorbar(pcm, ax=ax, shrink=0.6, label=unit)
    fig.suptitle(suptitle, fontsize=12)
    fig.savefig(FIGDIR / fname, dpi=150, bbox_inches="tight")
    print(f"Wrote {fname}")


def main():
    ts_comp, pr_comp, n_ens = ensemble_winter_composites()
    xr.Dataset({"ts_anomaly": ts_comp, "pr_anomaly": pr_comp}).to_netcdf(
        DATADIR / "SPG1_composite_UKESM_ensemble_winter.nc"
    )
    plot_pair(
        [ts_comp, pr_comp],
        ["winter SST (ts) anomaly", "winter precipitation anomaly"],
        ["\N{DEGREE SIGN}C", "mm day$^{-1}$"],
        "SPG1_composite_UKESM_ensemble_winter.png",
        f"Composite of {n_ens} SPG1 events, 13 UKESM1-0-LL historical "
        "members\n(mid-event winter minus preceding 10 winters)",
    )

    rx_comp, fd_comp, n_ev = extreme_composites(
        DATADIR / "SPG1_UKESM1-0-LL_historical-ssp245_r1i1p1f2_events.csv"
    )
    xr.Dataset({"rx5day_diff": rx_comp, "frost_days_diff": fd_comp}).to_netcdf(
        DATADIR / "SPG1_composite_UKESM_extremes_r1i1p1f2.nc"
    )
    plot_pair(
        [rx_comp, fd_comp],
        ["RX5day change", "frost days change (from daily-mean tas)"],
        ["mm", "days yr$^{-1}$"],
        "SPG1_composite_UKESM_extremes_r1i1p1f2.png",
        f"Composite of {n_ev} SPG1 events, UKESM1-0-LL hist+ssp245 r1i1p1f2\n"
        "(event decade minus preceding decade, annual xclim indices)",
    )


if __name__ == "__main__":
    main()
