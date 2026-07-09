"""Apply the PROMOTE SPG1 event definition to the MPI-ESM-TRSF Holocene transient.

SPG1 (PROMOTE MS2.1/2.2 report, revised June 2026, doi:10.5281/zenodo.21223289):
  Region : whole SPG (Fig. D.1c) = 50-60N, 60W-0W
  X      : area-mean winter (DJFM) mean SST
  Event  : the decadal (10-yr) running mean of X falls by more than
           0.5 degC over 10 years

SPG1P (persistent variant): subset of SPG1 where X subsequently remains at
or below the baseline value at the start of the event for at least 10 years.
Here the baseline is the running mean 10 years before the first flagged year
(i.e. where the decline started), and persistence is tested on the running
mean for the 10 years after the last flagged year.

Usage:
  python spg1_events.py [sst_file.nc]
"""

import calendar
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

REPO = Path(__file__).parent
FIGDIR = REPO / "results" / "figures"
DATADIR = REPO / "results" / "data"
DEFAULT_FILE = (
    REPO / "holocene_transients" / "MPI_ESM_TRSF"
    / "sst_Amon_MPI_ESM_TRSF_slo0043_100101_885012.nc"
)

LAT_BOUNDS = (50.0, 60.0)
LON_BOUNDS = (-60.0, 0.0)  # 300-360E on a 0-360 grid
THRESHOLD = -0.5  # degC change of decadal running mean over 10 years
WINDOW = 10  # years, running mean and change interval


def area_mean_monthly_sst(path):
    """Area-weighted (cos lat) monthly mean SST over the SPG box, in degC."""
    ds = xr.open_dataset(path, decode_times=False)

    # time axis is "day as %Y%m%d.%f"
    tvals = ds["time"].values
    years = (tvals // 1e4).astype(int)
    months = (tvals // 1e2).astype(int) % 100

    lon_lo, lon_hi = LON_BOUNDS[0] % 360, LON_BOUNDS[1] % 360 or 360.0
    lat = ds["lat"]
    lat_slice = (
        slice(LAT_BOUNDS[1], LAT_BOUNDS[0])
        if lat[0] > lat[-1]
        else slice(LAT_BOUNDS[0], LAT_BOUNDS[1])
    )
    box = ds["sst"].sel(lat=lat_slice, lon=slice(lon_lo, lon_hi)).load()

    weights = np.cos(np.deg2rad(box["lat"]))
    series = box.weighted(weights).mean(dim=("lat", "lon")).values - 273.15
    return pd.DataFrame({"year": years, "month": months, "sst": series})


def winter_djfm_mean(monthly):
    """DJFM mean SST, weighted by days in month; winter labelled by its JFM year.

    If `monthly` has no "days" column, Gregorian month lengths are assumed
    (for other calendars, e.g. 360_day, supply the column).
    """
    monthly = monthly.copy()
    monthly["winter"] = np.where(
        monthly["month"] == 12, monthly["year"] + 1, monthly["year"]
    )
    djfm = monthly[monthly["month"].isin([12, 1, 2, 3])].copy()
    if "days" not in djfm:
        djfm["days"] = [
            calendar.monthrange(y, m)[1]
            for y, m in zip(djfm["year"], djfm["month"])
        ]

    # keep only complete winters (4 months)
    counts = djfm.groupby("winter")["month"].count()
    complete = counts[counts == 4].index
    djfm = djfm[djfm["winter"].isin(complete)]

    def wmean(g):
        return np.average(g["sst"], weights=g["days"])

    return djfm.groupby("winter").apply(wmean, include_groups=False)


def find_events(winter_sst):
    """Years where the decadal running mean fell by >0.5 degC over 10 years."""
    running = winter_sst.rolling(WINDOW, center=True).mean()
    change = running - running.shift(WINDOW)
    in_event = change < THRESHOLD

    events = []
    for year, flag in in_event.items():
        if flag and events and events[-1]["end"] == year - 1:
            events[-1]["end"] = year
        elif flag:
            events.append({"start": year, "end": year})
    for ev in events:
        span = change.loc[ev["start"] : ev["end"]]
        ev["peak_year"] = span.idxmin()
        ev["peak_drop_degC"] = span.min()
        ev["persistent"] = is_persistent(running, ev["start"], ev["end"])
    return running, change, pd.DataFrame(events)


def is_persistent(running, start, end):
    """SPG1P: running mean stays at or below the pre-event baseline for the
    10 years following the event. Baseline = running mean 10 years before the
    first flagged year (the start of the decline)."""
    baseline_year = start - WINDOW
    after = running.loc[end + 1 : end + WINDOW]
    if baseline_year not in running.index or len(after) < WINDOW:
        return False  # runs off the ends of the series: cannot be assessed
    baseline = running.loc[baseline_year]
    if np.isnan(baseline) or after.isna().any():
        return False
    return bool((after <= baseline).all())


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_FILE
    print(f"Reading {path}")
    monthly = area_mean_monthly_sst(path)
    winter = winter_djfm_mean(monthly)
    running, change, events = find_events(winter)
    stem = path.stem.replace("sst_Amon_", "SPG1_")
    write_outputs(winter, running, change, events, stem, "MPI-ESM-TRSF")


def write_outputs(winter, running, change, events, stem, run_label):
    """CSV, event listing and two-panel timeseries plot for one simulation."""
    out = pd.DataFrame(
        {
            "winter_sst_degC": winter,
            "decadal_running_mean_degC": running,
            "change_over_10yr_degC": change,
            "spg1_event": (change < THRESHOLD).astype(int),
        }
    )
    FIGDIR.mkdir(parents=True, exist_ok=True)
    DATADIR.mkdir(parents=True, exist_ok=True)
    out.to_csv(DATADIR / f"{stem}_timeseries.csv", index_label="winter_year")
    events.to_csv(DATADIR / f"{stem}_events.csv", index=False)

    print(f"\nWinters analysed: {len(winter)} "
          f"({winter.index.min()}-{winter.index.max()})")
    n_persistent = int(events["persistent"].sum()) if len(events) else 0
    print(f"SPG1 events found: {len(events)} "
          f"(of which persistent, SPG1P: {n_persistent})")
    if len(events):
        print(events.to_string(index=False))

    fig, axes = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
    axes[0].plot(winter.index, winter, color="0.7", lw=0.4,
                 label="winter (DJFM) SST")
    axes[0].plot(running.index, running, color="k", lw=1,
                 label="decadal running mean")
    axes[0].set_ylabel("SPG SST (\N{DEGREE SIGN}C)")
    axes[0].legend(loc="upper right", fontsize=8)
    axes[0].set_title(
        "SPG1: whole-SPG (50-60\N{DEGREE SIGN}N, 60-0\N{DEGREE SIGN}W) "
        f"winter SST, {run_label}"
    )

    axes[1].plot(change.index, change, color="tab:blue", lw=0.6)
    axes[1].axhline(THRESHOLD, color="tab:red", ls="--",
                    label=f"SPG1 threshold ({THRESHOLD} \N{DEGREE SIGN}C / 10 yr)")
    axes[1].set_ylabel("10-yr change of running mean (\N{DEGREE SIGN}C)")
    axes[1].set_xlabel("model year")
    axes[1].legend(loc="lower right", fontsize=8)
    for _, ev in events.iterrows():
        colour = "tab:purple" if ev["persistent"] else "tab:red"
        alpha = 0.45 if ev["persistent"] else 0.25
        for ax in axes:
            ax.axvspan(ev["start"], ev["end"], color=colour, alpha=alpha)
    axes[0].axvspan(np.nan, np.nan, color="tab:red", alpha=0.25,
                    label="SPG1 event")
    axes[0].axvspan(np.nan, np.nan, color="tab:purple", alpha=0.45,
                    label="SPG1P (persistent)")
    axes[0].legend(loc="upper right", fontsize=8)

    fig.tight_layout()
    fig.savefig(FIGDIR / f"{stem}_timeseries.png", dpi=150)
    print(f"\nWrote {stem}_timeseries.csv, {stem}_events.csv, "
          f"{stem}_timeseries.png")


if __name__ == "__main__":
    main()
