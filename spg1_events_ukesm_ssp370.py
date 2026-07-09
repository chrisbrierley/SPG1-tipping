"""SPG1/SPG1P events in UKESM1-0-LL historical+ssp370, all 13 ensemble members.

tos for r1i1p1f2 is read from the local folders; the other 12 members are
read remotely from the CEDA THREDDS server via OPeNDAP, using the URLs in
esgf_missing_files.csv. Only the SPG-box hyperslab is requested from the
remote files. Area weighting uses the local areacello; the SPG1 detection is
identical to spg1_events.py (360-day calendar: equal DJFM month weights).

Outputs:
  SPG1_UKESM1-0-LL_historical-ssp370_ensemble_events.csv
  SPG1_UKESM1-0-LL_historical-ssp370_ensemble_timeseries.csv
  SPG1_UKESM1-0-LL_historical-ssp370_ensemble.png

Usage:
  python spg1_events_ukesm_ssp370.py
"""

import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from spg1_events import (
    DATADIR, FIGDIR, LAT_BOUNDS, LON_BOUNDS, REPO, THRESHOLD, find_events,
    winter_djfm_mean,
)

UKESM = REPO / "UKESM1_geog0121"
MANIFEST = REPO / "esgf_missing_files.csv"
MEMBERS = ["r1", "r2", "r3", "r4", "r8", "r9", "r10", "r11", "r12",
           "r16", "r17", "r18", "r19"]
STEM = "SPG1_UKESM1-0-LL_historical-ssp370_ensemble"


def box_geometry():
    """j/i slices, in-box mask and areacello weights from the local files."""
    grid = xr.open_dataset(
        UKESM / "historical"
        / "tos_Omon_UKESM1-0-LL_historical_r1i1p1f2_gn_185001-194912.nc"
    )
    lon = ((grid["longitude"] + 180) % 360) - 180
    in_box = (
        (grid["latitude"] >= LAT_BOUNDS[0])
        & (grid["latitude"] <= LAT_BOUNDS[1])
        & (lon >= LON_BOUNDS[0]) & (lon <= LON_BOUNDS[1])
    )
    jj, ii = np.where(in_box.values)
    sub = dict(j=slice(jj.min(), jj.max() + 1),
               i=slice(ii.min(), ii.max() + 1))
    mask = in_box.isel(**sub)
    area = xr.open_dataset(
        next((UKESM / "additional_files").glob("areacello_*_gn.nc"))
    )["areacello"].isel(**sub)
    weights = area.fillna(0.0).where(mask, 0.0)
    return sub, mask, weights


def member_sources(member):
    """(label, openable path-or-URL) for historical + ssp370, in time order."""
    if member == "r1":
        return sorted(
            list((UKESM / "historical").glob("tos_Omon_*_r1i1p1f2_gn_*.nc"))
            + list((UKESM / "ssp370").glob("tos_Omon_*_r1i1p1f2_gn_*.nc"))
        )
    man = pd.read_csv(MANIFEST)
    sel = man[
        (man.variable == "tos")
        & (man.member == f"{member}i1p1f2")
        & (man.experiment.isin(["historical", "ssp370"]))
    ].sort_values("filename")
    return sel.opendap_url.tolist()


def box_series(source, sub, mask, weights, attempts=3):
    """Monthly SPG-box mean tos (degC) from one file, local or OPeNDAP."""
    for attempt in range(attempts):
        try:
            ds = xr.open_dataset(source, use_cftime=True)
            tos = ds["tos"].isel(**sub).where(mask).load()
            mean = tos.weighted(weights).mean(dim=("j", "i"))
            return pd.DataFrame(
                {
                    "year": ds["time"].dt.year.values,
                    "month": ds["time"].dt.month.values,
                    "sst": mean.values,
                    "days": 30,
                }
            )
        except OSError as err:
            if attempt == attempts - 1:
                raise
            print(f"  retry {attempt + 1} after error: {err}")
            time.sleep(10)


def main():
    sub, mask, weights = box_geometry()
    all_series, all_events = [], []
    for member in MEMBERS:
        t0 = time.time()
        monthly = pd.concat(
            [box_series(s, sub, mask, weights)
             for s in member_sources(member)],
            ignore_index=True,
        )
        winter = winter_djfm_mean(monthly)
        running, change, events = find_events(winter)
        events.insert(0, "member", member)
        all_events.append(events)
        all_series.append(pd.DataFrame(
            {
                "member": member,
                "winter_year": winter.index,
                "winter_sst_degC": winter.values,
                "decadal_running_mean_degC": running.values,
                "change_over_10yr_degC": change.values,
                "spg1_event": (change.values < THRESHOLD).astype(int),
            }
        ))
        n_p = int(events["persistent"].sum()) if len(events) else 0
        print(f"{member}: {len(events)} events ({n_p} persistent) "
              f"[{time.time() - t0:.0f}s]")

    events = pd.concat(all_events, ignore_index=True)
    series = pd.concat(all_series, ignore_index=True)
    events.to_csv(DATADIR / f"{STEM}_events.csv", index=False)
    series.to_csv(DATADIR / f"{STEM}_timeseries.csv", index=False)
    print(f"\nTotal: {len(events)} events, "
          f"{int(events.persistent.sum())} persistent")

    fig, axes = plt.subplots(
        len(MEMBERS), 1, figsize=(12, 1.6 * len(MEMBERS)),
        sharex=True, sharey=True,
    )
    for ax, member in zip(axes, MEMBERS):
        s = series[series.member == member]
        ax.plot(s.winter_year, s.winter_sst_degC, color="0.8", lw=0.4)
        ax.plot(s.winter_year, s.decadal_running_mean_degC, color="k", lw=0.9)
        for _, ev in events[events.member == member].iterrows():
            ax.axvspan(
                ev.start, ev.end,
                color="tab:purple" if ev.persistent else "tab:red",
                alpha=0.45 if ev.persistent else 0.3,
            )
        ax.set_ylabel(member, rotation=0, ha="right", va="center")
    axes[-1].set_xlabel("year")
    fig.suptitle(
        "SPG1 events, UKESM1-0-LL historical+ssp370 ensemble: winter SPG SST"
        " (grey), decadal running mean (black);\nred = SPG1 event, purple ="
        " persistent (SPG1P)",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(FIGDIR / f"{STEM}.png", dpi=150)
    print(f"Wrote {STEM}_events.csv, {STEM}_timeseries.csv, {STEM}.png")


if __name__ == "__main__":
    main()
