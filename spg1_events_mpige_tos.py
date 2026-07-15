"""SPG1/SPG1P events in the MPI-ESM1-2-LR grand ensemble from true SST (tos).

Supersedes spg1_events_mpige.py, which used daily near-surface air
temperature (tas) as an SST proxy. Here the SPG1 index is the SPG-box
cos(lat)-weighted mean of monthly tos (Omon, native curvilinear grid),
streamed from ESGF via OPeNDAP (URLs in esgf_missing_files.csv). 30 members,
historical+ssp245, winters 1851-2100.

Only the SPG-box hyperslab of each remote file is requested. tos is already
in degC. The proleptic-Gregorian calendar means DJFM winters are weighted by
real month lengths.

Outputs (results/):
  SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble_tos_events.csv
  SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble_tos_timeseries.csv
  SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble_tos.png

Usage:
  python spg1_events_mpige_tos.py
"""

import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from spg1_events import (
    DATADIR, FIGDIR, LAT_BOUNDS, LON_BOUNDS, THRESHOLD, find_events,
    winter_djfm_mean,
)

REPO = DATADIR.parent.parent
MANIFEST = REPO / "esgf_missing_files.csv"
STEM = "SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble_tos"
MEMBERS = [f"r{i}i1p1f1" for i in range(1, 31)]


def member_urls(member):
    man = pd.read_csv(MANIFEST)
    sel = man[
        (man.get("source_id") == "MPI-ESM1-2-LR")
        & (man.variable == "tos") & (man.member == member)
        & (man.experiment.isin(["historical", "ssp245"]))
    ].sort_values("filename")
    return sel.opendap_url.tolist()


def box_geometry(url):
    """j/i slice, in-box mask and cos(lat) weights from one remote file."""
    ds = xr.open_dataset(url, use_cftime=True)
    lon = ((ds["longitude"] + 180) % 360) - 180
    in_box = (
        (ds["latitude"] >= LAT_BOUNDS[0]) & (ds["latitude"] <= LAT_BOUNDS[1])
        & (lon >= LON_BOUNDS[0]) & (lon <= LON_BOUNDS[1])
    )
    jj, ii = np.where(in_box.values)
    sub = dict(j=slice(jj.min(), jj.max() + 1),
               i=slice(ii.min(), ii.max() + 1))
    mask = in_box.isel(**sub)
    weights = np.cos(np.deg2rad(ds["latitude"].isel(**sub))).where(mask, 0.0)
    return sub, mask, weights


def file_box_series(url, sub, mask, weights, attempts=4):
    """Monthly SPG-box mean tos (degC) from one remote file."""
    for attempt in range(attempts):
        try:
            ds = xr.open_dataset(url, use_cftime=True)
            tos = ds["tos"].isel(**sub).where(mask).load()
            mean = tos.weighted(weights).mean(dim=("j", "i"))
            return pd.DataFrame({
                "year": ds["time"].dt.year.values,
                "month": ds["time"].dt.month.values,
                "sst": mean.values,
            })
        except (OSError, RuntimeError) as err:
            if attempt == attempts - 1:
                raise
            print(f"    retry {attempt + 1} ({url.split('/')[2]}): {err}",
                  flush=True)
            time.sleep(15)


EVENT_COLS = ["start", "end", "peak_year", "peak_drop_degC", "persistent"]


def process_member(member):
    t0 = time.time()
    urls = member_urls(member)
    sub, mask, weights = box_geometry(urls[0])
    monthly = pd.concat(
        [file_box_series(u, sub, mask, weights) for u in urls],
        ignore_index=True,
    )
    winter = winter_djfm_mean(monthly).loc[1851:2100]
    running, change, events = find_events(winter)
    if not len(events):
        events = pd.DataFrame(columns=EVENT_COLS)
    events.insert(0, "member", member)
    series = pd.DataFrame({
        "member": member,
        "winter_year": winter.index,
        "winter_sst_degC": winter.values,
        "decadal_running_mean_degC": running.values,
        "change_over_10yr_degC": change.values,
        "spg1_event": (change.values < THRESHOLD).astype(int),
    })
    n_p = int(events["persistent"].sum()) if len(events) else 0
    print(f"{member}: {len(events)} events ({n_p} persistent) "
          f"[{time.time() - t0:.0f}s]", flush=True)
    return series, events


def run_members(members, workers):
    """Return {member: (series, events)}; members that error are omitted."""
    done = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(process_member, m): m for m in members}
        for fut in as_completed(futures):
            m = futures[fut]
            try:
                done[m] = fut.result()
            except Exception as err:
                print(f"{m}: FAILED ({err})", flush=True)
    return done


def main():
    print(f"{len(MEMBERS)} members, tos over OPeNDAP", flush=True)
    done = run_members(MEMBERS, workers=6)
    missing = [m for m in MEMBERS if m not in done]
    if missing:
        print(f"Retrying {len(missing)} failed members serially: {missing}",
              flush=True)
        done.update(run_members(missing, workers=2))
    results = [done[m] for m in MEMBERS if m in done]

    series = pd.concat([r[0] for r in results], ignore_index=True)
    events = pd.concat([r[1] for r in results], ignore_index=True)
    events.to_csv(DATADIR / f"{STEM}_events.csv", index=False)
    series.to_csv(DATADIR / f"{STEM}_timeseries.csv", index=False)
    print(f"\nTotal: {len(events)} events, "
          f"{int(events.persistent.sum())} persistent")

    nrows = (len(MEMBERS) + 1) // 2
    fig, axes = plt.subplots(nrows, 2, figsize=(16, 1.4 * nrows),
                             sharex=True, sharey=True)
    for ax, member in zip(axes.T.ravel(), MEMBERS):
        s = series[series.member == member]
        ax.plot(s.winter_year, s.winter_sst_degC, color="0.8", lw=0.3)
        ax.plot(s.winter_year, s.decadal_running_mean_degC, color="k", lw=0.8)
        for ev in events[events.member == member].itertuples():
            ax.axvspan(ev.start, ev.end,
                       color="tab:purple" if ev.persistent else "tab:red",
                       alpha=0.45 if ev.persistent else 0.3)
        ax.set_ylabel(member.replace("i1p1f1", ""), rotation=0, ha="right",
                      va="center", fontsize=8)
    fig.suptitle(
        "SPG1 events, MPI-ESM1-2-LR grand ensemble hist+ssp245 (SPG-box "
        "winter tos SST):\nred = SPG1 event, purple = persistent (SPG1P)",
        fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(FIGDIR / f"{STEM}.png", dpi=150)
    print(f"Wrote {STEM}_events.csv, {STEM}_timeseries.csv, {STEM}.png")


if __name__ == "__main__":
    main()
