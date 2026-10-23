"""Relate SPG1 events in MPI-ESM-TRSF to the AMOC.

Uses the annual max AMOC at 30N from Jiang et al.
(github.com/ZhiyiJiang/Transient-Holocene-AMOC, v3.2), whose time axis
(-7.95 to -0.101 ka BP, 7850 years) maps 1:1 onto model years 1001-8850 of
the local SST file. Compares against the SPG1 winter SST index and the 74
events found by spg1_events.py:

  1. decadal running means of AMOC and SPG SST, with event shading
  2. superposed-epoch composite of AMOC around event peak years
  3. joint distribution of concurrent 10-yr changes (AMOC vs SPG SST),
     marking the SPG1 event peaks and the peaks of AMOC-decline events
     (the SPG1 definition applied to the AMOC, threshold matched to give
     the same number of events)

Usage:
  python spg1_amoc_mpi.py
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from spg1_events import DATADIR, FIGDIR, REPO, WINDOW

AMOC_FILE = (REPO / "holocene_transients" / "MPI_ESM_TRSF"
             / "mpi43_moc30n_ann.nc")
STEM = "SPG1_MPI_ESM_TRSF_slo0043_100101_885012"
LAGS = np.arange(-40, 41)


def load_amoc():
    ds = xr.open_dataset(AMOC_FILE, decode_times=False)
    years = np.rint(ds["time"].values * 1000 + 8951).astype(int)
    return pd.Series(ds["annual_max_amoc_at_30n"].values, index=years,
                     name="amoc")


def find_amoc_events(change, threshold):
    """Merge consecutive years where the AMOC decadal change < threshold."""
    events = []
    for year, flag in (change < threshold).items():
        if flag and events and events[-1]["end"] == year - 1:
            events[-1]["end"] = year
        elif flag:
            events.append({"start": year, "end": year})
    for ev in events:
        span = change.loc[ev["start"]:ev["end"]]
        ev["peak_year"] = span.idxmin()
        ev["peak_drop_Sv"] = span.min()
    return pd.DataFrame(events)


def match_threshold(change, n_target):
    """Threshold (Sv) whose event count is closest to n_target."""
    candidates = np.arange(-0.5, -4.0, -0.01)
    counts = [len(find_amoc_events(change, t)) for t in candidates]
    best = int(np.argmin([abs(c - n_target) for c in counts]))
    return float(candidates[best])


def epoch_composite(series, centres, lags):
    """Mean and quartiles of series anomalies around centre years.

    Anomalies are taken relative to each event's own pre-event decade
    (lags -20..-11), mirroring the SPG1 baseline convention.
    """
    segments = []
    for c in centres:
        window = series.reindex(c + lags)
        base = series.reindex(np.arange(c - 20, c - 10)).mean()
        segments.append(window.values - base)
    seg = np.array(segments)
    return (np.nanmean(seg, axis=0),
            np.nanpercentile(seg, 25, axis=0),
            np.nanpercentile(seg, 75, axis=0))


def main():
    amoc = load_amoc()
    ts = pd.read_csv(DATADIR / f"{STEM}_timeseries.csv",
                     index_col="winter_model_year")
    events = pd.read_csv(DATADIR / f"{STEM}_events.csv")

    amoc_rm = amoc.rolling(WINDOW, center=True).mean()
    amoc_change = amoc_rm - amoc_rm.shift(WINDOW)
    sst_rm = ts["decadal_running_mean_degC"]
    sst_change = ts["change_over_10yr_degC"]

    # correlations on the common years
    common = amoc_rm.index.intersection(sst_rm.index)
    r_rm = pd.concat(
        [amoc_rm.reindex(common), sst_rm.reindex(common)], axis=1
    ).corr().iloc[0, 1]
    r_chg = pd.concat(
        [amoc_change.reindex(common), sst_change.reindex(common)], axis=1
    ).dropna().corr().iloc[0, 1]

    # lagged correlation of the decadal changes: AMOC leads for negative lags
    lag_r = {
        lag: pd.concat(
            [amoc_change.shift(lag).reindex(common),
             sst_change.reindex(common)], axis=1
        ).dropna().corr().iloc[0, 1]
        for lag in range(-30, 31)
    }
    best_lag = max(lag_r, key=lag_r.get)

    # AMOC decadal change concurrent with each event's SST drop
    ev_amoc_chg = amoc_change.reindex(events["peak_year"]).values
    n_decline = int((ev_amoc_chg < 0).sum())

    print(f"corr(decadal running means)          r = {r_rm:.2f}")
    print(f"corr(concurrent 10-yr changes)       r = {r_chg:.2f}")
    print(f"best lag for change corr: AMOC shift {best_lag:+d} yr "
          f"(r = {lag_r[best_lag]:.2f})")
    print(f"events with concurrent AMOC decline: {n_decline}/{len(events)}")
    print(f"mean AMOC 10-yr change at event peaks: "
          f"{np.nanmean(ev_amoc_chg):+.2f} Sv "
          f"(clim std of 10-yr change: {amoc_change.std():.2f} Sv)")

    # the converse: SPG SST decadal change at AMOC-decline event peaks
    threshold = match_threshold(amoc_change, len(events))
    aev = find_amoc_events(amoc_change, threshold)
    aev_sst_chg = sst_change.reindex(aev["peak_year"]).values
    aev_amoc_chg = aev["peak_drop_Sv"].values
    print(f"AMOC-decline events (< {threshold:.2f} Sv/decade): {len(aev)}")
    print(f"mean SPG SST 10-yr change at AMOC event peaks: "
          f"{np.nanmean(aev_sst_chg):+.2f} degC (median "
          f"{np.nanmedian(aev_sst_chg):+.2f}; clim std of 10-yr change: "
          f"{sst_change.std():.2f} degC)")
    print(f"AMOC event peaks with SPG cooling: "
          f"{int((aev_sst_chg < 0).sum())}/{len(aev)}; "
          f"beyond the SPG1 threshold (< -0.5 degC): "
          f"{int((aev_sst_chg < -0.5).sum())}/{len(aev)}")

    mean, q25, q75 = epoch_composite(amoc, events["peak_year"], LAGS)

    fig = plt.figure(figsize=(13, 9))
    ax1 = fig.add_subplot(2, 1, 1)
    ax1.plot(amoc_rm.index, amoc_rm, color="tab:blue", lw=0.7,
             label="AMOC at 30\N{DEGREE SIGN}N (decadal running mean)")
    ax1.set_ylabel("AMOC (Sv)", color="tab:blue")
    ax1b = ax1.twinx()
    ax1b.plot(sst_rm.index, sst_rm, color="k", lw=0.5, alpha=0.6,
              label="SPG winter SST (decadal running mean)")
    ax1b.set_ylabel("SPG SST (\N{DEGREE SIGN}C)")
    for _, ev in events.iterrows():
        ax1.axvspan(ev["start"], ev["end"], color="tab:red", alpha=0.25)
    ax1.set_title(
        f"MPI-ESM-TRSF: AMOC vs SPG SST (r = {r_rm:.2f}); "
        "red bands = SPG1 events"
    )
    ax1.set_xlabel("model year")

    ax2 = fig.add_subplot(2, 2, 3)
    ax2.fill_between(LAGS, q25, q75, color="tab:blue", alpha=0.25,
                     label="interquartile range")
    ax2.plot(LAGS, mean, color="tab:blue", lw=1.5, label="mean")
    ax2.axvline(0, color="0.5", ls=":")
    ax2.axhline(0, color="0.5", ls=":")
    ax2.set_xlabel("years relative to event peak")
    ax2.set_ylabel("AMOC anomaly (Sv)")
    ax2.set_title(f"AMOC around the {len(events)} SPG1 event peaks\n"
                  "(anomaly vs each event's pre-event decade)")
    ax2.legend(fontsize=8)

    ax3 = fig.add_subplot(2, 2, 4)
    both = pd.concat([sst_change.reindex(common),
                      amoc_change.reindex(common)], axis=1).dropna()
    ax3.plot(both.iloc[:, 0], both.iloc[:, 1], ".", ms=1, color="0.6",
             label="all years")
    ev_sst_chg = sst_change.reindex(events["peak_year"]).values
    ax3.plot(ev_sst_chg, ev_amoc_chg, "o", ms=4, color="tab:red",
             alpha=0.8, label=f"SPG1 event peaks ({len(events)})")
    ax3.plot(aev_sst_chg, aev_amoc_chg, "s", ms=4, color="tab:blue",
             alpha=0.8, label=f"AMOC event peaks ({len(aev)}); mean SST "
             f"change {np.nanmean(aev_sst_chg):+.2f}\N{DEGREE SIGN}C")
    ax3.axhline(threshold, color="tab:blue", ls="--", lw=0.8)
    ax3.axvline(-0.5, color="tab:red", ls="--", lw=0.8)
    ax3.axhline(0, color="0.5", ls=":", lw=0.5)
    ax3.axvline(0, color="0.5", ls=":", lw=0.5)
    ax3.set_xlabel("SPG SST 10-yr change (\N{DEGREE SIGN}C)")
    ax3.set_ylabel("AMOC 10-yr change (Sv)")
    ax3.set_title(f"Concurrent decadal changes (r = {r_chg:.2f})")
    ax3.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(FIGDIR / f"{STEM}_amoc.png", dpi=150)

    out = pd.DataFrame({"year_CE": amoc.index - 7000, "amoc_Sv": amoc,
                        "amoc_running_mean_Sv": amoc_rm,
                        "amoc_change_over_10yr_Sv": amoc_change})
    out.to_csv(DATADIR / f"{STEM}_amoc.csv", index_label="model_year")
    print(f"Wrote {STEM}_amoc.png and {STEM}_amoc.csv")


if __name__ == "__main__":
    main()
