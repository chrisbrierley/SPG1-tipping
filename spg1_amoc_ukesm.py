"""Relate the UKESM hist+ssp370 ensemble SPG1 events to the AMOC.

AMOC 30N annual timeseries (amoc_timeseries_ann, 1850-2100) come from the
CVDP summary files in /data/oacd/geog0121/UKESM1_summary_files/SMILE_members.
Because ssp370 forces a large common AMOC decline (~15 to ~10 Sv), coupling
statistics are computed on member-minus-ensemble-mean anomalies (of the 13
members used in the SPG1 detection); the forced signal is shown separately.

Usage:
  python spg1_amoc_ukesm.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from spg1_events import DATADIR, FIGDIR, WINDOW

CVDP = Path("/data/oacd/geog0121/UKESM1_summary_files/SMILE_members")
STEM = "SPG1_UKESM1-0-LL_historical-ssp370_ensemble"
MEMBERS = ["r1", "r2", "r3", "r4", "r8", "r9", "r10", "r11", "r12",
           "r16", "r17", "r18", "r19"]
LAGS = np.arange(-40, 41)


def load_amoc():
    """Annual AMOC 30N per member as a year x member DataFrame.

    Not every CVDP file carries the AMOC diagnostics (r9 and r10 lack
    them); those members are skipped.
    """
    cols = {}
    for m in MEMBERS:
        f = CVDP / f"UKESM1-{m}_ssp370_1850-1900.cvdp_data.1850-2100.nc"
        ds = xr.open_dataset(f, decode_times=False)
        if "amoc_timeseries_ann" not in ds:
            print(f"{m}: no AMOC in CVDP file, skipping")
            continue
        da = ds["amoc_timeseries_ann"]
        cols[m] = pd.Series(da.values, index=da["TIME"].values.astype(int))
    return pd.DataFrame(cols)


def main():
    amoc = load_amoc()
    global MEMBERS
    MEMBERS = list(amoc.columns)
    events = pd.read_csv(DATADIR / f"{STEM}_events.csv")
    events = events[events.member.isin(MEMBERS)].reset_index(drop=True)
    print(f"{len(events)} events from members with AMOC data")
    ts = pd.read_csv(DATADIR / f"{STEM}_timeseries.csv")

    amoc_anom = amoc.sub(amoc.mean(axis=1), axis=0)
    amoc_rm = amoc.rolling(WINDOW, center=True).mean()
    anom_rm = amoc_anom.rolling(WINDOW, center=True).mean()
    anom_chg = anom_rm - anom_rm.shift(WINDOW)
    raw_chg = amoc_rm - amoc_rm.shift(WINDOW)

    sst_rm = ts.pivot(index="winter_year", columns="member",
                      values="decadal_running_mean_degC")[MEMBERS]
    sst_anom_rm = sst_rm.sub(sst_rm.mean(axis=1), axis=0)
    sst_anom_chg = sst_anom_rm - sst_anom_rm.shift(WINDOW)

    common = amoc.index.intersection(sst_rm.index)

    def pooled_corr(a, b, lag=0):
        pairs = pd.concat(
            [a.shift(lag).reindex(common).stack(),
             b.reindex(common).stack()], axis=1
        ).dropna()
        return pairs.corr().iloc[0, 1]

    r_rm = pooled_corr(anom_rm, sst_anom_rm)
    r_chg = pooled_corr(anom_chg, sst_anom_chg)
    lag_r = {lag: pooled_corr(anom_chg, sst_anom_chg, lag)
             for lag in range(-30, 31)}
    best_lag = max(lag_r, key=lag_r.get)

    ev_anom_chg = np.array([
        anom_chg.at[int(ev.peak_year), ev.member]
        for ev in events.itertuples()
    ])
    ev_raw_chg = np.array([
        raw_chg.at[int(ev.peak_year), ev.member]
        for ev in events.itertuples()
    ])
    clim_std = anom_chg.reindex(common).stack().std()

    print(f"corr(decadal running mean anomalies)  r = {r_rm:.2f}")
    print(f"corr(concurrent 10-yr anom changes)   r = {r_chg:.2f}")
    print(f"best lag: AMOC shift {best_lag:+d} yr (r = {lag_r[best_lag]:.2f})")
    print(f"events with AMOC anomaly decline: "
          f"{int((ev_anom_chg < 0).sum())}/{len(events)}  "
          f"(raw decline: {int((ev_raw_chg < 0).sum())}/{len(events)})")
    print(f"mean AMOC anom 10-yr change at event peaks: "
          f"{np.nanmean(ev_anom_chg):+.2f} Sv "
          f"(clim std: {clim_std:.2f} Sv)")

    # superposed epoch, each event against its own member's anomaly series
    segments = []
    for ev in events.itertuples():
        s = amoc_anom[ev.member]
        base = s.reindex(np.arange(ev.peak_year - 20,
                                   ev.peak_year - 10)).mean()
        segments.append(s.reindex(ev.peak_year + LAGS).values - base)
    seg = np.array(segments)
    mean = np.nanmean(seg, axis=0)
    q25, q75 = np.nanpercentile(seg, [25, 75], axis=0)

    fig = plt.figure(figsize=(13, 9))
    ax1 = fig.add_subplot(2, 1, 1)
    ax1.plot(amoc_rm.index, amoc_rm.values, color="0.7", lw=0.5)
    ax1.plot(amoc_rm.index, amoc_rm.mean(axis=1), color="tab:blue", lw=2,
             label="ensemble mean")
    for ev in events.itertuples():
        y = amoc_rm.at[int(ev.peak_year), ev.member]
        ax1.plot(ev.peak_year, y, "o", ms=5, color="tab:red", mec="k",
                 mew=0.3)
    ax1.plot([], [], "o", ms=5, color="tab:red", mec="k", mew=0.3,
             label="SPG1 event peaks")
    ax1.set_ylabel("AMOC at 30\N{DEGREE SIGN}N (Sv, decadal running mean)")
    ax1.set_xlabel("year")
    ax1.set_title(f"UKESM1-0-LL hist+ssp370: AMOC per member, with the "
                  f"{len(events)} SPG1 event peaks of the {len(MEMBERS)} "
                  "members holding AMOC")
    ax1.legend(fontsize=9)

    ax2 = fig.add_subplot(2, 2, 3)
    ax2.fill_between(LAGS, q25, q75, color="tab:blue", alpha=0.25,
                     label="interquartile range")
    ax2.plot(LAGS, mean, color="tab:blue", lw=1.5, label="mean")
    ax2.axvline(0, color="0.5", ls=":")
    ax2.axhline(0, color="0.5", ls=":")
    ax2.set_xlabel("years relative to event peak")
    ax2.set_ylabel("AMOC anomaly (Sv)")
    ax2.set_title(f"AMOC (minus ensemble mean) around the {len(events)} "
                  "event peaks\n(anomaly vs each event's pre-event decade)")
    ax2.legend(fontsize=8)

    ax3 = fig.add_subplot(2, 2, 4)
    cloud = pd.concat(
        [sst_anom_chg.reindex(common).stack(),
         anom_chg.reindex(common).stack()], axis=1).dropna()
    ax3.plot(cloud.iloc[:, 0], cloud.iloc[:, 1], ".", ms=1, color="0.6",
             label="all member-years")
    ev_sst_chg = np.array([
        sst_anom_chg.at[int(ev.peak_year), ev.member]
        for ev in events.itertuples()
    ])
    ax3.plot(ev_sst_chg, ev_anom_chg, "o", ms=4, color="tab:red",
             label="event peaks")
    ax3.axhline(0, color="0.5", ls=":", lw=0.5)
    ax3.axvline(0, color="0.5", ls=":", lw=0.5)
    ax3.set_xlabel("SPG SST anom 10-yr change (\N{DEGREE SIGN}C)")
    ax3.set_ylabel("AMOC anom 10-yr change (Sv)")
    ax3.set_title(f"Concurrent decadal anomaly changes (r = {r_chg:.2f})")
    ax3.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(FIGDIR / f"{STEM}_amoc.png", dpi=150)

    long = amoc.stack().rename("amoc_Sv").reset_index()
    long.columns = ["year", "member", "amoc_Sv"]
    long["amoc_anom_Sv"] = amoc_anom.stack().values
    long.to_csv(DATADIR / f"{STEM}_amoc.csv", index=False)
    print(f"Wrote {STEM}_amoc.png and {STEM}_amoc.csv")


if __name__ == "__main__":
    main()
