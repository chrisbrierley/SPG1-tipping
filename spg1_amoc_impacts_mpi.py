"""Temperature and precipitation impacts of AMOC weakening in MPI-ESM-TRSF,
for comparison with the SPG1 event composites.

Three estimates of the winter (DJFM) SST, tas and pr response, and of the
annual-mean pr response, all on the same decadal footing as the SPG1
definition:

  A. SPG1 composite: the 74 SPG1 events (spg1_events.py), mid-event winter
     (or year) minus the mean of the preceding 10 (as spg1_composite.py);
  B. AMOC-decline composite: "events" where the decadal running mean of the
     annual 30N AMOC (Jiang et al.; see spg1_amoc_mpi.py) falls by more than
     a threshold over 10 years. The threshold is chosen so the number of
     AMOC events matches the number of SPG1 events (equal selection
     strength). Same mid-event-minus-preceding-decade anomaly as A;
  C. Regressions: at each grid point the 10-yr change of the decadal
     running mean of the field regressed on the 10-yr change of (i) the
     decadal running-mean AMOC and (ii) the SPG1 index (decadal running-mean
     SPG winter SST), each scaled to a one-standard-deviation decline of
     its index so the two patterns share a colour scale. The 10-yr
     differencing removes the slow orbital trend.

The AMOC events are then split by whether they overlap an SPG1 event, to
separate the AMOC-only response from the response with SPG cooling.

Composite maps are stippled where fewer than AGREE_FRAC of the events have
an anomaly of the same sign as the composite mean.

Seasonal fields for every year (~0.6 GB per variable and season) are
cached in $SPG1_CACHE (default results/data); they are regenerable. Annual
means are calendar-year (Jan-Dec) means labelled by that year; winters are
labelled by their JFM year.

Usage:
  SPG1_CACHE=/some/scratch python spg1_amoc_impacts_mpi.py
"""

import calendar
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from spg1_amoc_mpi import (
    STEM, find_amoc_events, load_amoc, match_threshold,
)
from spg1_events import DATADIR, FIGDIR, LAT_BOUNDS, LON_BOUNDS, WINDOW

SRC = ("/data/oacd/input_for_cvdp/MPI_ESM_TRSF/"
       "{var}_Amon_MPI_ESM_TRSF_slo0043_100101_885012.nc")
CACHEDIR = Path(os.environ.get("SPG1_CACHE", DATADIR))
SEASON_MONTHS = {"winter": [12, 1, 2, 3], "annual": list(range(1, 13))}
ROWS = {  # name: (var, season, scale, offset, label, units, cmap)
    "sst": ("sst", "winter", 1.0, -273.15, "winter SST",
            "\N{DEGREE SIGN}C", "RdBu_r"),
    "tas": ("tas", "winter", 1.0, -273.15, "winter surface air temperature",
            "\N{DEGREE SIGN}C", "RdBu_r"),
    "pr": ("pr", "winter", 86400.0, 0.0, "winter precipitation",
           "mm day$^{-1}$", "BrBG"),
    "pr_ann": ("pr", "annual", 86400.0, 0.0, "annual-mean precipitation",
               "mm day$^{-1}$", "BrBG"),
}
BASELINE_YEARS = 10
OVERLAP_YEARS = 5  # AMOC and SPG1 events this close count as coincident
AGREE_FRAC = 2 / 3  # stipple composites where fewer events share the mean sign
AGREE_LABEL = "two-thirds"
# North Atlantic / Europe sector used for pattern correlations
SECTOR_LAT = (20.0, 80.0)
SECTOR_LON = (-90.0, 40.0)


def seasonal_fields(row):
    """Day-weighted seasonal mean field for every complete season (cached).

    Returned with dimension "year": the JFM year for winter (DJFM), the
    calendar year for annual means.
    """
    var, season, scale, offset = ROWS[row][:4]
    cache = CACHEDIR / f"MPI_ESM_TRSF_{season}_{var}.nc"
    if cache.exists():
        da = xr.open_dataarray(cache)
        return da.rename(winter="year") if "winter" in da.dims else da
    print(f"Computing {season} {var} fields", flush=True)
    ds = xr.open_dataset(SRC.format(var=var), decode_times=False)
    tvals = ds["time"].values
    years = (tvals // 1e4).astype(int)
    months = (tvals // 1e2).astype(int) % 100
    data = ds[var].values  # (time, lat, lon), loads ~7 GB

    wanted = SEASON_MONTHS[season]
    # a December belongs to the following year's winter
    labels_all = (np.where(months == 12, years + 1, years)
                  if season == "winter" else years)
    in_season = np.isin(months, wanted)
    out, labels = [], []
    for w in np.unique(labels_all[in_season]):
        idx = np.flatnonzero(in_season & (labels_all == w))
        if len(idx) != len(wanted):
            continue
        days = np.array([calendar.monthrange(years[i], months[i])[1]
                         for i in idx], dtype=float)
        out.append(np.tensordot(days / days.sum(), data[idx], axes=1))
        labels.append(w)
    da = xr.DataArray(
        np.array(out, dtype=np.float32) * scale + offset,
        coords={"year": labels, "lat": ds["lat"].values,
                "lon": ds["lon"].values},
        dims=("year", "lat", "lon"), name=var,
    )
    da.to_netcdf(cache)
    return da


def overlaps(ev, others):
    return bool(((others["start"] <= ev["end"] + OVERLAP_YEARS)
                 & (others["end"] >= ev["start"] - OVERLAP_YEARS)).any())


def composite(field, mids, valid):
    """Mean over events of the mid-event season minus the preceding 10.

    Also returns the fraction of events sharing the sign of the mean,
    masked outside valid (points where the field actually varies).
    """
    first, last = int(field["year"][0]), int(field["year"][-1])
    mids = [m for m in mids if m - BASELINE_YEARS >= first and m <= last]
    anoms = [
        field.sel(year=m)
        - field.sel(year=slice(m - BASELINE_YEARS, m - 1)).mean("year")
        for m in mids
    ]
    anoms = xr.concat(anoms, "event")
    mean = anoms.mean("event")
    # fraction of events whose anomaly has the same sign as the mean
    agree = (np.sign(anoms) == np.sign(mean)).mean("event")
    return mean, len(mids), agree.where(valid)


def regression(field, index_change):
    """Slope of decadal field change on a decadal index change (per unit)."""
    rm = field.rolling(year=WINDOW, center=True).mean()
    dfield = rm - rm.shift(year=WINDOW)
    x = xr.DataArray(index_change.reindex(field["year"].values).values,
                     coords={"year": field["year"]}, dims="year")
    ok = x.notnull() & dfield.isel(lat=0, lon=0, drop=True).notnull()
    x, dfield = x.where(ok, drop=True), dfield.where(ok, drop=True)
    xa = x - x.mean()
    ya = dfield - dfield.mean("year")
    slope = (xa * ya).sum("year") / (xa ** 2).sum("year")
    corr = slope * xa.std() / ya.std("year")
    return slope, corr


def pattern_corr(a, b):
    """Area-weighted centred pattern correlation over the N Atlantic sector."""
    def sector(da):
        da = da.assign_coords(lon=((da["lon"] + 180) % 360) - 180).sortby("lon")
        lat = da["lat"]
        lat_sl = (slice(*SECTOR_LAT[::-1]) if lat[0] > lat[-1]
                  else slice(*SECTOR_LAT))
        return da.sel(lat=lat_sl, lon=slice(*SECTOR_LON))
    a, b = sector(a), sector(b)
    w = np.cos(np.deg2rad(a["lat"])) * xr.ones_like(a)
    am = (a * w).sum() / w.sum()
    bm = (b * w).sum() / w.sum()
    cov = (w * (a - am) * (b - bm)).sum()
    return float(cov / np.sqrt((w * (a - am) ** 2).sum()
                               * (w * (b - bm) ** 2).sum()))


def box_mean(da):
    lat = da["lat"]
    lat_sl = (slice(LAT_BOUNDS[1], LAT_BOUNDS[0]) if lat[0] > lat[-1]
              else slice(*LAT_BOUNDS))
    box = da.sel(lat=lat_sl, lon=slice(LON_BOUNDS[0] % 360, 360))
    return float(box.weighted(np.cos(np.deg2rad(box["lat"]))).mean())


def stippled_frac(agree):
    """Area fraction of valid grid points below the sign-agreement cut."""
    w = np.cos(np.deg2rad(agree["lat"])) * agree.notnull()
    return float((w * (agree < AGREE_FRAC)).sum() / w.sum())


def plot_grid(panels, col_titles, fname, suptitle, unit_suffix="",
              stipple=None):
    """Rows = variable/season, columns = estimates.

    The columns of each row share a symmetric colour scale (clipped at the
    99.5th percentile). stipple, if given, holds a sign-agreement field per
    panel; grid points below AGREE_FRAC are stippled.
    """
    proj = ccrs.Robinson(central_longitude=-30)
    nrow, ncol = len(panels), len(col_titles)
    fig, axes = plt.subplots(nrow, ncol, figsize=(5.2 * ncol, 3.1 * nrow),
                             subplot_kw={"projection": proj}, squeeze=False)
    for r, (row, fields) in enumerate(panels.items()):
        label, unit, cmap = ROWS[row][4:]
        vmax = max(float(np.nanpercentile(np.abs(f.values), 99.5))
                   for f in fields)
        for c, (ax, field) in enumerate(zip(axes[r], fields)):
            pcm = ax.pcolormesh(field["lon"], field["lat"], field.values,
                                transform=ccrs.PlateCarree(), cmap=cmap,
                                vmin=-vmax, vmax=vmax, shading="auto")
            if stipple is not None:
                agree = stipple[row][c]
                lat2, lon2 = xr.broadcast(agree["lat"], agree["lon"])
                weak = (agree < AGREE_FRAC).values
                ax.scatter(lon2.values[weak], lat2.values[weak], s=0.4,
                           c="k", marker=".", linewidths=0,
                           transform=ccrs.PlateCarree())
            ax.coastlines(lw=0.4)
            ax.plot([LON_BOUNDS[0], LON_BOUNDS[1], LON_BOUNDS[1],
                     LON_BOUNDS[0], LON_BOUNDS[0]],
                    [LAT_BOUNDS[0], LAT_BOUNDS[0], LAT_BOUNDS[1],
                     LAT_BOUNDS[1], LAT_BOUNDS[0]],
                    transform=ccrs.PlateCarree(), color="k", lw=0.8)
            ax.set_global()
            ax.set_title(f"{label}\n{col_titles[c]}", fontsize=9)
            fig.colorbar(pcm, ax=ax, shrink=0.75, label=unit + unit_suffix,
                         pad=0.02)
    fig.suptitle(suptitle, fontsize=12)
    fig.tight_layout()
    fig.savefig(FIGDIR / fname, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {fname}", flush=True)


def main():
    spg = pd.read_csv(DATADIR / f"{STEM}_events.csv")
    amoc = load_amoc()
    amoc_rm = amoc.rolling(WINDOW, center=True).mean()
    amoc_change = amoc_rm - amoc_rm.shift(WINDOW)
    spg_change = pd.read_csv(DATADIR / f"{STEM}_timeseries.csv",
                             index_col="winter_model_year")[
        "change_over_10yr_degC"]
    amoc_sd, spg_sd = amoc_change.std(), spg_change.std()

    threshold = match_threshold(amoc_change, len(spg))
    aev = find_amoc_events(amoc_change, threshold)
    aev["with_spg1"] = [overlaps(ev, spg) for _, ev in aev.iterrows()]
    spg["with_amoc"] = [overlaps(ev, aev) for _, ev in spg.iterrows()]
    aev.to_csv(DATADIR / f"{STEM}_amoc_events.csv", index=False)
    print(f"AMOC threshold {threshold:.2f} Sv/decade "
          f"({threshold / amoc_change.std():.2f} sigma) -> {len(aev)} AMOC "
          f"events vs {len(spg)} SPG1 events")
    print(f"AMOC events coinciding with an SPG1 event: "
          f"{int(aev.with_spg1.sum())}/{len(aev)}; SPG1 events coinciding "
          f"with an AMOC event: {int(spg.with_amoc.sum())}/{len(spg)}")

    def mids(df):
        return ((df["start"] + df["end"]) / 2).round().astype(int).tolist()

    main_panels, split_panels, reg_panels, out = {}, {}, {}, {}
    main_agree, split_agree = {}, {}
    stats = []
    for var in ROWS:
        field = seasonal_fields(var).load()
        # sst over land (273.15 K) and under sea ice (-1.9 C) is constant
        # apart from float32 noise; exclude it from the sign agreement
        valid = field.std("year") > 1e-3
        c_spg, n_spg, a_spg = composite(field, mids(spg), valid)
        c_amoc, n_amoc, a_amoc = composite(field, mids(aev), valid)
        c_with, n_with, a_with = composite(
            field, mids(aev[aev.with_spg1]), valid)
        c_without, n_without, a_without = composite(
            field, mids(aev[~aev.with_spg1]), valid)
        slope, corr = regression(field, amoc_change)
        reg = -slope  # response to a 1 Sv weakening
        spg_slope, spg_corr = regression(field, spg_change)
        reg_spg = -spg_slope * spg_sd  # response to a 1-sigma SPG cooling
        main_panels[var] = [c_spg, c_amoc]
        split_panels[var] = [c_with, c_without]
        main_agree[var] = [a_spg, a_amoc]
        split_agree[var] = [a_with, a_without]
        reg_panels[var] = [reg_spg, reg * amoc_sd]
        out.update({f"{var}_spg1_composite": c_spg,
                    f"{var}_amoc_composite": c_amoc,
                    f"{var}_amoc_with_spg1_composite": c_with,
                    f"{var}_amoc_without_spg1_composite": c_without,
                    f"{var}_per_Sv_weakening": reg,
                    f"{var}_corr_with_amoc_change": corr,
                    f"{var}_spg1_sign_agreement": a_spg,
                    f"{var}_amoc_sign_agreement": a_amoc,
                    f"{var}_amoc_with_spg1_sign_agreement": a_with,
                    f"{var}_amoc_without_spg1_sign_agreement": a_without,
                    f"{var}_per_sigma_spg_cooling": reg_spg,
                    f"{var}_corr_with_spg_change": spg_corr})
        stats.append({
            "var": var,
            "spg_box_spg1": box_mean(c_spg),
            "spg_box_amoc": box_mean(c_amoc),
            "spg_box_amoc_with_spg1": box_mean(c_with),
            "spg_box_amoc_without_spg1": box_mean(c_without),
            "stippled_frac_spg1": stippled_frac(a_spg),
            "stippled_frac_amoc": stippled_frac(a_amoc),
            "spg_box_per_Sv": box_mean(reg),
            "spg_box_per_sigma_amoc": box_mean(reg * amoc_sd),
            "spg_box_per_sigma_spg": box_mean(reg_spg),
            "patcorr_spg1_vs_amoc": pattern_corr(c_spg, c_amoc),
            "patcorr_spg1_vs_regression": pattern_corr(c_spg, reg),
            "patcorr_spg1_vs_amoc_without_spg1": pattern_corr(c_spg,
                                                              c_without),
            "patcorr_spg_regression_vs_amoc_regression": pattern_corr(
                reg_spg, reg),
        })
        del field

    stats = pd.DataFrame(stats).set_index("var")
    with pd.option_context("display.width", 200, "display.precision", 2):
        print(stats.T)
    stats.to_csv(DATADIR / "SPG1_vs_AMOC_impacts_MPI_ESM_TRSF_stats.csv")
    xr.Dataset(out).to_netcdf(DATADIR / "SPG1_vs_AMOC_impacts_MPI_ESM_TRSF.nc")

    plot_grid(
        main_panels,
        [f"{n_spg} SPG1 events",
         f"{n_amoc} AMOC declines (< {threshold:.2f} Sv/decade)"],
        "SPG1_vs_AMOC_impacts_MPI_ESM_TRSF.png",
        "MPI-ESM-TRSF Holocene transient: SPG1 events vs AMOC weakening\n"
        "(mid-event winter/year minus preceding 10; stippled where fewer "
        f"than {AGREE_LABEL} of events share the sign of the mean)",
        stipple=main_agree,
    )
    plot_grid(
        reg_panels,
        [f"regression on decadal SPG SST change\n"
         f"(per 1\N{GREEK SMALL LETTER SIGMA} = {spg_sd:.2f}"
         f"\N{DEGREE SIGN}C SPG cooling)",
         f"regression on decadal AMOC change\n"
         f"(per 1\N{GREEK SMALL LETTER SIGMA} = {amoc_sd:.2f} Sv weakening)"],
        "SPG1_vs_AMOC_regressions_MPI_ESM_TRSF.png",
        "MPI-ESM-TRSF Holocene transient: regression patterns of SPG cooling "
        "and AMOC weakening\n(10-yr change of decadal running means, all "
        "years)",
        unit_suffix=" per 1\N{GREEK SMALL LETTER SIGMA}",
    )
    plot_grid(
        split_panels,
        [f"{n_with} AMOC declines with an SPG1 event",
         f"{n_without} AMOC declines without an SPG1 event"],
        "AMOC_declines_with_vs_without_SPG1_MPI_ESM_TRSF.png",
        "MPI-ESM-TRSF: AMOC declines with vs without SPG1 events\n"
        f"(within {OVERLAP_YEARS} years; mid-event winter/year minus "
        "preceding 10; stippled where fewer\nthan "
        f"{AGREE_LABEL} of events share the sign of the mean)",
        stipple=split_agree,
    )


if __name__ == "__main__":
    main()
