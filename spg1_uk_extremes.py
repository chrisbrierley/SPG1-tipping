"""SPG1 event impacts on extreme indices over the British Isles.

For the two grand ensembles, annual RX5day and frost days are computed with
xclim over a British Isles domain for every member's whole record:

  UKESM1-0-LL hist+ssp370 (13 members): daily pr and true tasmin streamed
     over OPeNDAP (as spg1_ukesm_extremes_ensemble.py);
  MPI-ESM1-2-LR hist+ssp245 (30 members): local daily pr, and true daily
     tasmin (downloaded from ESGF/DKRZ into the local holding).

The impact of an event is the decade difference: mean of the 10 years from
the event start minus the mean of the 10 years before. The same statistic
at every start year whose 20-year window contains no SPG1 event in that
member gives the non-event distribution, i.e. the decade-to-decade
variability (plus forced trend) that an event's change has to stand out
from.

Outputs:
  - maps of the composite mean change for the events and for the non-event
    decades (same colour scale), with bold outlines around the cells where
    more than AGREE_FRAC of the composite shares the sign of the mean; and a
    map of the standard deviation of the non-event changes;
  - a map of the Monte Carlo p-value of each event composite mean: the
    chance of a composite of as many non-event decades, with matched
    timing, being at least as far out (two-sided);
  - area averages over England, Wales, Scotland and the island of Ireland
    (Natural Earth map units, weighted by the fraction of each grid cell
    inside the region) for every event, and summary statistics of the
    non-event distribution.

The annual index fields are saved to results/data/SPG1_UK_extremes_*_annual.nc;
the analysis only reads those, so re-running needs no new data pull. While
they are being built, each member is cached in $SPG1_CACHE (default
results/data) as soon as it is done, so an interrupted run resumes; the
UKESM pull takes ~50 min per member as the CEDA server has to decompress
global daily fields for every day of the record.

Usage:
  SPG1_CACHE=/some/scratch python spg1_uk_extremes.py
"""

import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import cartopy.io.shapereader as shpreader
import cftime
import geopandas as gpd
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe
import netCDF4
import numpy as np
import pandas as pd
import xarray as xr
import xclim
from shapely.geometry import box

from spg1_events import DATADIR, FIGDIR
from spg1_events_mpige_tos import MEMBERS as MPIGE_MEMBERS
from spg1_events_mpige_tos import STEM as MPIGE_STEM
from spg1_mpige_composites_tos import MPIGE
from spg1_ukesm_extremes_ensemble import EVENTS_CSV as UKESM_EVENTS, sources

BASELINE_YEARS = 10
# data domain is a little wider than the plotted one so edge cells are whole
DOMAIN_LAT = (46.0, 64.0)
DOMAIN_LON = (-16.0, 6.0)
PLOT_EXTENT = [-12.0, 4.0, 49.0, 61.5]
THRESHOLD = 1.0  # mm (RX5day) or days/yr (frost days)
AGREE_FRAC = 0.75  # outline cells where more than this share the mean's sign
MC_DRAWS = 10000  # Monte Carlo composites drawn from the non-event decades
MC_WINDOW = 20  # yr: each event is matched by non-events starting this close
P_LEVELS = [0, 0.01, 0.05, 0.1, 0.2, 1]
# contours of the non-event std. dev. on the event maps, and the spacing
# (degrees along each contour) of their labels; None = one label per line
SD_LEVELS = {"rx5day": np.arange(1, 16), "frost_days": [2, 4, 6, 8, 10]}
SD_LABEL_EVERY = {"rx5day": 3.0, "frost_days": None}
HALO = [pe.Stroke(linewidth=3.6, foreground="k"), pe.Normal()]
FROST_MIN = 1.0  # days/yr: frost-day maps masked where the mean is lower
SLAB_YEARS = 25  # years per OPeNDAP load, retried as a unit
CACHEDIR = Path(os.environ.get("SPG1_CACHE", DATADIR))
WORKERS = {"UKESM": 4, "MPIGE": 6}  # UKESM: parallel CEDA connections
ROUNDS = 3  # attempts per member before giving up
MODELS = {  # key: label
    "UKESM": "UKESM1-0-LL hist+ssp370",
    "MPIGE": "MPI-ESM1-2-LR hist+ssp245",
}
INDICES = {  # name: (title, unit, cmap)
    "rx5day": ("RX5day", "mm", "BrBG"),
    "frost_days": ("frost days", "days yr$^{-1}$", "RdBu_r"),
}
# region name: Natural Earth GEOUNITs (admin_0_map_units)
REGIONS = {
    "England": ["England"],
    "Wales": ["Wales"],
    "Scotland": ["Scotland"],
    "Ireland (island)": ["Ireland", "Northern Ireland"],
}

xclim.set_options(cf_compliance="log", data_validation="log")


def annual_path(model):
    return DATADIR / f"SPG1_UK_extremes_{model}_annual.nc"


def to_domain(da):
    """Cut a 0-360 longitude field to the British Isles, as -180..180."""
    da = da.sel(lat=slice(*DOMAIN_LAT))
    west = da.sel(lon=slice(DOMAIN_LON[0] % 360, 360))
    west = west.assign_coords(lon=west["lon"] - 360.0)
    east = da.sel(lon=slice(0, DOMAIN_LON[1]))
    return xr.concat([west, east], dim="lon")


def load_slabs(da, attempts=3):
    """Load a lazy daily field in SLAB_YEARS pieces, retrying failures."""
    years = da["time"].dt.year
    out = []
    for y0 in range(int(years.min()), int(years.max()) + 1, SLAB_YEARS):
        # year-only bounds work for any calendar (UKESM is 360-day)
        sel = da.sel(time=slice(str(y0), str(y0 + SLAB_YEARS - 1)))
        for attempt in range(attempts):
            try:
                out.append(sel.load())
                break
            except (OSError, RuntimeError) as err:
                if attempt == attempts - 1:
                    raise
                print(f"    retry {attempt + 1} after error: {err}",
                      flush=True)
                time.sleep(15)
    return xr.concat(out, "time")


def annual_indices(pr, tasmin):
    """Annual RX5day and frost days, indexed by integer year."""
    rx5day = xclim.indicators.atmos.max_n_day_precipitation_amount(
        pr=pr, window=5, freq="YS")
    frost = xclim.indicators.atmos.frost_days(
        tasmin=tasmin.rename("tasmin"), freq="YS")
    ds = xr.Dataset({"rx5day": rx5day, "frost_days": frost})
    ds = ds.assign_coords(year=("time", ds["time"].dt.year.values))
    return ds.swap_dims(time="year").drop_vars("time")


def ukesm_member(member):
    def open_remote(var):
        # chunked so each DAP response stays under the THREDDS 500 MB limit
        return to_domain(xr.open_mfdataset(
            sources(member, var), combine="by_coords", use_cftime=True,
            data_vars="minimal", coords="minimal", compat="override",
            chunks={"time": 1800})[var])

    t0 = time.time()
    ds = annual_indices(load_slabs(open_remote("pr")),
                        load_slabs(open_remote("tasmin")))
    print(f"UKESM {member}: {ds.sizes['year']} years "
          f"[{time.time() - t0:.0f}s]", flush=True)
    return ds


def read_mpige(member, var):
    """Daily hist+ssp245 field for one member, cut to the domain.

    The local files store one compressed chunk per day, which xarray/dask
    reads ~100x slower than netCDF4 reading the latitude band directly.
    """
    r = member.replace("i1p1f1", "")
    files = sorted(
        (MPIGE / "historical" / f"{var}_day").glob(f"*_{r}i1p1f1_*.nc")
    ) + sorted(
        (MPIGE / "ssp245" / f"{var}_day").glob(f"*_{r}i1p1f1_*.nc")
    )
    if not files:
        raise FileNotFoundError(f"no {var} files for {member} under {MPIGE}")
    pieces = []
    for f in files:
        with netCDF4.Dataset(f) as nc:
            lat, lon = nc["lat"][:], nc["lon"][:]
            band = (lat >= DOMAIN_LAT[0]) & (lat <= DOMAIN_LAT[1])
            t = nc["time"]
            times = cftime.num2date(t[:], t.units, t.calendar)
            pieces.append(xr.DataArray(
                np.asarray(nc[var][:, band, :]),
                coords={"time": times, "lat": np.asarray(lat[band]),
                        "lon": np.asarray(lon)},
                dims=("time", "lat", "lon"), name=var,
                attrs={"units": nc[var].units}))
    da = xr.concat(pieces, "time")
    return to_domain(da.sortby("lat"))


def mpige_member(member):
    t0 = time.time()
    ds = annual_indices(read_mpige(member, "pr"),
                        read_mpige(member, "tasmin"))
    print(f"MPI-GE {member}: {ds.sizes['year']} years "
          f"[{time.time() - t0:.0f}s]", flush=True)
    return ds


def load_events(model):
    if model == "UKESM":
        events = pd.read_csv(UKESM_EVENTS)
        members = sorted(pd.read_csv(
            DATADIR / "SPG1_UKESM1-0-LL_historical-ssp370_ensemble_timeseries.csv",
            usecols=["member"]).member.unique(), key=lambda m: int(m[1:]))
    else:
        events = pd.read_csv(DATADIR / f"{MPIGE_STEM}_events.csv")
        members = MPIGE_MEMBERS
    for col in ("start", "end"):
        events[col] = events[col].astype(int)
    return events, members


def member_path(model, member):
    return CACHEDIR / f"SPG1_UK_extremes_{model}_{member}_annual.nc"


def write_atomic(ds, path):
    """Write via a temporary file so a failed write leaves no partial file."""
    tmp = path.with_suffix(".tmp.nc")
    ds.to_netcdf(tmp)
    tmp.rename(path)


def cached_member(args):
    """Compute one member's annual indices and cache them; None on failure."""
    model, member = args
    worker = ukesm_member if model == "UKESM" else mpige_member
    try:
        write_atomic(worker(member), member_path(model, member))
        return member
    except Exception as err:  # noqa: BLE001 - remote reads fail in many ways
        print(f"{model} {member} failed: {type(err).__name__}: {err}",
              flush=True)
        return None


def compute_annual(model):
    _, members = load_events(model)
    for attempt in range(ROUNDS):
        todo = [m for m in members if not member_path(model, m).exists()]
        if not todo:
            break
        print(f"{model}: computing annual indices for {len(todo)} of "
              f"{len(members)} members (round {attempt + 1})", flush=True)
        with ProcessPoolExecutor(max_workers=WORKERS[model]) as pool:
            list(pool.map(cached_member, [(model, m) for m in todo]))
    missing = [m for m in members if not member_path(model, m).exists()]
    if missing:
        # carry on without them; main() retries them on the next run
        print(f"WARNING {model}: no data for members {missing}", flush=True)
        members = [m for m in members if m not in missing]
    # frost days are in "days", which xarray would decode as a timedelta
    fields = [xr.open_dataset(member_path(model, m),
                              decode_timedelta=False).load()
              for m in members]
    ds = xr.concat(fields, pd.Index(members, name="member"), join="inner")
    ds["rx5day"].attrs["units"] = "mm"
    ds["frost_days"].attrs["units"] = "days yr-1"
    write_atomic(ds, annual_path(model))
    print(f"Wrote {annual_path(model).name}", flush=True)


def annual_complete(model):
    """True if the combined annual file holds every member with events."""
    if not annual_path(model).exists():
        return False
    with xr.open_dataset(annual_path(model)) as ds:
        have = set(ds["member"].values)
    return set(load_events(model)[1]) <= have


def decade_differences(annual):
    """Mean of years s..s+9 minus mean of s-10..s-1, labelled by s."""
    rm = annual.rolling(year=BASELINE_YEARS).mean()  # labelled by end year
    return rm.shift(year=-(BASELINE_YEARS - 1)) - rm.shift(year=1)


def split_events(diffs, events, members):
    """Per-event fields, and non-event fields stacked along 'sample'."""
    years = diffs["year"].values
    ev_fields, ev_rows, ctl_fields = [], [], []
    for member in members:
        d = diffs.sel(member=member)
        mev = events[events.member == member]
        for _, ev in mev.iterrows():
            f = d.sel(year=ev.start)
            if bool(f["rx5day"].notnull().any()):
                ev_fields.append(f.drop_vars(["year", "member"]))
                ev_rows.append((member, ev.start))
        # non-events: no event overlapping the 20-yr window s-10..s+9
        ok = d["rx5day"].notnull().any(["lat", "lon"]).values
        for _, ev in mev.iterrows():
            ok &= ~((years - BASELINE_YEARS <= ev.end)
                    & (years + BASELINE_YEARS - 1 >= ev.start))
        ctl = d.sel(year=years[ok]).drop_vars("member")
        ctl_fields.append(ctl.rename(year="sample").assign_coords(
            member=("sample", [member] * int(ok.sum())),
            start=("sample", years[ok])).drop_vars("sample"))
    ev = xr.concat(ev_fields, "event").assign_coords(
        member=("event", [m for m, _ in ev_rows]),
        start=("event", [s for _, s in ev_rows]))
    return ev, xr.concat(ctl_fields, "sample")


def region_weights(lat, lon):
    """Per region: cell-fraction x cos(lat) weights on the grid, sum 1."""
    shp = shpreader.natural_earth(resolution="10m", category="cultural",
                                  name="admin_0_map_units")
    units = gpd.read_file(shp)

    def edges(c):
        c = np.asarray(c, dtype=float)
        mid = (c[1:] + c[:-1]) / 2
        return np.concatenate([[2 * c[0] - mid[0]], mid, [2 * c[-1] - mid[-1]]])

    lat_e, lon_e = edges(lat), edges(lon)
    weights = {}
    for name, geounits in REGIONS.items():
        geom = units[units.GEOUNIT.isin(geounits)].union_all()
        frac = np.zeros((len(lat), len(lon)))
        for i in range(len(lat)):
            for j in range(len(lon)):
                cell = box(lon_e[j], min(lat_e[i], lat_e[i + 1]),
                           lon_e[j + 1], max(lat_e[i], lat_e[i + 1]))
                frac[i, j] = cell.intersection(geom).area / cell.area
        w = frac * np.cos(np.deg2rad(np.asarray(lat)))[:, None]
        weights[name] = xr.DataArray(w / w.sum(), coords={"lat": lat,
                                                          "lon": lon},
                                     dims=("lat", "lon"))
        weights[name].attrs["n_cells_equiv"] = float(frac.sum())
    return weights


def region_table(fields, weights, dim):
    """Long table of region means of each index for every event/sample."""
    rows = []
    for name, w in weights.items():
        means = (fields * w).sum(["lat", "lon"])
        # keep the event identifiers (member, start) carried as coords
        ids = [c for c in ("member", "start") if c in means.coords]
        df = means.to_dataframe()[ids + list(INDICES)].reset_index()
        df.insert(0, "region", name)
        rows.append(df.drop(columns=[dim]))
    return pd.concat(rows, ignore_index=True)


def cell_edges(centres):
    mid = (centres[1:] + centres[:-1]) / 2
    return np.concatenate([[2 * centres[0] - mid[0]], mid,
                           [2 * centres[-1] - mid[-1]]])


def outline_segments(lon, lat, mask):
    """Line segments tracing the boundary of the True cells of mask."""
    xe, ye = cell_edges(lon), cell_edges(lat)
    m = np.pad(mask, 1, constant_values=False)
    segs = []
    # vertical edges between horizontally adjacent cells that differ
    for j, i in zip(*np.nonzero(m[1:-1, 1:] != m[1:-1, :-1])):
        segs.append([(xe[i], ye[j]), (xe[i], ye[j + 1])])
    # horizontal edges between vertically adjacent cells that differ
    for j, i in zip(*np.nonzero(m[1:, 1:-1] != m[:-1, 1:-1])):
        segs.append([(xe[i], ye[j]), (xe[i + 1], ye[j])])
    return segs


def label_along(ax, cs, every, fmt="%g", fontsize=7):
    """Label each contour line every `every` degrees along its length."""
    if every is None:
        ax.clabel(cs, fmt=fmt, fontsize=fontsize)
        return
    lon0, lon1, lat0, lat1 = PLOT_EXTENT
    points = []
    for segs in cs.allsegs:  # lon/lat vertices, one list per level
        for seg in segs:
            step = np.hypot(*np.diff(seg, axis=0).T)
            dist = np.concatenate([[0], np.cumsum(step)])
            for d in np.arange(every / 2, dist[-1], every):
                x, y = (np.interp(d, dist, seg[:, k]) for k in (0, 1))
                if lon0 < x < lon1 and lat0 < y < lat1:
                    points.append((x, y))
    if points:
        xy = ax.projection.transform_points(
            ccrs.PlateCarree(), *np.array(points).T)[:, :2]
        ax.clabel(cs, fmt=fmt, fontsize=fontsize, manual=xy)


def plot_maps(results, kind, stat, fname, outline="agree",
              sd_contours=False):
    """Rows = models, columns = indices.

    kind "events" or "nonevents"; stat "mean" shades the composite mean
    change (on the event composite's colour scale, so event and non-event
    maps compare directly) and outlines in bold the cells where more than
    AGREE_FRAC of the events/decades share the sign of that mean (outline
    "agree") or where its Monte Carlo p-value is below 0.05 (outline
    "pvalue", events only); sd_contours overlays labelled contours of the
    non-event standard deviation (the interdecadal variability); stat "std"
    shades the standard deviation of the changes. Frost days are masked
    where they average under FROST_MIN per year (open sea).
    """
    proj = ccrs.PlateCarree()
    fig, axes = plt.subplots(
        len(MODELS), len(INDICES),
        figsize=(5.4 * len(INDICES), 5.0 * len(MODELS)),
        subplot_kw={"projection": ccrs.LambertConformal(
            central_longitude=-4, central_latitude=55)},
        squeeze=False)
    dim = "event" if kind == "events" else "sample"
    noun = "SPG1 events" if kind == "events" else "non-event decades"

    def masked(res, key, index):
        f = res[key][index]
        if index == "frost_days":
            f = f.where(res["frost_clim"] >= FROST_MIN)
        return f

    for c, (index, (title, unit, cmap)) in enumerate(INDICES.items()):
        fields = {m: masked(res, kind, index) for m, res in results.items()}
        if stat == "mean":
            scale = [masked(res, "events", index).mean("event")
                     for res in results.values()]
        else:
            scale = [f.std(dim) for f in fields.values()]
        vmax = max(float(np.nanpercentile(np.abs(s.values), 99))
                   for s in scale)
        for r, model in enumerate(results):
            ax = axes[r, c]
            f = fields[model]
            if stat == "mean":
                mean = f.mean(dim)
                pcm = ax.pcolormesh(f["lon"], f["lat"], mean.values,
                                    transform=proj, cmap=cmap, vmin=-vmax,
                                    vmax=vmax, shading="auto")
                if outline == "pvalue":
                    bold = results[model]["pvalue"][index] < 0.05
                else:
                    bold = (np.sign(f) == np.sign(mean)).where(
                        f.notnull()).mean(dim) > AGREE_FRAC
                if index == "frost_days":
                    bold &= results[model]["frost_clim"] >= FROST_MIN
                segs = outline_segments(f["lon"].values, f["lat"].values,
                                        bold.values)
                ax.add_collection(LineCollection(segs, colors="k",
                                                 linewidths=2.2,
                                                 transform=proj))
                if sd_contours:
                    sd = masked(results[model], "nonevents",
                                index).std("sample")
                    cs = ax.contour(sd["lon"], sd["lat"], sd.values,
                                    levels=SD_LEVELS[index], colors="0.3",
                                    linewidths=0.8, transform=proj)
                    label_along(ax, cs, SD_LABEL_EVERY[index])
                label = unit
            else:
                pcm = ax.pcolormesh(f["lon"], f["lat"],
                                    f.std(dim).values, transform=proj,
                                    cmap="YlOrBr", vmin=0, vmax=vmax,
                                    shading="auto")
                label = f"std. dev. ({unit})"
            ax.add_feature(cfeature.COASTLINE.with_scale("50m"), lw=0.6)
            ax.set_extent(PLOT_EXTENT, crs=proj)
            gl = ax.gridlines(draw_labels=True, lw=0.2, x_inline=False,
                              y_inline=False)
            gl.top_labels = gl.right_labels = False
            ax.set_title(f"{title} change, {MODELS[model]}\n"
                         f"{f.sizes[dim]} {noun}", fontsize=10)
            fig.colorbar(pcm, ax=ax, shrink=0.75, label=label, pad=0.08)
    handles = []
    if stat == "mean":
        handles.append(Line2D(
            [], [], color="k", lw=2.2,
            label=(f"Monte Carlo p < 0.05 ({MC_DRAWS} time-matched "
                   "composites of non-event decades)"
                   if outline == "pvalue" else
                   f"> {100 * AGREE_FRAC:g}% of {noun} share the sign of "
                   "the mean change")))
    if sd_contours:
        handles.append(Line2D(
            [], [], color="0.3", lw=0.8,
            label="std. dev. of non-event decadal changes (mm or days "
                  "yr$^{-1}$)"))
    handles.append(Line2D([], [], ls="none",
                          label=f"frost days masked where < {FROST_MIN:g} "
                                "day yr$^{-1}$ on average"))
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=9,
               frameon=False, bbox_to_anchor=(0.5, -0.03))
    what = ("SPG1 event impacts on" if kind == "events"
            else "Non-event decadal changes in")
    shade = ("composite mean change" if stat == "mean"
             else "standard deviation of the change")
    fig.suptitle(f"{what} extremes over the British Isles\n(10 years from "
                 f"start minus the 10 before; shading: {shade})",
                 fontsize=11)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(FIGDIR / fname, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {fname}", flush=True)


def mc_draws(ev, ctl, seed=0):
    """(MC_DRAWS, n_events) indices into ctl's samples.

    Each event's column is drawn from the non-event decades starting within
    MC_WINDOW years of it (any member), so a random composite has the same
    timing, and hence the same share of forced trend, as the real one.
    """
    rng = np.random.default_rng(seed)
    starts = ctl["start"].values
    cols = []
    for s in ev["start"].values:
        pool = np.flatnonzero(np.abs(starts - s) <= MC_WINDOW)
        cols.append(rng.choice(pool, MC_DRAWS))
    return np.stack(cols, axis=1)


def mc_pvalue(ev_vals, ctl_vals, idx, chunk=500):
    """Two-sided Monte Carlo p-value of the event composite mean.

    ev_vals (n_events, ...) and ctl_vals (n_samples, ...); the p-value is
    twice the smaller tail fraction of random composites at least as far
    out as the event mean, with the +1 correction for a finite draw.
    """
    obs = ev_vals.mean(0)
    ge = np.zeros(obs.shape)
    le = np.zeros(obs.shape)
    for k in range(0, len(idx), chunk):
        rand = ctl_vals[idx[k:k + chunk]].mean(1)
        ge += (rand >= obs).sum(0)
        le += (rand <= obs).sum(0)
    tail = (np.minimum(ge, le) + 1) / (len(idx) + 1)
    return np.minimum(1.0, 2 * tail)


def plot_pvalues(results, fname):
    """Rows = models, columns = indices: Monte Carlo p-value of the event
    composite mean change, with p < 0.05 outlined in bold."""
    proj = ccrs.PlateCarree()
    fig, axes = plt.subplots(
        len(MODELS), len(INDICES),
        figsize=(5.4 * len(INDICES), 5.0 * len(MODELS)),
        subplot_kw={"projection": ccrs.LambertConformal(
            central_longitude=-4, central_latitude=55)},
        squeeze=False)
    cmap = plt.get_cmap("magma", len(P_LEVELS) - 1)
    norm = matplotlib.colors.BoundaryNorm(P_LEVELS, cmap.N)
    for c, (index, (title, _, _)) in enumerate(INDICES.items()):
        for r, (model, res) in enumerate(results.items()):
            ax = axes[r, c]
            pval = res["pvalue"][index]
            if index == "frost_days":
                pval = pval.where(res["frost_clim"] >= FROST_MIN)
            pcm = ax.pcolormesh(pval["lon"], pval["lat"], pval.values,
                                transform=proj, cmap=cmap, norm=norm,
                                shading="auto")
            segs = outline_segments(pval["lon"].values, pval["lat"].values,
                                    (pval < 0.05).values)
            ax.add_collection(LineCollection(segs, colors="w",
                                             linewidths=2.2,
                                             path_effects=HALO,
                                             transform=proj))
            ax.add_feature(cfeature.COASTLINE.with_scale("50m"), lw=0.6,
                           edgecolor="0.5")
            ax.set_extent(PLOT_EXTENT, crs=proj)
            gl = ax.gridlines(draw_labels=True, lw=0.2, x_inline=False,
                              y_inline=False)
            gl.top_labels = gl.right_labels = False
            n = res["events"].sizes["event"]
            ax.set_title(f"{title} change, {MODELS[model]}\n{n} SPG1 "
                         "events", fontsize=10)
            fig.colorbar(pcm, ax=ax, shrink=0.75, pad=0.08,
                         ticks=P_LEVELS, label="p-value")
    handles = [
        Line2D([], [], color="w", lw=2.2, path_effects=HALO,
               label="p < 0.05"),
        Line2D([], [], ls="none",
               label=f"frost days masked where < {FROST_MIN:g} "
                     "day yr$^{-1}$ on average"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=9,
               frameon=False, bbox_to_anchor=(0.5, -0.03))
    fig.suptitle(
        "Chance of the SPG1 composite mean change arising at random over "
        "the British Isles\n(two-sided Monte Carlo p-value: "
        f"{MC_DRAWS} composites of non-event decades, each event matched "
        f"by one starting within \N{PLUS-MINUS SIGN}{MC_WINDOW} yr)",
        fontsize=11)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(FIGDIR / fname, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {fname}", flush=True)


def summarise(model, ev_tab, ctl_tab, idx):
    """Per region and index: event stats against the non-event distribution."""
    rows = []
    for region in REGIONS:
        e = ev_tab[ev_tab.region == region]
        c = ctl_tab[ctl_tab.region == region]
        for index in INDICES:
            ev, ct = e[index].values, c[index].values
            rows.append({
                "model": model, "region": region, "index": index,
                "n_events": len(ev), "event_mean": ev.mean(),
                "event_p_mc": float(mc_pvalue(ev, ct, idx)),
                "event_median": np.median(ev),
                "event_pct_gt_thr": 100 * (ev > THRESHOLD).mean(),
                "event_pct_lt_neg_thr": 100 * (ev < -THRESHOLD).mean(),
                "n_nonevent": len(ct), "nonevent_mean": ct.mean(),
                "nonevent_std": ct.std(),
                "nonevent_p05": np.percentile(ct, 5),
                "nonevent_p95": np.percentile(ct, 95),
                "nonevent_pct_gt_thr": 100 * (ct > THRESHOLD).mean(),
                "nonevent_pct_lt_neg_thr": 100 * (ct < -THRESHOLD).mean(),
            })
    return pd.DataFrame(rows)


def main():
    # MPI-GE first: it is local and quick, the UKESM pull takes hours
    for model in ("MPIGE", "UKESM"):
        if not annual_complete(model):
            compute_annual(model)
    results, summaries = {}, []
    for model in MODELS:
        annual = xr.open_dataset(annual_path(model)).load()
        events, _ = load_events(model)
        members = list(annual["member"].values)
        ev, ctl = split_events(decade_differences(annual), events, members)
        results[model] = {"events": ev, "nonevents": ctl,
                          "frost_clim": annual["frost_days"].mean(
                              ["member", "year"])}
        ev.to_netcdf(DATADIR / f"SPG1_UK_extremes_{model}_events.nc")

        weights = region_weights(annual["lat"].values, annual["lon"].values)
        for name, w in weights.items():
            print(f"{model} {name}: {w.attrs['n_cells_equiv']:.1f} grid "
                  "cells", flush=True)
        ev_tab = region_table(ev, weights, "event")
        ev_tab.insert(0, "model", model)
        ev_tab.to_csv(DATADIR / f"SPG1_UK_extremes_{model}_regions_events.csv",
                      index=False, float_format="%.3f")
        ctl_tab = region_table(ctl, weights, "sample")
        idx = mc_draws(ev, ctl)
        summaries.append(summarise(model, ev_tab, ctl_tab, idx))
        pvalue = xr.Dataset({
            index: (("lat", "lon"),
                    mc_pvalue(ev[index].values, ctl[index].values, idx))
            for index in INDICES}, coords={"lat": ev["lat"], "lon": ev["lon"]})
        pvalue.to_netcdf(DATADIR / f"SPG1_UK_extremes_{model}_pvalue.nc")
        results[model]["pvalue"] = pvalue

    plot_maps(results, "events", "mean", "SPG1_UK_extremes_events.png",
              outline="pvalue", sd_contours=True)
    plot_maps(results, "nonevents", "mean", "SPG1_UK_extremes_nonevents.png")
    plot_maps(results, "nonevents", "std",
              "SPG1_UK_extremes_nonevents_std.png")
    plot_pvalues(results, "SPG1_UK_extremes_pvalue.png")
    summary = pd.concat(summaries, ignore_index=True)
    summary.to_csv(DATADIR / "SPG1_UK_extremes_regions_summary.csv",
                   index=False, float_format="%.3f")
    with pd.option_context("display.width", 250, "display.precision", 2,
                           "display.max_columns", 30):
        print(summary.drop(columns=["event_median", "n_nonevent"]))


if __name__ == "__main__":
    main()
