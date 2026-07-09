"""Apply the PROMOTE SPG1/SPG1P definitions to UKESM1-0-LL historical+ssp245.

Concatenates the CMIP6 tos (Omon, native ORCA1 grid) files for the historical
(1850-2014) and ssp245 (2015-2100) simulations of one ensemble member, forms
the area-weighted SPG-box mean using areacello, and runs the same event
detection as spg1_events.py. UKESM uses a 360-day calendar, so all months are
weighted equally in the DJFM mean.

Usage:
  python spg1_events_ukesm.py
"""

import numpy as np
import pandas as pd
import xarray as xr

from spg1_events import (
    LAT_BOUNDS, LON_BOUNDS, REPO, find_events, winter_djfm_mean,
    write_outputs,
)

UKESM = REPO / "UKESM1_geog0121"
MEMBER = "r1i1p1f2"
TOS_FILES = sorted(
    list((UKESM / "historical").glob(f"tos_Omon_*_{MEMBER}_gn_*.nc"))
    + list((UKESM / "ssp245").glob(f"tos_Omon_*_{MEMBER}_gn_*.nc"))
)
AREA_FILE = next((UKESM / "additional_files").glob("areacello_*_gn.nc"))


def spg_box_mean_series():
    """Area-weighted (areacello) monthly mean tos over the SPG box, in degC."""
    ds = xr.open_mfdataset(
        TOS_FILES, combine="by_coords", use_cftime=True,
        data_vars="minimal", coords="minimal", compat="override",
    )
    area = xr.open_dataset(AREA_FILE)["areacello"]

    lon = ((ds["longitude"] + 180) % 360) - 180
    in_box = (
        (ds["latitude"] >= LAT_BOUNDS[0]) & (ds["latitude"] <= LAT_BOUNDS[1])
        & (lon >= LON_BOUNDS[0]) & (lon <= LON_BOUNDS[1])
    )

    # trim to the box's bounding rows/columns before loading
    jj, ii = np.where(in_box.values)
    sub = dict(j=slice(jj.min(), jj.max() + 1), i=slice(ii.min(), ii.max() + 1))
    tos = ds["tos"].isel(**sub).where(in_box.isel(**sub)).load()
    weights = area.isel(**sub).fillna(0.0).where(in_box.isel(**sub), 0.0)

    series = tos.weighted(weights).mean(dim=("j", "i")).values
    return pd.DataFrame(
        {
            "year": ds["time"].dt.year.values,
            "month": ds["time"].dt.month.values,
            "sst": series,
            "days": 30,  # 360-day calendar: equal month weights
        }
    )


def main():
    print(f"Reading {len(TOS_FILES)} tos files (historical + ssp245, {MEMBER})")
    monthly = spg_box_mean_series()
    winter = winter_djfm_mean(monthly)
    running, change, events = find_events(winter)
    write_outputs(
        winter, running, change, events,
        f"SPG1_UKESM1-0-LL_historical-ssp245_{MEMBER}",
        f"UKESM1-0-LL historical+ssp245 ({MEMBER})",
    )


if __name__ == "__main__":
    main()
