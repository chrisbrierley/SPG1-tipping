# SPG1-tipping
_This repository stores the code used to investigate sub-polar gyre events in several simulations. The final report entitled __Simulated sub-polar gyre events: AMOC links, but little UK weather impact__ can be downloaded [here](SPG-impacts-research-erport.pdf) and is available from Zenodo [doi:10.5281/zenodo.24716149](https://dx.doi.org/10.5281/zenodo.24716149)_  
## Summary _(taken from the [report](https://dx.doi.org/10.5281/zenodo.24716149))_
It is challenging to understand how an abrupt and substantial change in the North Atlantic's sub-polar gyre circulation will impact the UK. There is a lot of interest in the sub-polar gyre, because of the UK's investment of over £100M into an early warning system to detect its potential for crossing a tipping point. Less is known about the impacts of such a climate shift on the weather in the UK and elsewhere. Preliminary stakeholder discussions have instead substituted results from research about the weather impacts of a collapse of the Atlantic Meridional Overturning Circulation (AMOC), which can be forced to occur in climate models. 

The identification by the PROMOTE team of a subpolar gyre cooling event definition, "SPG1", based on area-averaged sea surface temperatures, allows the weather impacts of a sub-polar gyre change to be assessed in existing climate model simulations. This definition flags extreme internal decadal variability, rather than a strong collapse. The use of Claude Code, especially via remote control of an emulated terminal on a Linux server, allowed much greater ambition in this research.  

Sub-polar gyre events in models:
* Once-per-century frequency. SPG1 events occur roughly once per century in a 7,500 year MPI-ESM simulation of the Holocene, as well as the UKESM1-0-LL ensemble and the MPI-ESM1-2-LR grand ensemble for past and future century. Between 61% and 89% are considered persistent (SPG1P, lasting at least a decade).
* Locally, but not globally, robust. Event composites are sign-consistent over only 2 to 8% of the globe. Statistical significance was not fully assessed, and the events are small (0.5 to 1.6 °C per decade). 

Sub-polar gyre links with AMOC:
* Events correlated, but not similarly extreme. In the Holocene simulation 69 of 74 events coincide with a decadal AMOC weakening (mean -1.5 Sv) at zero lag, so the AMOC gives no early warning of SPG cooling. AMOC weakening is close to necessary but not sufficient: only 21 of 75 equally rare AMOC declines reach the SPG1 threshold.
* Similar SST fingerprints. SPG1 events and AMOC declines share the same winter SST pattern in the North Atlantic (pattern correlation 0.80), so SST reconstructions alone are unlikely to tell them apart. Winter air temperature differences mainly occur over the Barents Sea and northern Eurasia.

Extreme weather impacts from a sub-polar gyre event:
*	Weak teleconnections beyond the sub-polar North Atlantic. Frost-day and heavy-rainfall changes are largest over the gyre region, and reduce dramatically beyond there.  
*	UK weather impacts are detectable. Some locations pass significance tests, but they are small, well inside decade-to-decade variability, and the two models disagree on their sign. 
* __For practical purposes, the UK weather impacts of these sub-polar gyre events are negligible.__

## Repository Structure

All analysis outputs are stored in `results/figures/` (maps and timeseries plots)
and `results/data/` (CSV event lists/timeseries and netCDF composite fields).
The netCDFs are regenerable by the scripts and are not tracked in git (given their size), however the CSVs and figures are.

## The SPG1 definition

Taken from the PROMOTE MS2.1/2.2 report *"Tipping Point Definitions for use in
PROMOTE"* (Wood et al., revised June 2026, doi:10.5281/zenodo.21223289;
`PROMOTE_TP_definitions_revised_260626_small.pdf` in this repo), Section 4.3
and Fig. D.1c:

**SPG1: Whole SPG SST event**

- **Region**: whole SPG = 50–60°N, 60°W–0°W (union of the Labrador+Irminger
  and Iceland Sea/NE Atlantic boxes)
- **X** = area-mean, winter (DJFM) mean SST
- **Event**: the decadal running mean of X falls by more than 0.5 °C over
  10 years

**SPG1P: Persistent whole SPG SST event**

- Subset of SPG1, with the additional constraint that X subsequently remains
  at or below the baseline value at the start of the event for at least
  10 years

## Implementation (`spg1_events.py`)

Run with the `my-cli-py` conda environment (needs xarray, netCDF4, pandas,
matplotlib):

```bash
python spg1_events.py [path/to/sst_file.nc]   # defaults to the MPI-ESM-TRSF file
```

Method choices:

- Area mean is cos-latitude weighted. The regular-grid SST file has no land
  mask, so the small land fractions in the box (Newfoundland, Ireland) are
  included in the mean.
- DJFM means weight each month by its number of days; a winter is labelled by
  its January year (Dec of year *y*−1 + Jan–Mar of year *y*).
- The decadal running mean is **centred**; the report does not specify centred
  vs trailing. A trailing mean would shift event dates by ~5 years but barely
  change the event count.
- An event year is one where `runmean(t) − runmean(t−10) < −0.5 °C`;
  consecutive flagged years are merged into a single event.
- SPG1P: an event is persistent if the running mean stays at or below the
  pre-event baseline for all 10 years following the last flagged year.
  Events too close to either end of the series to be assessed are marked
  non-persistent.

### Open question: what is "the baseline value at the start of the event"?

Two interpretation choices in `is_persistent()` deserve flagging, and ideally
confirmation with the PROMOTE authors:

1. **Which series is tested for persistence?** The report says "X subsequently
   remains at or below the baseline", and X is the (annual) winter SST. We
   test the *decadal running mean* instead: raw winter values have ~0.5 °C of
   interannual noise, so testing them directly would fail almost every event
   on noise alone.
2. **Where is the baseline taken?** We use the running mean 10 years before
   the first flagged year — i.e. the value *before the decline began*. The
   alternative reading, the running mean *at* the first flagged year (already
   post-drop), is much stricter: the event would have to hold its lowest level
   rather than merely not fully recover.

## Results: MPI-ESM-TRSF Holocene transient

Applied to
`holocene_transients/MPI_ESM_TRSF/sst_Amon_MPI_ESM_TRSF_slo0043_100101_885012.nc`
(monthly SST, model years 1001–8850, giving 7,849 complete winters):

- **74 SPG1 events** — roughly one per century, consistent with the report's
  expectation that the 0.5 °C threshold sits near the edge of internal
  variability. The largest drops reach about −1.0 °C per decade (peak years
  2449, 4906, 5734, 8226).
- **66 of the 74 are persistent (SPG1P)**. The high fraction (89%) makes
  mechanical sense: failing the test requires the running mean to recover the
  full >0.5 °C drop within a decade of the event ending — a warming as abrupt
  as the cooling that triggered the event. The 8 non-persistent events (e.g.
  peak years 2251, 2658, 2804, 2988) are sharp dip-and-rebound cases of the
  kind the report associates with short-lived decadal excursions.
- SPG winter SST in the box averages ~7 °C with a slow warming trend through
  the Holocene. Events are scattered fairly evenly through the run rather than
  clustered, pointing to internal decadal variability rather than forced
  transitions.

![SPG1/SPG1P events in MPI-ESM-TRSF](results/figures/SPG1_MPI_ESM_TRSF_slo0043_100101_885012_timeseries.png)

*Top: winter (DJFM) SPG SST (grey) and its decadal running mean (black).
Bottom: 10-year change of the running mean against the −0.5 °C threshold
(dashed red). Purple bands are persistent SPG1P events; red bands are
non-persistent SPG1 events.*

Output files (regenerated by the script):

- `SPG1_MPI_ESM_TRSF_slo0043_100101_885012_events.csv` — one row per event:
  start/end/peak year, peak 10-yr drop, persistent flag
- `SPG1_MPI_ESM_TRSF_slo0043_100101_885012_timeseries.csv` — per winter:
  SST, running mean, 10-yr change, event flag
- `SPG1_MPI_ESM_TRSF_slo0043_100101_885012_timeseries.png` — the figure above

## Composite SST pattern of the events (`spg1_composite.py`)

For each of the 74 events, the global winter (DJFM) SST field of the event's
middle winter (rounded midpoint of start/end) minus the mean of the 10 winters
immediately before it; the 74 anomaly fields are then averaged:

```bash
python spg1_composite.py   # reads the events CSV produced by spg1_events.py
```

![Composite winter SST anomaly of SPG1 events](results/figures/SPG1_composite_MPI_ESM_TRSF.png)

The composite shows a classic SPG-cooling dipole: cooling beyond −0.6 °C
filling the SPG box and extending southeast towards Iberia and northwest
Africa, paired with pronounced warming (locally >2 °C, saturated on the
colour scale, which is clipped at its 99.5th percentile) along the Gulf
Stream / US east coast, plus modest warming in the Nordic Seas and only weak
signals elsewhere. This Gulf Stream warm / subpolar cold pairing is the
signature usually associated with an AMOC slowdown or a southward shift of
the Gulf Stream–North Atlantic Current path. As a sanity check, the
area-weighted composite anomaly in the SPG box is −0.43 °C, consistent with
events defined by a >0.5 °C decadal drop sampled at their midpoint. Note each
event contributes a single winter, so the field is noisier than a
decadal-mean composite would be.

Output files (regenerated by the script):

- `SPG1_composite_MPI_ESM_TRSF.nc` — the composite anomaly field
- `SPG1_composite_MPI_ESM_TRSF.png` — the map above

## SPG1 events and the AMOC in MPI-ESM-TRSF (`spg1_amoc_mpi.py`)

The annual max AMOC at 30°N for this run comes from Jiang et al.
([ZhiyiJiang/Transient-Holocene-AMOC](https://github.com/ZhiyiJiang/Transient-Holocene-AMOC),
tag v3.2, `Original_max_amoc_30n_data/mpi43_moc30n_ann.nc`; downloaded into
`holocene_transients/MPI_ESM_TRSF/`). Its time axis (−7.95 to −0.101 ka BP,
7,850 annual values) maps 1:1 onto model years 1001–8850 of the SST file,
confirming `mpi43` is the same `slo0043` run.

![AMOC vs SPG1 events in MPI-ESM-TRSF](results/figures/SPG1_MPI_ESM_TRSF_slo0043_100101_885012_amoc.png)

**The SPG1 events are strongly AMOC-coupled: 69 of the 74 events (93%)
coincide with a decadal AMOC weakening, averaging −1.5 Sv (~1.4 standard
deviations of the AMOC's decadal variability).** In more detail:

- The decadal running means of AMOC and SPG winter SST correlate at
  r = 0.55, and their concurrent 10-year *changes* at r = 0.64 — with the
  best lag at exactly 0 years. At decadal resolution the two move together;
  there is no detectable lead that would let the AMOC serve as an
  early-warning precursor of SPG cooling in this run (or vice versa).
- The superposed-epoch composite tells an overshoot-and-collapse story:
  relative to each event's pre-event decade, the AMOC is typically
  *anomalously strong* in the ~10–15 years just before an event (the same
  selection effect that makes SST high before the drop), then falls
  abruptly by ~2.3 Sv, bottoming out ~3–5 years *after* the SST peak-drop
  year, and recovers only partially over the following 10–15 years —
  settling ~1 Sv below the pre-event level. That incomplete recovery is
  consistent with the high SPG1P persistence fraction (66/74).
- The relationship is not symmetric: every event peak sits in the
  cooling/weakening quadrant of the scatter, but plenty of years with
  equally large AMOC declines (< −2 Sv) do *not* produce an SPG1 event —
  AMOC weakening is close to necessary but not sufficient for SPG cooling
  of this magnitude in this model.
- The converse view (blue squares in the scatter) uses **AMOC-decline
  events**: the SPG1 definition applied to the AMOC, with a −2.0 Sv/decade
  threshold (1.8σ) that gives the same number of events (75). At their peaks
  the SPG cools by **−0.37 °C per decade on average** (median −0.39 °C;
  1.3σ of the SST decadal change). 67 of 75 show some SPG cooling, but only
  21 of 75 cross the −0.5 °C SPG1 threshold. In the scatter the two event
  sets form an L-shape that overlaps only in the lower-left corner: strong
  AMOC declines reliably cool the SPG, but usually not by enough to count
  as an SPG1 event, and most SPG1 events need only a moderate AMOC decline
  (−1.5 Sv on average).

Caveat: this AMOC index is the annual maximum overturning at 30°N, well
south of the SPG; a 45°N or SPG-latitude index might show tighter (or
lead–lag) coupling with the gyre itself.

Output files: `results/figures/SPG1_..._amoc.png` and
`results/data/SPG1_..._amoc.csv` (AMOC series, running mean and decadal
change on the model-year axis).

## Climate impacts of AMOC weakening vs SPG1 events (`spg1_amoc_impacts_mpi.py`)

To separate what the SPG1 events do from what an AMOC slowdown does, winter
(DJFM) SST, surface air temperature and precipitation, plus annual-mean
(calendar-year) precipitation, for MPI-ESM-TRSF
(monthly `tas`/`pr`/`sst` from `/data/oacd/input_for_cvdp/MPI_ESM_TRSF/`)
are mapped three ways on the same decadal footing:

- **SPG1 composite**: the 74 SPG1 events, mid-event winter minus the
  preceding 10 winters (as `spg1_composite.py`, now also for tas and pr);
- **AMOC-decline composite**: the SPG1 logic applied to the 30°N AMOC
  instead of SPG SST, i.e. years where its decadal running mean falls by
  more than a threshold over 10 years. The threshold, −2.0 Sv/decade
  (1.8σ), is chosen to give the same number of events (75 vs 74), so the
  two selections are equally strict. Same anomaly definition;
- **regressions** of the 10-yr change in each grid point's decadal running
  mean on the 10-yr change of (i) the AMOC and (ii) the SPG1 index
  (SPG-box winter SST), using all years rather than just events (the 10-yr
  differencing removes the orbital trend). The values quoted below are per
  1 Sv weakening; the regression figure scales each to a 1σ decline of its
  index (1.11 Sv; 0.29 °C) so the two share a colour scale.

```bash
SPG1_CACHE=/some/scratch python spg1_amoc_impacts_mpi.py
```

(The per-winter/per-year fields, ~0.6 GB per variable and season, are
cached in `$SPG1_CACHE`, default `results/data`. Annual composites use the
mid-event year minus the preceding 10 years.)

![SPG1 events vs AMOC weakening](results/figures/SPG1_vs_AMOC_impacts_MPI_ESM_TRSF.png)

Only 34 of the 75 AMOC declines fall within 5 years of an SPG1 event (33 of
74 SPG1 events coincide with one). This is consistent with the AMOC analysis
above: AMOC weakening accompanies SPG events but does not reliably produce
them. North Atlantic sector (20–80°N, 90°W–40°E) pattern correlations with
the SPG1 composite, and SPG-box means:

| | SST (DJFM) | tas (DJFM) | pr (DJFM) | pr (annual) |
|---|---|---|---|---|
| pattern r: SPG1 vs AMOC-decline composite | 0.80 | 0.28 | 0.38 | 0.50 |
| pattern r: SPG1 vs regression | 0.79 | 0.53 | 0.48 | 0.61 |
| pattern r: SPG1 vs AMOC declines *without* SPG1 | 0.58 | **−0.34** | 0.05 | 0.34 |
| SPG box, SPG1 composite | −0.43 °C | −0.57 °C | +0.01 mm/d | −0.02 mm/d |
| SPG box, AMOC-decline composite | −0.26 °C | −0.23 °C | −0.02 mm/d | −0.03 mm/d |
| SPG box, per 1 Sv weakening | −0.17 °C | −0.19 °C | −0.03 mm/d | −0.02 mm/d |

- **SST: the same fingerprint.** AMOC weakening produces the
  SPG-cold / Gulf Stream-warm dipole of the SPG1 composite (r ≈ 0.8), only
  weaker in the box (about 60% as strong for an equally strict selection).
  The regression adds cooling extending into the Nordic, Barents and
  Greenland Seas, where the SPG1 composite has slight warming.
- **Air temperature: different patterns.** AMOC weakening cools the whole
  Arctic/sub-Arctic, including northern Eurasia (≈ −0.2 to −0.3 °C per Sv
  in the regression): the classic hemispheric AMOC fingerprint. The SPG1
  composite instead pairs strong cooling over Labrador, Baffin and Greenland
  (beyond −1 °C) with comparable *warming* over the Barents Sea and northern
  Eurasia. The split composite (below) shows where that warming comes from:
  AMOC declines that come with an SPG1 event have the Eurasian warming,
  while those without one have Eurasian *cooling* (pattern r = −0.34 against
  SPG1). The Eurasian warm anomaly is therefore an atmospheric-circulation
  response tied to the SPG cooling itself (NAO-like), not an AMOC effect.
- **Precipitation.** The regression shows the expected AMOC signature in the
  tropics: a southward shift of the Atlantic ITCZ (drying from about 0–10°N
  and over northern South America, wetting just south of the equator) plus
  drying over the cooled northern North Atlantic and Nordic Seas. The SPG1
  composite shares the North Atlantic part (r ≈ 0.4–0.5), but its tropical
  signals, mostly in the Pacific, are dominated by noise from single
  winters (note the regression's much smaller scale, ~0.05 mm/day per Sv).
- **Annual-mean precipitation** gives the clearest AMOC fingerprint. The
  regression shows a clean southward shift of the Atlantic and eastern
  Pacific ITCZ: a drying band at ~5–15°N from the Caribbean and northern
  South America across the tropical North Atlantic to West Africa/the Sahel,
  and wetting just south of the equator from NE Brazil to the Gulf of
  Guinea (up to ~0.06 mm/day per Sv). It also shows drying over the cooled
  SPG, Nordic Seas and northern Europe, with a wet band along the warmed
  Gulf Stream. The AMOC-decline composite reproduces the southern-tropical
  Atlantic wetting. The SPG1 composite matches the regression better
  annually than in winter (r = 0.61 vs 0.48), mostly through the
  extratropical North Atlantic (Gulf Stream wet band, drying to the north).
  Its tropical Atlantic shift is weak and its Pacific is dominated by
  ENSO-like noise. Unlike temperature, annual rainfall over the North
  Atlantic responds similarly whether or not an SPG1 event occurs (r = 0.34
  for AMOC declines without one, vs 0.05 in winter): the annual rainfall
  response is closer to a direct AMOC/SST response, while the
  winter-specific part is shaped by the event's circulation anomaly.

![AMOC declines with vs without SPG1 events](results/figures/AMOC_declines_with_vs_without_SPG1_MPI_ESM_TRSF.png)

### Regression patterns: SPG cooling vs AMOC weakening

![Regression patterns of SPG cooling and AMOC weakening](results/figures/SPG1_vs_AMOC_regressions_MPI_ESM_TRSF.png)

Regressed over all years, the two indices give much more similar patterns
than the event composites. North Atlantic sector pattern correlations
between the SPG and AMOC regressions are 0.93 (SST), 0.82 (tas), 0.80
(winter pr) and 0.84 (annual pr). This is expected, since the decadal
changes of the two indices are themselves correlated at r = 0.64. The
differences show what goes with the SPG beyond the AMOC:

- **SST:** a 1σ SPG cooling concentrates the cold anomaly in the gyre and
  Labrador/Irminger Seas, while a 1σ AMOC weakening spreads it further
  into the Nordic and Barents Seas. Both have the Gulf Stream warm spot.
- **Air temperature:** the SPG regression has the strongest cooling over
  Labrador, Baffin and Greenland (about −0.45 °C per 1σ, against
  −0.35 °C in the SPG box), with *weak warming over the Barents Sea and
  northern Eurasia*. This is a muted form of the dipole in the SPG1
  composite. The AMOC regression cools the whole Arctic, Eurasia included.
  Most of this contrast lies east of 40°E, outside the sector used for the
  pattern correlations, so the 0.82 overstates the agreement over Eurasia.
- **Precipitation:** both show drying over the gyre and the wet Gulf Stream
  band. In the tropics they differ:
  - The AMOC regression has a clear southward Atlantic ITCZ shift, with
    wetting from NE Brazil to the Gulf of Guinea.
  - The SPG regression has a weaker version of that wetting, but a strong
    northern-tropical drying band from Central America to West Africa in
    the annual mean.
  - The SPG regression also has large tropical Pacific signals (in winter,
    wetter central/eastern equatorial Pacific and a drier Maritime
    Continent, El Niño-like) that the AMOC regression lacks. This may be an
    ENSO/Pacific link to decadal SPG variability in this model. The
    regression cannot say which way it acts.

Composite maps are stippled where fewer than two-thirds of the events
have an anomaly of the same sign as the composite mean (`AGREE_FRAC` in
the script; grid points where the field never varies, e.g. SST over land
and under sea ice, are not stippled). By that test the event composites
are robust over only 2–8% of the globe:

- **Robust:** the SPG/Labrador Sea cooling and Gulf Stream warming in SST,
  the cooling over Labrador, Baffin and Greenland in air temperature, and
  in the AMOC-decline composite the high-Arctic cooling.
- **Not robust:** almost everything else, including the Eurasian warming in
  the SPG1 composite and the tropical rainfall patterns. These are
  consistent averages, but individual events often have the opposite sign.

Caveats: each event composite uses one winter per event, so it is noisy
(especially for pr and away from the North Atlantic). The regression is far
smoother but assumes a linear response. A typical AMOC event drop of ~2–3 Sv
gives regression-implied anomalies about 2–3× the per-Sv values. The AMOC
index is at 30°N (see above).

Output files: `results/figures/SPG1_vs_AMOC_impacts_MPI_ESM_TRSF.png`,
`results/figures/AMOC_declines_with_vs_without_SPG1_MPI_ESM_TRSF.png`,
`results/figures/SPG1_vs_AMOC_regressions_MPI_ESM_TRSF.png`,
`results/data/SPG1_..._amoc_events.csv` (AMOC-decline events with an
SPG1-overlap flag), `results/data/SPG1_vs_AMOC_impacts_MPI_ESM_TRSF_stats.csv`
and the composite/regression fields in
`results/data/SPG1_vs_AMOC_impacts_MPI_ESM_TRSF.nc`.

## Results: UKESM1-0-LL historical+ssp245 (`spg1_events_ukesm.py`)

The `UKESM1_geog0121` folder holds CMIP6 UKESM1-0-LL output. The r1i1p1f2
member has `tos` (native ORCA1 grid) for historical (1850–2014) and ssp245
(2015–2100); the script concatenates them, selects the SPG box with a 2D
lat/lon mask, and area-weights with the model's `areacello` — so land is
properly excluded here, unlike the regridded MPI file. UKESM's 360-day
calendar means all months get equal weight in the DJFM mean.

Three SPG1 events in 250 winters, all persistent (SPG1P):

| Event | Peak year | Peak 10-yr drop |
|---|---|---|
| 1925–1930 | 1928 | −0.82 °C |
| 1973 | 1973 | −0.54 °C |
| 2015–2023 | 2020 | −0.85 °C |

![SPG1 events in UKESM1-0-LL hist+ssp245](results/figures/SPG1_UKESM1-0-LL_historical-ssp245_r1i1p1f2_timeseries.png)

The most striking event is 2015–2023: the SPG warms sharply through the
1990s–2000s (running mean peaks ~7.1 °C around 2007) then drops ~1 °C into
the late 2010s before the long-term ssp245 warming resumes. It counts as
persistent because the running mean never recovers to its 2005 baseline
within the following decade. No events occur after 2023 — under ssp245 the
box just warms steadily. The event count and timing are broadly in line with
what the PROMOTE report found for the related TerraFIRMA UKESM1.2
hist+ssp245 run.

## UKESM ensemble composites (`spg1_ukesm_composites.py`)

The 13 historical member folders (`ens-r1`…`ens-r19`, 1850–2014) have
monthly `pr`/`ts` but no `tos`, so SPG1 events are detected per member from
the SPG-box mean of `ts` (skin temperature = SST over ocean; the box mean
includes the small land areas, as no `sftlf` is local). The members yield
1–7 events each, 47 in total, all pooled into the composite (mid-event
winter minus the preceding 10 winters, as for MPI).

![UKESM ensemble winter composites](results/figures/SPG1_composite_UKESM_ensemble_winter.png)

The SST panel shows the expected strong cooling in and around the SPG box,
deepest in the Labrador Sea/Davis Strait, but with an interesting difference
from the MPI composite: a pronounced winter *warming* over the Nordic Seas,
Barents region and the Eurasian continent, suggesting these events in UKESM
come with a large-scale circulation shift rather than being purely local.
The precipitation panel shows drying over and south of the cooled SPG and a
wetter band along the mid-Atlantic storm track towards southern Europe —
consistent with a southward-shifted jet responding to the cold anomaly.

### Extreme indices (xclim; r1i1p1f2 only)

Daily data exists only for r1i1p1f2 (`additional_files`). For each of the
three hist+ssp245 events, annual RX5day
(`xclim.indicators.atmos.max_n_day_precipitation_amount`) and frost days
were computed for the 10 years from the event start versus the 10 years
before, and the three difference maps averaged:

![UKESM extremes composites](results/figures/SPG1_composite_UKESM_extremes_r1i1p1f2.png)

- **Frost days** show a coherent story: an *increase* (up to ~10 days/yr)
  over the northwest Atlantic around the SPG box and adjacent eastern
  Canada — the local imprint of the cooling — against a backdrop of
  frost-day *decreases* in the Barents/Nordic and Southern Ocean sea-ice
  zones. That backdrop is largely the underlying warming trend between the
  two decades (especially for the 2015–2024 vs 2005–2014 event), not an SPG
  signal.
- **RX5day** is essentially speckle at 3 events — single-gridpoint extreme
  statistics need a much larger sample; there is no coherent North Atlantic
  signal to read.

Caveat: no daily `tasmin` is available locally, so **frost days are computed
from daily-mean `tas` < 0 °C**, which undercounts true frost days (xclim was
fed `tas` renamed to `tasmin`, with its CF checks set to log-only). The
ensemble version below removes this caveat by streaming true `tasmin` from
ESGF.

### Ensemble extreme indices (`spg1_ukesm_extremes_ensemble.py`)

The same two indices recomputed for **all 33 events of the historical+ssp370
ensemble detection**, using daily `pr` and **true `tasmin`** streamed from
the CEDA THREDDS server via OPeNDAP (URLs from `esgf_missing_files.csv`;
only r1's historical `pr` is local). Practicalities: OPeNDAP delivers
~2 MB/s per connection and THREDDS rejects responses over 500 MB, so reads
are chunked in 5-year slabs, members run in parallel (4 processes), and the
analysis is restricted to an Atlantic/Europe sector (90°W–40°E, 20–85°N)
that contains the coherent signal seen in the r1-only maps — a global pull
would be ~50 GB. The run takes ~25 minutes; each event decade-difference is
computed as before (10 years from event start minus the 10 years before).

![Ensemble RX5day composite](results/figures/SPG1_composite_UKESM_extremes_ensemble_rx5day.png)

![Ensemble frost days composite](results/figures/SPG1_composite_UKESM_extremes_ensemble_frostdays.png)

With 11× more events the composites become coherent:

- **Frost days** now show a clean dipole: an increase of up to ~15–20
  days/yr over the cooled ocean itself, centred in the western/central SPG
  box, against strong *decreases* (beyond −20 days/yr) along the Nordic
  Seas/Barents ice edge. The latter is the sea-ice retreat and background
  warming between the two decades (many events sit in the warming scenario
  era) rather than an SPG response; land areas show only weak changes.
- **RX5day** is no longer pure speckle: a band of *reduced* 5-day rainfall
  maxima (~2–6 mm) sits over the SPG box and extends northeast past Iceland,
  with weak increases in the mid-latitude Atlantic south of ~50°N —
  consistent with reduced evaporation over the cooled gyre and the southward
  storm-track shift seen in the winter-mean precipitation composite.
  Subtropical grid-point noise remains, as expected for a max-statistic with
  a modest sample.

## Remote data from ESGF (`esgf_missing_files.csv`)

The data missing locally exists on ESGF and is directly accessible via
OPeNDAP, no authentication needed — verified by opening remote files with
xarray. The CSV manifest lists one row per file (a `source_id` column
distinguishes the models; variable, experiment, member, OPeNDAP URL usable
directly in `xr.open_dataset(url)`, HTTPS download URL, SHA256 checksum).
Most UKESM files resolve on the CEDA THREDDS server; the MPI-ESM1-2-LR `tos`
were sourced from other nodes (LLNL/ORNL/DKRZ) as CEDA was returning 503s.

UKESM1-0-LL:
- `tasmin_day` hist+ssp245 r1i1p1f2 (for true frost days) — 4 files
- `sftlf` land fraction (piControl fx) — 1 file
- `tos_Omon` historical for the other 12 members — 24 files
- `tos_Omon` for every SSP member on ESGF: ssp126 (16 members), ssp245 (5),
  ssp370 (16), ssp585 (5); r4's ssp126/ssp585 include extensions to 2300
- `tasmin_day`/`pr_day` for all members and SSPs (see earlier commit)

MPI-ESM1-2-LR grand ensemble:
- `tos_Omon` hist+ssp245 for all 30 members (r1–r30 i1p1f1) — 420 files,
  used for the true-SST MPI-GE analysis below
- `tasmin_day` hist+ssp245 for all 30 members — 420 files (95 GB) from
  DKRZ, downloaded and checksum-verified for true frost days in
  `spg1_uk_extremes.py`; now held alongside the other MPI-GE daily fields
  in `/data/oacd/smiles/MPI/{historical,ssp245}/tasmin_day/`

Note: ssp245 and ssp585 have only 5 `tos` members (r1–r4, r8). The big
UKESM ensembles are **ssp370 and ssp126 (16 members each)**, including all
13 members held locally — so ssp370 is the natural scenario for extending
the ensemble event detection to 2100 (it is also the scenario used by
CANARI-LE in the PROMOTE report).

## Results: UKESM historical+ssp370 ensemble (`spg1_events_ukesm_ssp370.py`)

SPG1 detection on concatenated historical+ssp370 for all 13 members:
r1i1p1f2 read locally, the other 12 streamed from CEDA via OPeNDAP (only the
SPG-box hyperslab is requested, ~12–14 s per remote member). This uses
proper ocean `tos` with `areacello` weighting, unlike the `ts`-based
ensemble composites above.

**33 events across the 13 members over 1851–2100, 20 of them persistent.**

![SPG1 events in the UKESM hist+ssp370 ensemble](results/figures/SPG1_UKESM1-0-LL_historical-ssp370_ensemble.png)

- Event frequency varies a lot between members: r9 has 5, while r8 has none
  at all in 250 years.
- **9 events start in the scenario era (2015 onward)**, so SPG1 events keep
  occurring under ssp370 warming — including the two largest 21st-century
  drops: r3's 2055–2064 event (−1.10 °C/decade, non-persistent: the forced
  warming pulls SST back up) and r1's 2015–2025 event (−1.00 °C/decade,
  persistent), the same mid-2010s event seen in the ssp245 analysis. The
  latest is r10's at 2087–2089.
- The biggest events overall are still historical-era: r16's 1896–1906
  event reaches −1.40 °C/decade and r11 has a remarkable 19-year event
  (1936–1954, −1.27 °C/decade).
- These counts are not directly comparable to the 47 events used in the
  ensemble composites: those used `ts` (with land contamination) on
  historical-only data, whereas this uses masked `tos` — the cleaner index
  is evidently somewhat less noisy.

Output files: `SPG1_UKESM1-0-LL_historical-ssp370_ensemble_{events.csv,timeseries.csv,png}`
(the events CSV has a `member` column; the timeseries CSV is long-format).

## UKESM SPG1 events and the AMOC (`spg1_amoc_ukesm.py`)

AMOC 30°N annual timeseries (1850–2100) come from the CVDP summary files in
`/data/oacd/geog0121/UKESM1_summary_files/SMILE_members/` (variable
`amoc_timeseries_ann` in the `*_ssp370_*` files). Not every file carries the
AMOC diagnostics: 11 of the 13 detection members have it (r9 and r10 do
not), covering 24 of the 33 SPG1 events. Because ssp370 forces a large
common AMOC signal — a rise to ~18.5 Sv around 1985 followed by a collapse
to ~10 Sv by 2100 — the coupling statistics use member-minus-ensemble-mean
*anomalies*, unlike the (unforced) MPI analysis.

![AMOC vs SPG1 events in the UKESM ensemble](results/figures/SPG1_UKESM1-0-LL_historical-ssp370_ensemble_amoc.png)

**As in MPI, the events are AMOC-linked: 21 of 24 coincide with a decadal
AMOC anomaly decline, averaging −0.58 Sv (~1.0 standard deviation of the
internal decadal AMOC variability).** Points of comparison with MPI:

- The decadal running-mean anomalies correlate at r = 0.63 (pooled across
  members), similar to MPI's 0.55. But the concurrent 10-yr *changes*
  correlate at only r = 0.36 (MPI: 0.64), and the best lag has the **AMOC
  change leading the SST change by ~4 years** (r = 0.41) — a hint of
  precursor behaviour that was absent in MPI, though the improvement over
  lag 0 is modest.
- The superposed-epoch composite shows a shallower drop than MPI (~−0.9 Sv
  into the event against internal variability of ~0.6 Sv), with the AMOC
  anomaly staying ~0.3–0.5 Sv low for decades afterwards rather than
  recovering — consistent with UKESM events being fewer, longer and more
  persistent than MPI's.
- Event peaks scatter along the whole forced AMOC trajectory, including
  several on the steep post-2020 collapse: the SPG1 definition keeps
  finding internally-generated decadal events superimposed on the forced
  decline rather than simply flagging the decline itself.

Output files: `results/figures/SPG1_..._ensemble_amoc.png` and
`results/data/SPG1_..._ensemble_amoc.csv` (per member and year: AMOC and
its ensemble-mean-removed anomaly).

## Third model: MPI-ESM1-2-LR grand ensemble (`spg1_events_mpige_tos.py`)

The local MPI grand ensemble holding (`/data/oacd/smiles/MPI`) has 30
members (r1–r30, i1p1f1) of historical+ssp245, but only **daily** `tas`,
`pr` and `sfcWind` — no `tos`. The SPG1 index needs sea surface temperature,
so the monthly `tos` (Omon, native curvilinear grid) is sourced from ESGF
for all 30 members and streamed over OPeNDAP (only the SPG-box hyperslab per
file; URLs added to `esgf_missing_files.csv`). tos is already in °C; the
box mean is cos(lat)-weighted on the 2D cell latitudes, and the
proleptic-Gregorian calendar gives real DJFM month lengths.

> An earlier version (`spg1_events_mpige.py`, `spg1_mpige_composites.py`)
> used the SPG-box mean of daily `tas` as an SST *proxy*. That gave 135
> events / 88 persistent — more, and noisier, because near-surface air
> temperature over the box is more variable than SST and the box mean
> included land. The true-SST results below supersede it.

**95 SPG1 events in 7,500 member-winters (1851–2100), 78 persistent** —
1–7 per member (29 of 30 members have at least one; r2 has none), ~1.3 per
century. That is close to UKESM's rate (~1.0/century) and the MPI-ESM
Holocene transient (~1.0/century), and the persistent fraction (82%) is
higher than the tas proxy's (65%) — SST picks out fewer, cleaner, more
persistent events. 22 events start in the scenario era; under ssp245 they
keep occurring through 2100. The largest drop is −1.60 °C/decade (r4,
1895–1904, non-persistent).

![SPG1 events in the MPI-GE ensemble (true SST)](results/figures/SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble_tos.png)

### MPI-GE composites (`spg1_mpige_composites_tos.py`)

Keyed off the tos-based events. The winter temperature panel is now a
**genuine SST (tos) composite** streamed over OPeNDAP (native grid,
sea-ice sentinel values masked to the physical range), mid-event winter
minus the preceding 10 winters over all 95 events. Precipitation and the
xclim extreme indices (RX5day, frost days on the Atlantic/Europe sector)
come from the local daily fields as before; frost days still use daily-mean
`tas` < 0 °C (no `tasmin` in the holding) — an undercount.

![MPI-GE true-SST winter composites](results/figures/SPG1_composite_MPIGE_tos_winter.png)

![MPI-GE RX5day composite](results/figures/SPG1_composite_MPIGE_tos_extremes_rx5day.png)

![MPI-GE frost days composite](results/figures/SPG1_composite_MPIGE_tos_extremes_frostdays.png)

Using true SST changes the headline winter composite in an instructive way:

- **Winter SST (tos)**: strong cooling (to ~−0.9 °C) filling the SPG box,
  deepest in the Labrador/Irminger Sea, paired with a distinct **warm
  tongue (~+0.5 °C) just south of the box along the Gulf Stream / North
  Atlantic Current**. This is the classic subpolar-cold / Gulf Stream-warm
  dipole — the same ocean-dynamical fingerprint seen in the MPI Holocene
  `tos` composite and associated with AMOC/gyre changes. The tas proxy had
  smeared this into diffuse Nordic/Eurasian continental warming, so the
  true-SST field is a real improvement, not just a relabelling.
- **Winter precipitation**: drying around and south of the box, with an
  El Niño-like tropical Pacific signature, as in UKESM.
- **Frost days**: a sharp increase (locally >7 days/yr) over the cooled
  western SPG, with decreases over Scandinavia and the Barents ice edge —
  the same dipole as UKESM.
- **RX5day**: an increase band near 40°N off the US east coast on the
  southern flank of the shifted storm track, drying across the subtropical
  Atlantic/NW Africa, and reduced extremes in the Denmark Strait.

Output files: `SPG1_MPI-ESM1-2-LR_historical-ssp245_ensemble_tos_{events.csv,timeseries.csv,png}`,
`SPG1_composite_MPIGE_tos_winter.png` (+ `_winter_sst.nc`, `_winter_pr.nc`),
and `SPG1_composite_MPIGE_tos_extremes_{rx5day,frostdays}.png` (+ `_extremes.nc`).

## Extremes over the British Isles (`spg1_uk_extremes.py`)

Zoomed composites of the annual xclim extreme indices (RX5day, frost days)
around the British Isles for the two grand ensembles, keyed off their SPG1
events:

- **UKESM1-0-LL hist+ssp370** (13 members, 33 events): daily `pr` and true
  `tasmin` streamed from CEDA over OPeNDAP. CEDA I/O failures are common,
  so each member is cached in `SPG1_CACHE` as soon as it is done and
  failed members are retried on the next run.
- **MPI-ESM1-2-LR hist+ssp245** (30 members, 95 events): local daily `pr`
  and true daily `tasmin` downloaded from DKRZ into the local holding (see
  the ESGF section). The earlier daily-mean `tas` version gave
  2–3 times too few frost days (e.g. 12 vs 29 days/yr in south-east England).

Frost-day cells averaging under 1 day/yr (open sea) are masked.

The change for an event is the mean of the 10 years from its start minus
the mean of the 10 years before. The **non-event distribution** is the same
statistic at every start year whose 20-year window overlaps no event in
that member (2237 decades in UKESM, 4800 in MPI-GE). The event and
non-event figures both shade the composite mean change, on the same colour
scale. In the event figure, bold outlines enclose the grid cells where the
composite mean is significant at p < 0.05 in the Monte Carlo test below,
and thin labelled contours show the interdecadal variability (the standard
deviation of the non-event decadal changes; every 1 mm for RX5day and
every 2 days/yr for frost days).
In the non-event figure, they enclose cells where more than 75% of the
decades share the sign of the mean change. A third figure shades the
standard deviation of the non-event changes.

![SPG1 event extremes over the British Isles](results/figures/SPG1_UK_extremes_events.png)

![Non-event decadal changes in extremes over the British Isles](results/figures/SPG1_UK_extremes_nonevents.png)

![Non-event variability of extremes over the British Isles](results/figures/SPG1_UK_extremes_nonevents_std.png)

Hardly any cell reaches 75% sign agreement, for events or non-events. Over the British Isles the
median agreement is 50–58%, close to a coin toss. The best cells reach 76%
(UKESM RX5day, the drying west of Scotland; the only outlined land-adjacent
cells), 71% (MPI-GE frost days) and at most 68% for any non-event
composite. So none of the composite-mean patterns is robust across events
at this level.

### Monte Carlo significance

Sign agreement asks whether individual events agree. A Monte Carlo test asks
instead whether the composite *mean* is unusual. Each of 10,000 random
composites draws as many non-event decades as there are events, matching
each event with a decade that starts within ±20 years of it (from any
member). Random composites therefore share the events' timing and their
share of the forced trend. The p-value is two-sided: twice the smaller tail
fraction of random composite means at least as far out as the real one.

![Monte Carlo p-values of the composite mean changes](results/figures/SPG1_UK_extremes_pvalue.png)

The test is well calibrated: fake event sets drawn from the non-event
decades themselves give p < 0.05 at 4–6% of grid cells in the 50–59°N,
11°W–2°E box. The real events give 20% (UKESM RX5day), 22% (UKESM frost
days), 11% (MPI-GE RX5day) and 37% (MPI-GE frost days). The 95th
percentiles of the fake fractions are 14%, 10%, 14% and 34%. So three of
the four panels are field-significant at about 5%, and MPI-GE RX5day is
not. The significant regions are:

- **UKESM RX5day**: the drying of extremes west and north-west of Scotland
  (p < 0.01 over the Hebrides and the sea beyond).
- **UKESM frost days**: scattered cells in Ireland, western Scotland and
  the English Midlands. Here events lose fewer frost days than
  time-matched non-event decades (the island of Ireland average has
  p = 0.03).
- **MPI-GE frost days**: the loss of frost days over southern England and
  Wales (p < 0.01; Wales area average p = 0.01, England p = 0.06), plus a
  small gain over northern Scotland and the sea to its north.
- **MPI-GE RX5day**: only East Anglia and isolated sea cells (England
  average p = 0.04), which is not field-significant.

Area averages use Natural Earth `admin_0_map_units` outlines, weighted by
each cell's fractional overlap and cos(lat). The island of Ireland combines
Ireland and Northern Ireland. The regions are small relative to the model
grids, as these grid-cell equivalents show:

| region | UKESM | MPI-GE |
|---|---|---|
| England | 7.4 | 4.9 |
| Wales | 1.2 | 0.8 |
| Scotland | 4.9 | 3.3 |
| Ireland (island) | 4.8 | 3.2 |

Event vs non-event area averages for England:

| | event mean | % > +1 / < −1 | non-event mean ± std | % > +1 / < −1 |
|---|---|---|---|---|
| UKESM RX5day (mm) | +0.7 | 45 / 36 | +0.6 ± 4.6 | 45 / 36 |
| UKESM frost days | −0.4 | 33 / 42 | −1.1 ± 3.9 | 25 / 52 |
| MPI-GE RX5day (mm) | −0.5 | 33 / 45 | +0.1 ± 2.8 | 36 / 34 |
| MPI-GE frost days | −2.0 | 31 / 62 | −1.2 ± 5.5 | 33 / 51 |

- **The ±1 threshold sits well inside the decadal noise.** Decade-to-decade
  changes have standard deviations of 3–6 mm (RX5day) and 2–6 days/yr
  (frost days), so 25–50% of non-event decades already pass ±1 in each
  direction. The event contours mostly sit in the same range.
- **Frost days: the two models disagree in sign, relative to non-event
  decades.** In UKESM, events lose fewer frost days than non-event decades
  (about +0.7 days/yr relative to the ssp370 warming trend in England, +1
  in Scotland and +0.7 in Ireland). In MPI-GE, events lose *more* frost
  days than non-event decades over England and Wales (about −0.8 to −1.1
  days/yr), and slightly fewer in Scotland. The MPI-GE result survives the
  switch from daily-mean `tas` to true `tasmin`, so it is not an artefact
  of the frost-day definition. All of these offsets are small (≤ 0.3
  non-event standard deviations).
- **RX5day**: no consistent UK signal. UKESM dries extremes over the sea
  north-west of Scotland (Scotland −0.5 mm vs +0.8 for non-events), and
  MPI-GE is near zero everywhere.

Output files: `SPG1_UK_extremes_{events,nonevents,nonevents_std,pvalue}.png`;
`SPG1_UK_extremes_{UKESM,MPIGE}_annual.nc` (annual indices per member);
`SPG1_UK_extremes_{UKESM,MPIGE}_events.nc` (per-event change fields);
`SPG1_UK_extremes_{UKESM,MPIGE}_regions_events.csv` (one row per event and
region, with member and start year);
`SPG1_UK_extremes_{UKESM,MPIGE}_pvalue.nc` (gridded Monte Carlo
p-values); and `SPG1_UK_extremes_regions_summary.csv` (event vs non-event
statistics, including each region's Monte Carlo p-value, `event_p_mc`).
