# HGE synthpop explorer

A Streamlit app for exploring the HGE synthpop mock catalog (run `hge_111926`) and trying out
target selection and extinction strategies. It queries the Parquet catalog
(`../hge_111926_parquet`, built by `../make_synthpop_parquet.py`) with DuckDB, so it never
loads the full 20M-star catalog into memory.

## Run locally

```bash
pip install -r requirements.txt
streamlit run app.py
```

By default the app reads `../hge_111926_parquet`. Point it elsewhere with `SYNTHPOP_DATA`, which
can be a local directory or an HTTPS base URL that serves `fields.parquet` and `stars/*.parquet`.

## Read the catalog from the SAS

The catalog is on the SAS at `$SAS_BASE_DIR/sdss6work/target/hge/hge_111926/`, served over
HTTPS (collaboration login) by the mirror:

```bash
SYNTHPOP_DATA=https://data.mirror.sdss.org/sas/sdss6work/target/hge/hge_111926 \
SYNTHPOP_ALLOW_SQL=0 streamlit run app.py
```

DuckDB reads only the columns and row groups each query needs. A single field takes about a
second; the whole footprint takes about 40 s on first load (results are then cached).

**Login.** When the app reads from the SAS, each user logs in with their own SDSS
collaboration (SAS) username and password. The app checks the login against the SAS and keeps
it only in that browser session: it is not stored, logged, or shared with other users, and
**Log out of the SAS** in the sidebar forgets it. No credentials go into the repo or into
Streamlit secrets.

For local use you can skip the form by putting the login in `SYNTHPOP_USER` and
`SYNTHPOP_PASSWORD`, or in a `~/.netrc` entry for the data host:

```
machine data.mirror.sdss.org
    login ...
    password ...
```

## Deploy on Streamlit Cloud

Create the app at https://share.streamlit.io from this repo (`main`, `app.py`). No secrets are
needed: with no local catalog the app reads the SAS mirror and asks each user to log in.

In remote mode the **Export** tab's Python snippet logs in the same way (from `~/.netrc`) and
lists the selected fields' files explicitly, since HTTP has no directory listing.

| variable | default | meaning |
|---|---|---|
| `SYNTHPOP_DATA` | `../hge_111926_parquet` if it exists, else the SAS mirror URL | catalog directory or base URL |
| `SYNTHPOP_ALLOW_SQL` | `1` for local data, `0` for remote | `0` disables the SQL tab and the extra-condition box (do this on any shared server: DuckDB SQL can read local files and URLs) |
| `SYNTHPOP_EXPORT_LIMIT` | `500000` | maximum rows per download |

## What it does

- **Sidebar selection**: fields (by l/b of the field center, or picked by name or box-selected
  on the map), populations, MIST phase, magnitude and color cuts (observed or dereddened),
  A_Ks, log g, Teff, [Fe/H], distance, plus an optional raw SQL condition.
- **Field map**: each field drawn at its true size, colored by the weighted density of the
  selected stars or by the mean of any quantity.
- **Diagrams**: two weighted 2D histograms (default: J−Ks vs H and Teff vs log g), with any
  quantity on either axis, colored by star count or by the mean of a third quantity.
- **Histograms**: weighted histograms stacked by population group, in stars/deg² or real-star
  counts, optionally cumulative.
- **Populations**: counts, densities, fractions and weighted mean properties per population.
- **Export**: download the selection (CSV/Parquet), and copy the DuckDB SQL that reproduces it.
- **SQL**: free-form DuckDB SQL over `stars` and `fields`; `{sel}` stands for the current selection.

All counts are weighted: each model star represents `scale_factor` real stars
(synthpop generated only `1/scale_factor` of the stars in each field).

Dereddened quantities use the A_J/A_Ks and A_H/A_Ks ratios set in the sidebar (default
Indebetouw et al. 2005). `A_Ks (RJCE)` is the Majewski et al. (2011) estimate,
0.918 (H − [4.5] − 0.08), so it can be compared directly with the model's true `a_ks`.

For charts, the 11 populations are grouped into five colors: bar, young thin disk (<2 Gyr),
old thin disk (2–10 Gyr), thick disk, and halo.
