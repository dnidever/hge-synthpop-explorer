"""
HGE synthpop explorer: a Streamlit app over the Parquet catalog built by
make_synthpop_parquet.py.

Run:
    streamlit run app.py

Environment variables:
    SYNTHPOP_DATA          catalog directory or base URL (default: ../hge_111926_parquet if it
                           exists, else the SAS mirror URL)
    SYNTHPOP_ALLOW_SQL     "1" enables the free-form SQL box and extra-condition field
                           (default 1 for local data, 0 for remote data; keep it 0 on a
                           shared server)
    SYNTHPOP_EXPORT_LIMIT  maximum rows in a download (default 500000)

Password-protected HTTPS data (the default when there is no local catalog: the SAS mirror,
https://data.mirror.sdss.org/sas/sdss6work/target/hge/hge_111926) uses HTTP Basic auth.
Each user types their own SAS login into the app; it is checked against the SAS and kept only
in that browser session. For local use the login can instead come from SYNTHPOP_USER /
SYNTHPOP_PASSWORD or a ~/.netrc entry for the data host, and then no form is shown.
"""
import base64
import io
import netrc
import os
from pathlib import Path
import urllib.error
import urllib.request
from urllib.parse import urlparse

import duckdb
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.colors import sample_colorscale

HERE = Path(__file__).resolve().parent


def setting(name, default):
    """Environment variable, else a Streamlit secret (top level or inside any section, since
    TOML puts every key after a [section] header into that section), else the default."""
    if name in os.environ:
        return os.environ[name]
    try:
        if name in st.secrets:
            return str(st.secrets[name])
        for v in st.secrets.values():
            if hasattr(v, 'keys') and name in v:
                return str(v[name])
    except Exception:  # no secrets file
        pass
    return default


LOCAL_DATA = HERE.parent / 'hge_111926_parquet'
SAS_DATA = 'https://data.mirror.sdss.org/sas/sdss6work/target/hge/hge_111926'
# local copy if there is one, else the SAS mirror (e.g. on Streamlit Cloud)
DATA = setting('SYNTHPOP_DATA', str(LOCAL_DATA) if LOCAL_DATA.is_dir() else SAS_DATA)
DATA = DATA.strip().rstrip('/')
REMOTE = DATA.startswith(('http://', 'https://', 's3://', 'gs://'))
# free-form SQL is off by default when serving remote (password-protected) data
ALLOW_SQL = setting('SYNTHPOP_ALLOW_SQL', '0' if REMOTE else '1') == '1'
EXPORT_LIMIT = int(setting('SYNTHPOP_EXPORT_LIMIT', 500_000))

# --- populations -----------------------------------------------------------------------
POPS = [  # index, name, description
    (0, 'bar', 'Bar/bulge'),
    (1, 'disk1', 'Thin disk 0–0.15 Gyr'),
    (2, 'disk2', 'Thin disk 0.15–1 Gyr'),
    (3, 'disk3', 'Thin disk 1–2 Gyr'),
    (4, 'disk4', 'Thin disk 2–3 Gyr'),
    (5, 'disk5', 'Thin disk 3–5 Gyr'),
    (6, 'disk6', 'Thin disk 5–7 Gyr'),
    (7, 'disk7', 'Thin disk 7–10 Gyr'),
    (8, 'halo', 'Halo'),
    (9, 'thick_disk_old', 'Thick disk (old)'),
    (10, 'thick_disk_young', 'Thick disk (young)'),
]
POP_LABEL = {i: f'{i} {name} — {desc}' for i, name, desc in POPS}
# 11 populations are too many hues to tell apart, so charts color by 5 groups.
GROUPS = ['Bar', 'Young thin disk (<2 Gyr)', 'Old thin disk (2–10 Gyr)', 'Thick disk', 'Halo']
GROUP_SQL = ("CASE WHEN pop = 0 THEN 0 WHEN pop <= 3 THEN 1 WHEN pop <= 7 THEN 2 "
             "WHEN pop IN (9, 10) THEN 3 ELSE 4 END")
GROUP_COLORS = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']
SEQ = ['#cce3fd', '#b6d5f8', '#9dc8f7', '#84b9f3', '#6aabf1', '#519ced', '#338ced',
       '#257de0', '#2370cd', '#1b64be', '#1757ac', '#0f4a96', '#0e3d7e']
SEQ_SCALE = [[i / (len(SEQ) - 1), c] for i, c in enumerate(SEQ)]
PHASES = {-1: 'pre-main sequence', 0: 'main sequence', 2: 'RGB', 3: 'core He burning',
          4: 'early AGB', 5: 'TP-AGB', 6: 'post-AGB'}

RAW_COLUMNS = ['star_id', 'field', 'pop', 'pop_name', 'mass_initial', 'age', 'feh_initial',
               'mass', 'dist', 'l', 'b', 'vr_bc', 'pm_l', 'pm_b', 'x', 'y', 'z', 'u', 'v', 'w',
               'vr_lsr', 'a_ks', 'logl', 'logteff', 'logg', 'feh', 'log_radius', 'phase',
               'gaia_g', 'gaia_bp', 'gaia_rp', 'j', 'h', 'ks', 'irac_36', 'irac_45',
               'scale_factor', 'weight']
DEFAULT_EXPORT = ['star_id', 'field', 'pop_name', 'l', 'b', 'j', 'h', 'ks', 'irac_45', 'a_ks',
                  'logteff', 'logg', 'feh', 'age', 'dist', 'vr_bc', 'scale_factor', 'weight']


def quantities(aj, ah):
    """label -> (SQL expression, reverse axis by default)."""
    return {
        'H': ('h', True), 'J': ('j', True), 'Ks': ('ks', True), 'Gaia G': ('gaia_g', True),
        'J − Ks': ('(j - ks)', False), 'J − H': ('(j - h)', False), 'H − Ks': ('(h - ks)', False),
        'H − [4.5]': ('(h - irac_45)', False), 'BP − RP': ('(gaia_bp - gaia_rp)', False),
        'H₀': (f'(h - {ah} * a_ks)', True), 'Ks₀': ('(ks - a_ks)', True),
        '(J − Ks)₀': (f'((j - ks) - ({aj} - 1) * a_ks)', False),
        '(H − Ks)₀': (f'((h - ks) - ({ah} - 1) * a_ks)', False),
        'A_Ks (model)': ('a_ks', False),
        'A_Ks (RJCE)': ('(0.918 * ((h - irac_45) - 0.08))', False),
        'Teff (K)': ('pow(10, logteff)', True), 'log g': ('logg', True), '[Fe/H]': ('feh', False),
        'Age (Gyr)': ('age', False), 'Mass (M☉)': ('mass', False), 'log L': ('logl', False),
        'Distance (kpc)': ('dist', False), 'R_GC (kpc)': ('sqrt(x * x + y * y)', False),
        'z (kpc)': ('z', False), 'l (deg)': ('l', True), 'b (deg)': ('b', False),
        'v_r (km/s)': ('vr_bc', False), 'μ_l (mas/yr)': ('pm_l', False),
        'μ_b (mas/yr)': ('pm_b', False), 'MIST phase': ('phase', False),
    }


# --- data access -----------------------------------------------------------------------
def sql_str(s):
    return "'" + str(s).replace("'", "''") + "'"


def sql_list(xs):
    return '[' + ', '.join(sql_str(x) for x in xs) + ']'


def star_file(field):
    return f'{DATA}/stars/{field}.parquet'


NEEDS_LOGIN = DATA.startswith(('http://', 'https://'))


def configured_login():
    """(user, password) from SYNTHPOP_USER/SYNTHPOP_PASSWORD or ~/.netrc (local use), else None."""
    if os.environ.get('SYNTHPOP_USER') and os.environ.get('SYNTHPOP_PASSWORD'):
        return os.environ['SYNTHPOP_USER'], os.environ['SYNTHPOP_PASSWORD']
    try:
        a = netrc.netrc().authenticators(urlparse(DATA).hostname)
        if a:
            return a[0], a[2]
    except (FileNotFoundError, netrc.NetrcParseError):
        pass
    return None


def current_login():
    """The login typed into this browser session, else a configured one. Never displayed."""
    return st.session_state.get('sas_login') or configured_login()


def basic_auth(login):
    return 'Basic ' + base64.b64encode(f'{login[0]}:{login[1]}'.encode()).decode()


def http_status(login):
    """HTTP status of a HEAD request for fields.parquet with this login (or None if no reply)."""
    req = urllib.request.Request(DATA + '/fields.parquet', method='HEAD')
    if login:
        req.add_header('Authorization', basic_auth(login))
    try:
        with urllib.request.urlopen(req, timeout=20) as r:
            return r.status
    except urllib.error.HTTPError as e:
        return e.code
    except Exception:  # DNS, timeout, refused
        return None


def login_form():
    """Ask for the SAS login; keep it only in this browser session's state."""
    st.title('HGE synthpop explorer')
    st.write('The synthpop catalog is on the SDSS Science Archive Server. Log in with your '
             '**SDSS-V wiki username and password**. They are checked against the SAS and kept '
             'only for this browser session: they are not stored, logged or shared with other users.')
    with st.form('sas_login_form'):
        user = st.text_input('SDSS-V wiki username', autocomplete='username')
        pw = st.text_input('SDSS-V wiki password', type='password', autocomplete='current-password')
        ok = st.form_submit_button('Log in', type='primary')
    st.caption(f'Data: `{DATA}`')
    if ok and user and pw:
        status = http_status((user, pw))
        if status == 200:
            st.session_state.sas_login = (user, pw)
            st.rerun()
        elif status == 401:
            st.error('The SAS rejected that username or password. Use your SDSS-V wiki login.')
        elif status is None:
            st.error("Can't reach the SAS right now; try again in a minute.")
        else:
            st.error(f'The SAS answered HTTP {status} for this catalog.')
    st.stop()


def open_db(login):
    con = duckdb.connect()
    if REMOTE:
        con.execute('INSTALL httpfs; LOAD httpfs;')
        if NEEDS_LOGIN and login:
            con.execute(f"CREATE SECRET synthpop_http (TYPE http, EXTRA_HTTP_HEADERS "
                        f"MAP {{'Authorization': {sql_str(basic_auth(login))}}}, SCOPE {sql_str(DATA)})")
    return con


def data_problem(err):
    """Explain why the catalog can't be read, without revealing the login."""
    lines = [f'**Data source:** `{DATA}`']
    login = current_login()
    if not REMOTE:
        lines.append('This is a local path; set `SYNTHPOP_DATA` to the catalog directory or URL.')
    elif NEEDS_LOGIN:
        status = http_status(login)
        hint = {401: ' (login rejected)', 403: ' (forbidden: the server may block this host)',
                404: ' (not found: check the URL)'}.get(status, '')
        lines.append(f'**HTTP check of fields.parquet:** '
                     f"{status if status else 'could not connect'}{hint}")
    msg = str(err)
    if login:
        for secret in (login[1], basic_auth(login).split()[1]):
            msg = msg.replace(secret, '***')
    lines.append(f'**DuckDB error:** `{type(err).__name__}: {msg[:500]}`')
    return '\n\n'.join(lines)


@st.cache_data
def load_fields(_login):
    # the catalog is the same for every logged-in user, so the field list is cached once;
    # the login is not part of the cache key (leading underscore)
    f = open_db(_login).execute(f'SELECT * FROM read_parquet({sql_str(DATA + "/fields.parquet")})').df()
    f['short'] = f.field.str.replace('hge_111926_', '', regex=False)
    return f


def connection():
    """This session's DuckDB connection (it carries this user's login)."""
    if 'con' not in st.session_state:
        con = open_db(current_login())
        f = load_fields(current_login())
        con.execute(f'CREATE VIEW stars AS SELECT * FROM read_parquet({sql_list(map(star_file, f.field))})')
        con.register('fields', f.drop(columns='short'))
        st.session_state.con = con
    return st.session_state.con


@st.cache_data(show_spinner='Querying…', max_entries=200)
def run(sql):
    # results are shared between sessions, but only logged-in sessions get this far
    return connection().cursor().execute(sql).df()


def fmt(x):
    if x is None or not np.isfinite(x):
        return '–'
    if abs(x) >= 1e6:
        return f'{x / 1e6:.2f} M'
    if abs(x) >= 1e4:
        return f'{x / 1e3:.1f} k'
    return f'{x:,.0f}' if abs(x) >= 100 else f'{x:.3g}'


# --- page ------------------------------------------------------------------------------
st.set_page_config(page_title='HGE synthpop explorer', layout='wide')
if NEEDS_LOGIN and not current_login():
    login_form()
try:
    fields = load_fields(current_login())
except Exception as err:
    st.error("Can't read the synthpop catalog.")
    st.markdown(data_problem(err))
    st.stop()


def log_out():
    for k in ('sas_login', 'con'):
        st.session_state.pop(k, None)


if st.session_state.get('sas_login'):
    st.sidebar.button('Log out of the SAS', on_click=log_out)


def on_map_select():
    """Box/lasso on the field map sets the field picker."""
    pts = st.session_state['fieldmap'].selection.get('points', [])
    names = [p['customdata'][0] for p in pts if p.get('customdata')]
    if names:
        st.session_state['pick'] = sorted(set(names))


# --- sidebar: the selection ---------------------------------------------------------------
sb = st.sidebar
sb.title('Selection')
with sb.expander('Fields', expanded=True):
    lr = st.slider('Field center l (deg)', -61.0, 61.0, (-61.0, 61.0), 0.5)
    br = st.slider('Field center b (deg)', -7.0, 7.0, (-7.0, 7.0), 0.1)
    pick = st.multiselect('…or pick fields (overrides l/b; box-select on the map works too)',
                          fields.field.tolist(), key='pick',
                          format_func=lambda s: s.replace('hge_111926_', ''))
sel_f = (fields[fields.field.isin(pick)] if pick else
         fields[fields.field_l.between(*lr) & fields.field_b.between(*br)])

with sb.expander('Extinction coefficients'):
    aj = st.number_input('A_J / A_Ks', value=2.50, step=0.05, format='%.2f')
    ah = st.number_input('A_H / A_Ks', value=1.55, step=0.05, format='%.2f')
    st.caption('Used only for the dereddened quantities (H₀, Ks₀, (J−Ks)₀, (H−Ks)₀). '
               'Defaults: Indebetouw et al. (2005). The model reddened its photometry '
               'with the SODC law (R_V = 2.5), so these are approximations.')
Q = quantities(aj, ah)
QK = list(Q)

conds = []
with sb.expander('Populations'):
    pops = st.multiselect('Include', [p[0] for p in POPS], default=[p[0] for p in POPS],
                          format_func=POP_LABEL.get)
    phases = st.multiselect('MIST phase (empty = all)', list(PHASES),
                            format_func=lambda p: f'{p} {PHASES[p]}')
if len(pops) < len(POPS):
    conds.append(f"pop IN ({', '.join(map(str, pops)) or 'NULL'})")
if phases:
    conds.append(f"round(phase) IN ({', '.join(map(str, phases))})")

with sb.expander('Photometry', expanded=True):
    mag = st.selectbox('Magnitude', ['H', 'H₀', 'Ks', 'Ks₀', 'J', 'Gaia G'])
    mr = st.slider(f'{mag} range', 0.0, 22.0, (0.0, 16.0), 0.1)
    col = st.selectbox('Color cut', ['(none)', 'J − Ks', '(J − Ks)₀', 'H − Ks', '(H − Ks)₀',
                                     'J − H', 'H − [4.5]', 'BP − RP'])
    if col != '(none)':
        c1, c2 = st.columns(2)
        cmin = c1.number_input('min', value=0.5, step=0.05, format='%.2f')
        cmax = c2.number_input('max', value=10.0, step=0.05, format='%.2f')
    amax = st.slider('Max A_Ks (model)', 0.0, 3.0, 3.0, 0.05)
if mr != (0.0, 16.0):
    conds.append(f'{Q[mag][0]} BETWEEN {mr[0]} AND {mr[1]}')
if col != '(none)':
    conds.append(f'{Q[col][0]} BETWEEN {cmin} AND {cmax}')
if amax < 3.0:
    conds.append(f'a_ks <= {amax}')

with sb.expander('Stellar parameters', expanded=True):
    lg = st.slider('log g', -1.0, 6.0, (-1.0, 6.0), 0.1)
    tf = st.slider('Teff (K)', 2000, 12000, (2000, 12000), 100,
                   help='At the right end, the upper limit is open (no cut on hot stars).')
    fh = st.slider('[Fe/H]', -4.0, 1.0, (-4.0, 1.0), 0.05)
    ds = st.slider('Distance (kpc)', 0.0, 25.0, (0.0, 25.0), 0.1)
if lg != (-1.0, 6.0):
    conds.append(f'logg BETWEEN {lg[0]} AND {lg[1]}')
if tf[0] > 2000:
    conds.append(f'logteff >= {np.log10(tf[0]):.5f}')
if tf[1] < 12000:
    conds.append(f'logteff <= {np.log10(tf[1]):.5f}')
if fh != (-4.0, 1.0):
    conds.append(f'feh BETWEEN {fh[0]} AND {fh[1]}')
if ds != (0.0, 25.0):
    conds.append(f'dist BETWEEN {ds[0]} AND {ds[1]}')

if ALLOW_SQL:
    extra = sb.text_input('Extra SQL condition (raw columns)',
                          placeholder='e.g. (j - ks) - 1.5 * a_ks > 0.5')
    if extra.strip():
        conds.append(f'({extra})')

WHERE = ' AND '.join(f'({c})' for c in conds) if conds else 'TRUE'

# --- header & summary ---------------------------------------------------------------------
st.title('HGE synthpop explorer')
st.caption(f'Run hge_111926 · {len(fields)} fields · {int(fields.nrows.sum()):,} model stars · '
           'H < 16 · MIST + Marshall dust. Each model star represents `scale_factor` real '
           'stars; all counts and densities below are weighted accordingly.')

if sel_f.empty:
    st.warning('No fields in the selection.')
    st.stop()

FROM = f'read_parquet({sql_list(map(star_file, sel_f.field))})'
AREA = float(sel_f.area.sum())

try:
    tot = run(f'SELECT count(*) AS n, sum(scale_factor) AS nreal FROM {FROM} WHERE {WHERE}').iloc[0]
except duckdb.Error as e:
    st.error(f'Query error: {e}')
    st.stop()
nrows, nreal = int(tot.n), float(tot.nreal or 0)

m = st.columns(5)
m[0].metric('Fields', f'{len(sel_f)}')
m[1].metric('Area', f'{AREA:,.0f} deg²')
m[2].metric('Model stars', fmt(nrows))
m[3].metric('Real stars represented', fmt(nreal))
m[4].metric('Mean stars/deg²', fmt(nreal / AREA) if AREA else '–')

if nrows == 0:
    st.info('No stars pass the current cuts.')
    st.stop()

tabs = st.tabs(['Field map', 'Diagrams', 'Histograms', 'Populations', 'Export'] +
               (['SQL'] if ALLOW_SQL else []))


# --- field map ------------------------------------------------------------------------------
with tabs[0]:
    c1, c2 = st.columns([3, 1])
    color_by = c1.selectbox('Color fields by', ['Star density (stars/deg²)'] +
                            [f'Mean {k}' for k in QK], key='mapcolor')
    logc = c2.checkbox('Log color scale', value=True, disabled=not color_by.startswith('Star'))
    cexpr = ''
    if color_by.startswith('Mean '):
        cexpr = f', sum(scale_factor * {Q[color_by[5:]][0]}) / sum(scale_factor) AS cval'
    agg = run(f'SELECT field, count(*) AS nrows_sel, sum(scale_factor) AS nreal_sel {cexpr} '
              f'FROM {FROM} WHERE {WHERE} GROUP BY field')
    mf = fields.merge(agg, on='field', how='left')
    mf['selected'] = mf.field.isin(sel_f.field)
    mf['density'] = mf.nreal_sel / mf.area
    if 'cval' not in mf:
        mf['cval'] = np.log10(mf.density) if logc else mf.density
    has = mf.selected & mf.nrows_sel.notna()
    vmin, vmax = (np.nanpercentile(mf.cval[has], [1, 99]) if has.any() else (0, 1))
    if vmin == vmax:
        vmax = vmin + 1e-6

    fig = go.Figure()
    t = np.linspace(0, 2 * np.pi, 49)
    for _, r in mf.iterrows():
        x = r.field_l + r.radius * np.cos(t) / np.cos(np.radians(r.field_b))
        y = r.field_b + r.radius * np.sin(t)
        if r.selected and pd.notna(r.cval):
            frac = float(np.clip((r.cval - vmin) / (vmax - vmin), 0, 1))
            fill = sample_colorscale(SEQ_SCALE, frac)[0]
            fig.add_trace(go.Scatter(x=x, y=y, fill='toself', fillcolor=fill, mode='lines',
                                     line=dict(color='rgba(255,255,255,0.9)', width=1),
                                     hoverinfo='skip', showlegend=False))
        else:
            fig.add_trace(go.Scatter(x=x, y=y, mode='lines', hoverinfo='skip', showlegend=False,
                                     line=dict(color='#c2c2c2', width=1,
                                               dash='solid' if r.selected else 'dot')))
    ctitle = ('log₁₀ stars/deg²' if logc else 'stars/deg²') if not cexpr else color_by[5:]
    hover = mf.apply(lambda r: (f"<b>{r.short}</b><br>center l={r.field_l:.2f}, "
                                f"b={r.field_b:.2f}, r={r.radius}°<br>"
                                f"scale factor {r.scale_factor:.0f}<br>" +
                                (f"density {r.density:,.1f} /deg²<br>"
                                 f"real stars {r.nreal_sel:,.0f} (model {r.nrows_sel:,.0f})" +
                                 (f"<br>{ctitle} = {r.cval:.3g}" if cexpr else '')
                                 if r.selected and pd.notna(r.nrows_sel) else
                                 ('no stars pass cuts' if r.selected else 'not selected'))),
                     axis=1)
    fig.add_trace(go.Scatter(
        x=mf.field_l, y=mf.field_b, mode='markers', customdata=mf[['field']].values,
        hovertext=hover, hoverinfo='text', showlegend=False,
        marker=dict(size=12, color=mf.cval.where(has), colorscale=SEQ_SCALE, cmin=vmin,
                    cmax=vmax, opacity=0, showscale=True,
                    colorbar=dict(title=dict(text=ctitle, side='right'), thickness=12))))
    fig.update_layout(height=300, margin=dict(l=10, r=10, t=10, b=10), dragmode='select',
                      xaxis=dict(title='l (deg)', range=[62.5, -62.5], zeroline=False,
                                 constrain='domain'),
                      yaxis=dict(title='b (deg)', range=[-8.5, 8.5], scaleanchor='x',
                                 scaleratio=1, zeroline=False, constrain='domain'))
    st.plotly_chart(fig, key='fieldmap', on_select=on_map_select,
                    selection_mode=('box', 'lasso'), width='stretch')
    st.caption('Gray outlines: fields outside the selection (dotted) or with no stars passing the '
               'cuts. Box- or lasso-select fields to restrict the selection to them; clear it in '
               'the sidebar field picker.')
    tbl = mf[mf.selected][['short', 'field_l', 'field_b', 'radius', 'area', 'scale_factor',
                           'nrows_sel', 'nreal_sel', 'density']].rename(columns={
        'short': 'field', 'nrows_sel': 'model stars', 'nreal_sel': 'real stars',
        'density': 'stars/deg²'}).fillna(0)
    st.dataframe(tbl, hide_index=True, width='stretch', height=260,
                 column_config={k: st.column_config.NumberColumn(format='%.2f')
                                for k in ['field_l', 'field_b', 'area']} |
                 {'stars/deg²': st.column_config.NumberColumn(format='%.1f'),
                  'real stars': st.column_config.NumberColumn(format='%d')})
    st.download_button('Download field table (CSV)', tbl.to_csv(index=False),
                       'synthpop_fields_selection.csv', 'text/csv')


# --- diagrams --------------------------------------------------------------------------------
def auto_range(xe, ye):
    r = run(f'SELECT approx_quantile({xe}, [0.0005, 0.9995]) AS qx, '
            f'approx_quantile({ye}, [0.0005, 0.9995]) AS qy FROM {FROM} WHERE {WHERE}').iloc[0]

    def pad(q):
        d = 0.02 * (q[1] - q[0])
        return [q[0] - d, q[1] + d]
    return pad(list(r.qx)), pad(list(r.qy))


def density_plot(key, xdef, ydef):
    c1, c2, c3 = st.columns(3)
    xl = c1.selectbox('x', QK, QK.index(xdef), key=key + 'x')
    yl = c2.selectbox('y', QK, QK.index(ydef), key=key + 'y')
    cl = c3.selectbox('Color', ['Star count'] + [f'Mean {k}' for k in QK], key=key + 'c')
    with st.expander('Plot options'):
        c1, c2 = st.columns(2)
        nb = c1.slider('Bins', 20, 250, 120, 10, key=key + 'nb')
        logc = c2.checkbox('Log color', True, key=key + 'log', disabled=cl != 'Star count')
        rng = st.text_input('Ranges: xmin, xmax, ymin, ymax (blank = auto)', key=key + 'rng')
    xe, ye = Q[xl][0], Q[yl][0]
    try:
        (x0, x1), (y0, y1) = auto_range(xe, ye)
        if rng.strip():
            x0, x1, y0, y1 = [float(v) for v in rng.split(',')]
    except (ValueError, TypeError):
        st.warning('Could not determine ranges; enter them as four comma-separated numbers.')
        return
    if not (x1 > x0 and y1 > y0):
        st.warning('Empty range.')
        return
    dx, dy = (x1 - x0) / nb, (y1 - y0) / nb
    ce = f', sum(scale_factor * {Q[cl[5:]][0]}) AS sc' if cl != 'Star count' else ''
    b = run(f'SELECT least(floor(({xe} - {x0}) / {dx}), {nb - 1})::INT AS ix, '
            f'least(floor(({ye} - {y0}) / {dy}), {nb - 1})::INT AS iy, '
            f'count(*) AS n, sum(scale_factor) AS w {ce} FROM {FROM} WHERE {WHERE} '
            f'AND {xe} BETWEEN {x0} AND {x1} AND {ye} BETWEEN {y0} AND {y1} GROUP BY ALL')
    z = np.full((nb, nb), np.nan)
    if cl == 'Star count':
        v = np.log10(b.w) if logc else b.w
        ztitle = 'log₁₀ real stars' if logc else 'real stars'
    else:
        v = np.where(b.n >= 3, b.sc / b.w, np.nan)  # need ≥3 model stars for a mean
        ztitle = cl[5:]
    z[b.iy, b.ix] = v
    xs, ys = x0 + dx * (np.arange(nb) + 0.5), y0 + dy * (np.arange(nb) + 0.5)
    fig = go.Figure(go.Heatmap(x=xs, y=ys, z=z, colorscale=SEQ_SCALE, hoverongaps=False,
                               colorbar=dict(title=dict(text=ztitle, side='right'), thickness=12),
                               hovertemplate=f'{xl} %{{x:.3g}}<br>{yl} %{{y:.3g}}<br>'
                                             f'{ztitle} %{{z:.3g}}<extra></extra>'))
    fig.update_layout(height=520, margin=dict(l=10, r=10, t=10, b=10),
                      xaxis=dict(title=xl, autorange='reversed' if Q[xl][1] else True),
                      yaxis=dict(title=yl, autorange='reversed' if Q[yl][1] else True))
    st.plotly_chart(fig, width='stretch', key=key + 'fig')


with tabs[1]:
    st.caption('2D histograms of all stars passing the cuts, weighted to real-star counts.')
    left, right = st.columns(2)
    with left:
        density_plot('d1', 'J − Ks', 'H')
    with right:
        density_plot('d2', 'Teff (K)', 'log g')


# --- histograms ------------------------------------------------------------------------------
with tabs[2]:
    c1, c2, c3, c4 = st.columns(4)
    hl = c1.selectbox('Quantity', QK, QK.index('H'), key='hq')
    nb = c2.slider('Bins', 10, 200, 60, 5, key='hnb')
    norm = c3.radio('y axis', ['Stars per deg²', 'Real stars'], key='hnorm')
    cum = c4.checkbox('Cumulative', key='hcum',
                      help='Running total from the left, e.g. stars per deg² brighter than H.')
    he = Q[hl][0]
    (x0, x1), _ = auto_range(he, he)
    if x1 <= x0:
        x1 = x0 + 1
    dx = (x1 - x0) / nb
    h = run(f'SELECT least(floor(({he} - {x0}) / {dx}), {nb - 1})::INT AS ib, {GROUP_SQL} AS g, '
            f'sum(scale_factor) AS w FROM {FROM} WHERE {WHERE} AND {he} BETWEEN {x0} AND {x1} '
            f'GROUP BY ALL')
    grid = np.zeros((len(GROUPS), nb))
    grid[h.g, h.ib] = h.w
    if norm == 'Stars per deg²':
        grid /= AREA
    if cum:
        grid = np.cumsum(grid, axis=1)
    xs = x0 + dx * (np.arange(nb) + 0.5)
    fig = go.Figure()
    for gi, gname in enumerate(GROUPS):
        if grid[gi].any():
            fig.add_trace(go.Bar(x=xs, y=grid[gi], name=gname, width=dx,
                                 marker=dict(color=GROUP_COLORS[gi], line=dict(width=0.5,
                                             color='rgba(255,255,255,0.9)')),
                                 hovertemplate=f'{gname}<br>{hl} %{{x:.3g}}<br>'
                                               f'%{{y:,.4g}}<extra></extra>'))
    fig.update_layout(barmode='stack', bargap=0, height=460,
                      margin=dict(l=10, r=10, t=10, b=10),
                      legend=dict(orientation='h', y=1.02, yanchor='bottom', x=0),
                      xaxis=dict(title=hl), yaxis=dict(title=norm + (' (cumulative)' if cum else '')))
    st.plotly_chart(fig, width='stretch', key='histfig')
    st.caption(f'Selected area {AREA:,.1f} deg². Bars are stacked by population group.')


# --- populations ----------------------------------------------------------------------------
with tabs[3]:
    p = run(f'SELECT pop, count(*) AS model_stars, sum(scale_factor) AS real_stars, '
            f'sum(scale_factor * h) / sum(scale_factor) AS mean_h, '
            f'sum(scale_factor * a_ks) / sum(scale_factor) AS mean_aks, '
            f'sum(scale_factor * dist) / sum(scale_factor) AS mean_dist, '
            f'sum(scale_factor * feh) / sum(scale_factor) AS mean_feh, '
            f'sum(scale_factor * age) / sum(scale_factor) AS mean_age '
            f'FROM {FROM} WHERE {WHERE} GROUP BY pop ORDER BY pop')
    p.insert(1, 'population', p['pop'].map(lambda i: POPS[i][1]))
    p.insert(2, 'description', p['pop'].map(lambda i: POPS[i][2]))
    p.insert(5, 'per_deg2', p.real_stars / AREA)
    p.insert(6, 'fraction', p.real_stars / p.real_stars.sum())
    left, right = st.columns([3, 2])
    left.dataframe(p.drop(columns='pop'), hide_index=True, width='stretch',
                   column_config={
                       'real_stars': st.column_config.NumberColumn('real stars', format='%d'),
                       'model_stars': st.column_config.NumberColumn('model stars', format='%d'),
                       'per_deg2': st.column_config.NumberColumn('stars/deg²', format='%.2f'),
                       'fraction': st.column_config.ProgressColumn('fraction', format='%.3f',
                                                                   min_value=0, max_value=1),
                       'mean_h': st.column_config.NumberColumn('⟨H⟩', format='%.2f'),
                       'mean_aks': st.column_config.NumberColumn('⟨A_Ks⟩', format='%.2f'),
                       'mean_dist': st.column_config.NumberColumn('⟨dist⟩ kpc', format='%.2f'),
                       'mean_feh': st.column_config.NumberColumn('⟨[Fe/H]⟩', format='%.2f'),
                       'mean_age': st.column_config.NumberColumn('⟨age⟩ Gyr', format='%.2f')})
    left.caption('Means are weighted by scale factor (i.e. over real stars).')
    fig = go.Figure(go.Bar(y=p.description, x=p.per_deg2, orientation='h',
                           marker=dict(color=SEQ[7]),
                           hovertemplate='%{y}<br>%{x:,.3g} stars/deg²<extra></extra>'))
    fig.update_layout(height=420, margin=dict(l=10, r=10, t=30, b=10),
                      title=dict(text='Stars per deg² by population', font=dict(size=14)),
                      yaxis=dict(autorange='reversed'), xaxis=dict(title='stars/deg²'))
    right.plotly_chart(fig, width='stretch', key='popfig')


# --- export ----------------------------------------------------------------------------------
def selection_sql():
    """Self-contained DuckDB SQL reproducing the current selection."""
    if pick:
        fcond = f"field IN ({', '.join(sql_str(x) for x in sel_f.field)})"
    elif len(sel_f) == len(fields):
        fcond = None
    else:
        fcond = (f"field IN (SELECT field FROM read_csv('{DATA}/fields.csv') "
                 f'WHERE field_l BETWEEN {lr[0]} AND {lr[1]} AND field_b BETWEEN {br[0]} AND {br[1]})')
    w = ' AND '.join(c for c in [fcond, WHERE if WHERE != 'TRUE' else None] if c) or 'TRUE'
    return f"SELECT *\nFROM read_parquet('{DATA}/stars/*.parquet')\nWHERE {w}"


with tabs[4]:
    st.subheader('Download the selected stars')
    cols = st.multiselect('Columns', RAW_COLUMNS, default=DEFAULT_EXPORT)
    c1, c2 = st.columns([1, 3])
    ffmt = c1.radio('Format', ['CSV', 'Parquet'], horizontal=True)
    c2.caption(f'{nrows:,} model stars pass the cuts; downloads are limited to '
               f'{EXPORT_LIMIT:,} rows (use the SQL below for more).')
    if st.button('Prepare file', disabled=not cols):
        df = connection().cursor().execute(
            f"SELECT {', '.join(cols)} FROM {FROM} WHERE {WHERE} LIMIT {EXPORT_LIMIT}").df()
        if ffmt == 'CSV':
            data, mime, ext = df.to_csv(index=False).encode(), 'text/csv', 'csv'
        else:
            buf = io.BytesIO()
            df.to_parquet(buf, index=False)
            data, mime, ext = buf.getvalue(), 'application/octet-stream', 'parquet'
        st.download_button(f'Download {len(df):,} rows ({len(data) / 1e6:.1f} MB)', data,
                           f'synthpop_selection.{ext}', mime)
    st.subheader('Use this selection in Python')
    tail = ('# weights: each row = scale_factor real stars; '
            'density in a field = sum(weight)')
    if DATA.startswith(('http://', 'https://')):
        # HTTP has no directory listing, so name the selected fields' files explicitly
        st.caption('Runs in DuckDB straight from the web server; the login is read from your '
                   f'~/.netrc entry for {urlparse(DATA).hostname}.')
        flist = ',\n    '.join(sql_str(f) for f in sel_f.field)
        st.code(
            'import base64, netrc, duckdb\n\n'
            f'BASE = {DATA!r}\n'
            f'user, _, pw = netrc.netrc().authenticators({urlparse(DATA).hostname!r})\n'
            'tok = base64.b64encode(f"{user}:{pw}".encode()).decode()\n'
            'con = duckdb.connect()\n'
            'con.sql("INSTALL httpfs; LOAD httpfs")\n'
            'con.sql(f"CREATE SECRET sas (TYPE http, EXTRA_HTTP_HEADERS '
            "MAP {{'Authorization': 'Basic {tok}'}})\")\n\n"
            f'fields = [\n    {flist}]\n'
            "files = [f'{BASE}/stars/{f}.parquet' for f in fields]\n"
            'sql = f"""\nSELECT *\nFROM read_parquet({files})\nWHERE '
            + WHERE.replace('{', '{{').replace('}', '}}') + '\n"""\n'
            'df = con.sql(sql).df()   # pandas DataFrame\n' + tail, language='python')
    else:
        st.caption('The SQL runs in DuckDB against the Parquet files (local path shown).')
        st.code('import duckdb\n\nsql = """\n' + selection_sql() + '\n"""\n'
                'df = duckdb.sql(sql).df()   # pandas DataFrame\n' + tail, language='python')


# --- SQL ---------------------------------------------------------------------------------------
if ALLOW_SQL:
    with tabs[5]:
        st.caption('DuckDB SQL. Tables: `stars` (all fields) and `fields` (one row per field). '
                   '`{sel}` is replaced by the current sidebar selection. '
                   'Results show at most 10,000 rows.')
        default_sql = ('-- stars per deg² of H<12 giants, per field\n'
                       'SELECT s.field, f.field_l, f.field_b, sum(s.scale_factor) / any_value(f.area) '
                       'AS n_per_deg2\nFROM stars s JOIN fields f USING (field)\n'
                       'WHERE s.h < 12 AND s.logg < 3.5\nGROUP BY s.field, f.field_l, f.field_b\n'
                       'ORDER BY n_per_deg2 DESC')
        sql = st.text_area('Query', default_sql, height=180)
        if st.button('Run query'):
            q = sql.replace('{sel}', f'(SELECT * FROM {FROM} WHERE {WHERE})')
            try:
                res = connection().cursor().execute(q).df()
                st.write(f'{len(res):,} rows')
                st.dataframe(res.head(10_000), width='stretch')
                st.download_button('Download result (CSV)', res.to_csv(index=False),
                                   'synthpop_query.csv', 'text/csv')
            except duckdb.Error as e:
                st.error(str(e))
