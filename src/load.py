"""Load cached CDC WONDER responses into tidy tables.

All tables have one row per displayed cell. By default WONDER omits
suppressed cells (counts 1 to 9) and zero cells from its output, so an absent
cell is either zero or a suppressed count. The brain stem and 2021 to 2024
race by place requests set the show-zeros and show-suppressed options; in
those tables zero cells are shown as 0 and suppressed cells as 'Suppressed'.
"""
from pathlib import Path

import pandas as pd

from wonder_parse import parse_api, parse_form

ROOT = Path(__file__).resolve().parents[1]
RAW_API = ROOT / 'data' / 'raw' / 'api'
RAW_FORM = ROOT / 'data' / 'raw' / 'form'

STATUS = ['Yes', 'No', 'Unknown']

PERIODS = {
    '2003-2008': range(2003, 2009),
    '2009-2014': range(2009, 2015),
    '2015-2020': range(2015, 2021),
    '2021-2024': range(2021, 2025),
}

AGE6 = {
    '< 1 year': '<15', '1-4 years': '<15', '5-14 years': '<15',
    '15-24 years': '15-24', '25-34 years': '25-44', '35-44 years': '25-44',
    '45-54 years': '45-64', '55-64 years': '45-64',
    '65-74 years': '65-74',
    '75-84 years': '75+', '85+ years': '75+',
}
AGES6 = ['<15', '15-24', '25-44', '45-64', '65-74', '75+']
AGE10 = list(AGE6)

AGE4 = {
    '< 1 year': '0-44', '1-4 years': '0-44', '5-14 years': '0-44',
    '15-24 years': '0-44', '25-34 years': '0-44', '35-44 years': '0-44',
    '45-54 years': '45-64', '55-64 years': '45-64',
    '65-74 years': '65-74',
    '75-84 years': '75+', '85+ years': '75+',
}

POD_LABEL = {
    'Medical Facility - Inpatient': 'Hospital inpatient',
    'Medical Facility - Outpatient or ER': 'Hospital outpatient or emergency department',
    'Medical Facility - Dead on Arrival': 'Dead on arrival',
    "Decedent's home": 'Home',
    'Hospice facility': 'Hospice facility',
    'Nursing home/long term care': 'Nursing home or long-term care',
    'Other': 'Other',
    'Place of death unknown': 'Unknown',
}


def period_of(year):
    for p, yrs in PERIODS.items():
        if int(year) in yrs:
            return p
    return None


def _api(name, cols):
    cells, totals = parse_api(RAW_API / name, cols)
    return cells, totals


def annual():
    """C71 deaths by year and autopsy status, 1999-2024 (D77 to 2020, D157 2021-2024)."""
    a, ta = _api('resp_aut_year.xml', ['year', 'aut'])
    b, tb = _api('resp_aut_year157.xml', ['year', 'aut'])
    cells = pd.concat([a.assign(file='D77'), b.assign(file='D157')])
    cells['year'] = cells.year.astype(int)
    wide = cells.pivot(index='year', columns='aut', values='deaths').reindex(columns=STATUS).fillna(0).astype(int)
    totals = pd.concat([ta, tb])
    totals = totals[totals.depth == 1].assign(year=lambda d: d.year.astype(int)).set_index('year').deaths
    return wide, totals


def place_by_year():
    a, _ = _api('resp_aut_pod_yr.xml', ['year', 'pod', 'aut'])
    b, _ = _api('resp_aut_pod_yr157.xml', ['year', 'pod', 'aut'])
    d = pd.concat([a, b])
    d['year'] = d.year.astype(int)
    d = d[d.year >= 2003]
    return d[['year', 'pod', 'aut', 'deaths']]


def place_pooled_2003_2020():
    d, t = _api('resp_aut_pod.xml', ['pod', 'aut'])
    return d[['pod', 'aut', 'deaths']], t


def age_by_year():
    a, _ = _api('resp_aut_age_yr.xml', ['year', 'age', 'aut'])
    b, _ = _api('resp_aut_age_yr157.xml', ['year', 'age', 'aut'])
    d = pd.concat([a, b])
    d['year'] = d.year.astype(int)
    d = d[d.year >= 2003]
    return d[['year', 'age', 'aut', 'deaths']]


def sex_race():
    a, ta = _api('resp_aut_sexrace.xml', ['sex', 'race', 'aut'])
    b, tb = _api('resp_aut_sexrace157.xml', ['sex', 'race', 'aut'])
    return (a[['sex', 'race', 'aut', 'deaths']], ta,
            b[['sex', 'race', 'aut', 'deaths']], tb)


def urbanisation():
    d = parse_form(RAW_FORM / 'w_aut_urb.out', ['urb', 'aut'])
    total = d[(d.aut == 'Total') & (d.urb == d.urb.iloc[-1])].deaths.iloc[-1]
    d = d[d.aut.isin(STATUS)]
    return d[['urb', 'aut', 'deaths']], int(total)


def pooled(name, cols):
    """Pooled-period table (one response) as displayed cells.

    Returns (cells, totals). Cells shown as 'Suppressed' (requests with the
    show-suppressed option) have deaths = NaN and suppressed = True; absent
    cells are simply missing.
    """
    d, t = _api(name, cols)
    d['suppressed'] = d.raw.astype(str).str.strip().eq('Suppressed')
    return d, t


def place_pooled(period):
    return pooled('resp_aut_pod_pooled_%s.xml' % period.replace('-', '_'), ['pod', 'aut'])


def age_pooled(period):
    return pooled('resp_aut_age_pooled_%s.xml' % period.replace('-', '_'), ['age', 'aut'])


def c717_age_pooled(period):
    return pooled('resp_aut_c717_age_pooled_%s.xml' % period.replace('-', '_'), ['age', 'aut'])


def race_place(name):
    return pooled(name, ['race', 'pod', 'aut'])


def causes(name):
    d, _ = _api(name, ['cause', 'aut'])
    return d[['cause', 'level', 'aut', 'deaths']]
