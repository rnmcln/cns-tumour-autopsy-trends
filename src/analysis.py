"""Autopsy after death from malignant brain tumour, United States, 2003-2024.

Reads cached CDC WONDER responses from data/raw and writes every reported
quantity to outputs/results.json and outputs/tables/*.csv.

Usage: python3 src/analysis.py [--quick]
  --quick reduces bootstrap replicates (for testing only).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import load
from load import AGE6, AGE10, AGES6, PERIODS, POD_LABEL, STATUS, period_of  # noqa: F401
from stats import (direct_standardised, kitagawa, kitagawa_bootstrap, loglinear_trend,
                   loglinear_trend_hac, ratio_from_se, ratio_of_ratios, rr, segmented_trend, wilson)

QUICK = '--quick' in sys.argv
B_DECOMP = 200 if QUICK else 2000
B_JOIN = 99 if QUICK else 999
SUPP_MAX = 9           # largest count WONDER suppresses
SUPP_MID = 5           # midpoint of 1-9
OUT = load.ROOT / 'outputs'
TAB = OUT / 'tables'
TAB.mkdir(parents=True, exist_ok=True)
FIRST, LAST = '2003-2008', '2021-2024'

R = {}


def pct(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else 100 * float(x)


def wil(y, n):
    p, lo, hi = wilson(y, n)
    return dict(y=int(y), n=int(n), pct=pct(p), lo=pct(lo), hi=pct(hi))


# ---------------------------------------------------------------- annual series
ann, ann_tot = load.annual()
R['pre2003'] = dict(
    years=[1999, 2002],
    deaths=int(ann.loc[1999:2002].sum().sum()),
    yes=int(ann.loc[1999:2002, 'Yes'].sum()),
    no=int(ann.loc[1999:2002, 'No'].sum()),
    unknown=int(ann.loc[1999:2002, 'Unknown'].sum()))
A = ann.loc[2003:2024].copy()
A['known'] = A.Yes + A.No
A['total'] = A.Yes + A.No + A.Unknown
rows = []
for yr, r in A.iterrows():
    p = wilson(r.Yes, r.known)
    q = wilson(r.Yes, r.total)
    rows.append(dict(year=yr, yes=r.Yes, no=r.No, unknown=r.Unknown, total=r.total,
                     pct_primary=pct(p[0]), lo=pct(p[1]), hi=pct(p[2]),
                     pct_unknown_as_no=pct(q[0]), lo_u=pct(q[1]), hi_u=pct(q[2]),
                     unknown_share=100 * r.Unknown / r.total,
                     upper_if_unknown_yes=100 * (r.Yes + r.Unknown) / r.total))
annual_df = pd.DataFrame(rows)

R['annual'] = dict(
    first=annual_df.iloc[0].to_dict(), last=annual_df.iloc[-1].to_dict(),
    autopsies_min=int(A.Yes.min()), autopsies_max=int(A.Yes.max()),
    autopsies_total=int(A.Yes.sum()), deaths_total=int(A.total.sum()),
    known_total=int(A.known.sum()), unknown_total=int(A.Unknown.sum()),
    autopsies_mean_2021_2024=float(A.loc[2021:2024, 'Yes'].mean()),
    unknown_mean_2021_2024=float(A.loc[2021:2024, 'Unknown'].mean()),
    unknown_share_min=float(annual_df.unknown_share.min()),
    unknown_share_max=float(annual_df.unknown_share.max()),
    unknown_share_2016_2024_range=[float(annual_df[annual_df.year >= 2016].unknown_share.min()),
                                   float(annual_df[annual_df.year >= 2016].unknown_share.max())])

# ---------------------------------------------------------------- periods
prow = []
for per, yrs in PERIODS.items():
    s = A.loc[list(yrs)].sum()
    prow.append(dict(period=per, yes=int(s.Yes), no=int(s.No), unknown=int(s.Unknown),
                     known=int(s.known), total=int(s.total),
                     **{k + '_primary': v for k, v in wil(s.Yes, s.known).items() if k in ('pct', 'lo', 'hi')},
                     **{k + '_unk_no': v for k, v in wil(s.Yes, s.total).items() if k in ('pct', 'lo', 'hi')},
                     unknown_share=100 * s.Unknown / s.total))
period_df = pd.DataFrame(prow)
R['periods'] = {r['period']: r for r in prow}
f, l = A.loc[list(PERIODS[FIRST])].sum(), A.loc[list(PERIODS[LAST])].sum()
r1 = rr(f.Yes, f.known, l.Yes, l.known)
r2 = rr(f.Yes, f.total, l.Yes, l.total)
R['period_change'] = dict(
    primary=dict(rr=r1[0], lo=r1[1], hi=r1[2], rel_decline_pct=100 * (1 - r1[0]),
                 rel_decline_lo=100 * (1 - r1[2]), rel_decline_hi=100 * (1 - r1[1]),
                 abs_change_pp=100 * (l.Yes / l.known - f.Yes / f.known)),
    unknown_as_no=dict(rr=r2[0], lo=r2[1], hi=r2[2], rel_decline_pct=100 * (1 - r2[0]),
                       rel_decline_lo=100 * (1 - r2[2]), rel_decline_hi=100 * (1 - r2[1]),
                       abs_change_pp=100 * (l.Yes / l.total - f.Yes / f.total)))

# ---------------------------------------------------------------- trend models
yrs = A.index.values
R['trend'] = dict(
    primary_linear=loglinear_trend(yrs, A.Yes.values, A.known.values),
    unknown_as_no_linear=loglinear_trend(yrs, A.Yes.values, A.total.values),
    primary_joinpoint=segmented_trend(yrs, A.Yes.values, A.known.values, n_boot=B_JOIN),
    unknown_as_no_joinpoint=segmented_trend(yrs, A.Yes.values, A.total.values, n_boot=B_JOIN))

# ---------------------------------------------------------------- sensitivity of the headline contrast
# 2005-2008 baseline: 2003 and 2004 had the highest unknown shares, when not
# every state reported the item.
b5 = A.loc[2005:2008].sum()
x1 = rr(b5.Yes, b5.known, l.Yes, l.known)
x2 = rr(b5.Yes, b5.total, l.Yes, l.total)
R['baseline_2005'] = dict(
    pct_primary=pct(b5.Yes / b5.known), pct_unk_no=pct(b5.Yes / b5.total),
    unknown_share=100 * b5.Unknown / b5.total,
    primary=dict(rr=x1[0], lo=x1[1], hi=x1[2], rel_decline_pct=100 * (1 - x1[0]),
                 rel_decline_lo=100 * (1 - x1[2]), rel_decline_hi=100 * (1 - x1[1])),
    unknown_as_no=dict(rr=x2[0], lo=x2[1], hi=x2[2], rel_decline_pct=100 * (1 - x2[0]),
                       rel_decline_lo=100 * (1 - x2[2]), rel_decline_hi=100 * (1 - x2[1])))
R['trend']['primary_linear_hac'] = loglinear_trend_hac(yrs, A.Yes.values, A.known.values)
# unknown share described by its steps (a log-linear slope summarises a step function poorly)
us = annual_df.set_index('year').unknown_share
R['unknown_share_steps'] = {
    '2003': float(us[2003]), '2004': float(us[2004]),
    '2005-2011': [float(us.loc[2005:2011].min()), float(us.loc[2005:2011].max())],
    '2012-2015': [float(us.loc[2012:2015].min()), float(us.loc[2012:2015].max())],
    '2016-2024': [float(us.loc[2016:2024].min()), float(us.loc[2016:2024].max())]}

# ---------------------------------------------------------------- place of death (pooled period tables)
# Six categories: dead on arrival is
# merged with outpatient/emergency department; place of death unknown is
# excluded from place-specific analyses.
SET6 = {
    'Medical Facility - Inpatient': 'Hospital inpatient',
    'Medical Facility - Outpatient or ER': 'Outpatient, emergency department or dead on arrival',
    'Medical Facility - Dead on Arrival': 'Outpatient, emergency department or dead on arrival',
    "Decedent's home": 'Home',
    'Hospice facility': 'Hospice facility',
    'Nursing home/long term care': 'Nursing home or long-term care',
    'Other': 'Other',
}
SETTINGS = ['Hospital inpatient', 'Outpatient, emergency department or dead on arrival', 'Home',
            'Hospice facility', 'Nursing home or long-term care', 'Other']
pods = list(POD_LABEL)


def pooled_wide(cells, var, mapper, order):
    """Map, sum displayed cells; count absent or suppressed Yes cells per category."""
    full = pd.MultiIndex.from_product([sorted(cells[var].unique()), STATUS], names=[var, 'aut'])
    s = cells.set_index([var, 'aut']).deaths.reindex(full)
    miss = s.isna()
    s = s.fillna(0).reset_index()
    s['cat'] = s[var].map(mapper)
    m = miss.reset_index(name='m')
    m['cat'] = m[var].map(mapper)
    w = s.dropna(subset=['cat']).groupby(['cat', 'aut']).deaths.sum().unstack('aut').reindex(index=order, columns=STATUS).fillna(0)
    nab = m[(m.aut == 'Yes')].dropna(subset=['cat']).groupby('cat').m.sum().reindex(order).fillna(0).astype(int)
    return w, nab


PP, PP_ABS, place_unknown = {}, {}, {}
pod_rows = []
for per in PERIODS:
    c, _ = load.place_pooled(per)
    w, nab = pooled_wide(c, 'pod', SET6, SETTINGS)
    PP[per], PP_ABS[per] = w, nab
    place_unknown[per] = int(c[c.pod == 'Place of death unknown'].deaths.fillna(0).sum())
    known_tot = (w.Yes + w.No).sum()
    all_tot = w.sum(axis=1).sum()
    for s_ in SETTINGS:
        y, n_ = w.loc[s_, 'Yes'], w.loc[s_, 'Yes'] + w.loc[s_, 'No']
        p, lo, hi = wilson(y, n_)
        na = int(nab[s_])
        pod_rows.append(dict(period=per, setting=s_, known=int(n_), total=int(w.loc[s_].sum()), yes=int(y),
                             share_known_pct=100 * n_ / known_tot, share_all_pct=100 * w.loc[s_].sum() / all_tot,
                             pct=pct(p), lo=pct(lo), hi=pct(hi), absent_yes_cells=na,
                             pct_upper=pct((y + SUPP_MAX * na) / (n_ + SUPP_MAX * na)),
                             unknown_share_pct=100 * w.loc[s_, 'Unknown'] / w.loc[s_].sum()))
pod_df = pd.DataFrame(pod_rows)
R['place_unknown_excluded'] = place_unknown
R['place_absent_yes'] = {per: {k: int(v) for k, v in PP_ABS[per].items() if v} for per in PERIODS}
R['place'] = {}
for s_ in SETTINGS:
    a_ = pod_df[(pod_df.period == FIRST) & (pod_df.setting == s_)].iloc[0]
    b_ = pod_df[(pod_df.period == LAST) & (pod_df.setting == s_)].iloc[0]
    x = rr(a_.yes, a_.known, b_.yes, b_.known)
    R['place'][s_] = dict(pct_first=a_.pct, pct_last=b_.pct, share_first=a_.share_known_pct,
                          share_last=b_.share_known_pct, yes_last=int(b_.yes),
                          yes_last_per_year=b_.yes / 4, rr=x[0], lo=x[1], hi=x[2],
                          rel_decline_pct=100 * (1 - x[0]))

# ---------------------------------------------------------------- decomposition (place)


def fmt_boot(bs):
    return {kk: ([pct(x) for x in vv] if isinstance(vv, tuple) else vv) for kk, vv in bs.items()}


def kit_record(n1, y1, n2, y2, boot=True):
    k = kitagawa(n1, y1, n2, y2)
    out = dict(P1_pct=pct(k['P1']), P2_pct=pct(k['P2']), total_pp=pct(k['total']),
               composition_pp=pct(k['composition']), within_pp=pct(k['within']),
               share_composition_pct=pct(k['share_composition']),
               share_within_pct=pct(1 - k['share_composition']),
               by_stratum_composition_pp=[pct(c) for c in k['by_stratum_comp']],
               by_stratum_within_pp=[pct(c) for c in k['by_stratum_within']])
    if boot:
        out['bootstrap'] = fmt_boot(kitagawa_bootstrap(n1, y1, n2, y2, B=B_DECOMP))
    return out


def nyk(w, denom='known'):
    n_ = (w.Yes + w.No) if denom == 'known' else w.sum(axis=1)
    return n_.values, w.Yes.values


D = {}
n1, y1 = nyk(PP[FIRST])
n2, y2 = nyk(PP[LAST])
D['primary'] = kit_record(n1, y1, n2, y2)
D['primary']['by_setting_composition_pp'] = dict(zip(SETTINGS, D['primary'].pop('by_stratum_composition_pp')))
D['primary']['by_setting_within_pp'] = dict(zip(SETTINGS, D['primary'].pop('by_stratum_within_pp')))
D['primary']['headline_total_pp'] = R['period_change']['primary']['abs_change_pp']
# all records as denominator (unknown status counted as not autopsied)
n1a, y1a = nyk(PP[FIRST], 'all')
n2a, y2a = nyk(PP[LAST], 'all')
D['all_records'] = kit_record(n1a, y1a, n2a, y2a)
# unknown status assigned within place of death (MAR): shares of all records,
# known-status proportions in each place
w1, w2 = n1a / n1a.sum(), n2a / n2a.sum()
p1_, p2_ = y1 / n1, y2 / n2
comp = float(np.sum((w2 - w1) * (p1_ + p2_) / 2))
within = float(np.sum((w1 + w2) / 2 * (p2_ - p1_)))
D['mar_within_place'] = dict(P1_pct=pct(np.sum(w1 * p1_)), P2_pct=pct(np.sum(w2 * p2_)),
                             total_pp=pct(comp + within), composition_pp=pct(comp), within_pp=pct(within),
                             share_composition_pct=100 * comp / (comp + within))
# chained across adjacent periods
pers = list(PERIODS)
cc = dict(composition=0.0, within=0.0)
for a_, b_ in zip(pers[:-1], pers[1:]):
    na_, ya_ = nyk(PP[a_])
    nb_, yb_ = nyk(PP[b_])
    k = kitagawa(na_, ya_, nb_, yb_)
    cc['composition'] += k['composition']
    cc['within'] += k['within']
D['chained'] = dict(composition_pp=pct(cc['composition']), within_pp=pct(cc['within']),
                    share_composition_pct=100 * cc['composition'] / (cc['composition'] + cc['within']))
R['decomposition_place'] = D
# MAR period proportions (unknown status assigned the known-status proportion of its place of death)
R['mar'] = {}
for per in PERIODS:
    w = PP[per]
    kn = w.Yes + w.No
    R['mar'][per] = dict(pct=pct(float((w.sum(axis=1) * w.Yes / kn).sum() / w.sum(axis=1).sum())))
R['mar']['rel_decline_pct'] = 100 * (1 - R['mar'][LAST]['pct'] / R['mar'][FIRST]['pct'])
R['unknown_by_setting'] = {per: {r.setting: r.unknown_share_pct for r in pod_df[pod_df.period == per].itertuples()}
                           for per in PERIODS}

# ---------------------------------------------------------------- validation of the earlier bounds
# Before the pooled tables were available, period- and place-specific
# proportions were bounded from the year-by-place tables by setting absent
# autopsy cells to 0 and 9. Compare those bounds with the pooled values, using
# the categories of the earlier analysis (place unknown merged with other).
SET_OLD = dict(SET6)
SET_OLD['Place of death unknown'] = 'Other'
pod_y = load.place_by_year()
years_all = sorted(pod_y.year.unique())
grid = pd.MultiIndex.from_product([years_all, pods, STATUS], names=['year', 'pod', 'aut'])
podg = pod_y.set_index(['year', 'pod', 'aut']).deaths.reindex(grid)
present = podg.notna().groupby(level=['year', 'pod']).any()
absent = podg.isna() & present.reindex(podg.droplevel('aut').index).values


def bounded(series, absent_mask, v, mapper, level):
    s = series.copy()
    s[absent_mask] = v
    s = s.fillna(0).reset_index()
    s['period'] = s.year.map(period_of)
    s[level] = s[level].map(mapper)
    return s.groupby(['period', level, 'aut']).deaths.sum().unstack('aut').reindex(columns=STATUS)


lo_t, hi_t = bounded(podg, absent, 0, SET_OLD, 'pod'), bounded(podg, absent, SUPP_MAX, SET_OLD, 'pod')
val = []
for per in PERIODS:
    c, _ = load.place_pooled(per)
    w, _ = pooled_wide(c, 'pod', SET_OLD, SETTINGS)
    for s_ in SETTINGS:
        lo_ = lo_t.loc[(per, s_)]
        hi_ = hi_t.loc[(per, s_)]
        b_lo = 100 * lo_.Yes / (lo_.Yes + lo_.No)
        # upper bound: absent Yes cells at 9, absent No cells at 0
        nyes = int((absent.xs('Yes', level='aut').reset_index(name='a')
                    .assign(period=lambda d: d.year.map(period_of), s=lambda d: d.pod.map(SET_OLD))
                    .query('period == @per and s == @s_').a.sum()))
        b_hi = 100 * (lo_.Yes + SUPP_MAX * nyes) / (lo_.Yes + lo_.No + SUPP_MAX * nyes)
        obs = 100 * w.loc[s_, 'Yes'] / (w.loc[s_, 'Yes'] + w.loc[s_, 'No'])
        val.append(dict(period=per, setting=s_, bound_lo=b_lo, bound_hi=b_hi, pooled=obs,
                        contained=bool(b_lo - 1e-9 <= obs <= b_hi + 1e-9)))
val_df = pd.DataFrame(val)
# earlier decomposition variants: absent cells set to 0, 5 or 9, and the
# composition component at pooled 2003-2020 proportions
old_shares = {}
for v in (0, SUPP_MID, SUPP_MAX):
    t_ = bounded(podg, absent, v, SET_OLD, 'pod')
    a_, b_ = t_.loc[FIRST].reindex(SETTINGS), t_.loc[LAST].reindex(SETTINGS)
    old_shares['absent_%d' % v] = pct(kitagawa((a_.Yes + a_.No).values, a_.Yes.values,
                                               (b_.Yes + b_.No).values, b_.Yes.values)['share_composition'])
pooled0320, _ = load.place_pooled_2003_2020()
pooled0320['set'] = pooled0320.pod.map(SET_OLD)
pg = pooled0320.groupby(['set', 'aut']).deaths.sum().unstack('aut').reindex(index=SETTINGS, columns=STATUS)
t0 = lo_t
a_, b_ = t0.loc[FIRST].reindex(SETTINGS), t0.loc[LAST].reindex(SETTINGS)
wa, wb_ = (a_.Yes + a_.No) / (a_.Yes + a_.No).sum(), (b_.Yes + b_.No) / (b_.Yes + b_.No).sum()
comp_fixed = float(np.sum((wb_ - wa).values * (pg.Yes / (pg.Yes + pg.No)).values))
old_shares['pooled_2003_2020_proportions'] = 100 * comp_fixed / (R['period_change']['primary']['abs_change_pp'] / 100)
R['bounds_validation'] = dict(n=len(val_df), contained=int(val_df.contained.sum()),
                              earlier_decomposition_shares_pct=old_shares,
                              earlier_range_pct=[min(old_shares.values()), max(old_shares.values())])
R['bounds_validation']['primary_within_earlier_range'] = bool(
    R['bounds_validation']['earlier_range_pct'][0] <= D['primary']['share_composition_pct']
    <= R['bounds_validation']['earlier_range_pct'][1])

# ---------------------------------------------------------------- age (pooled period tables)
AP, AP_ABS = {}, {}
age_rows, age10_rows = [], []
for per in PERIODS:
    c, _ = load.age_pooled(per)
    c = c[c.age != 'Not Stated']
    w, nab = pooled_wide(c, 'age', AGE6, AGES6)
    AP[per], AP_ABS[per] = w, nab
    kt = (w.Yes + w.No).sum()
    for g in AGES6:
        y, n_ = w.loc[g, 'Yes'], w.loc[g, 'Yes'] + w.loc[g, 'No']
        na = int(nab[g])
        p, lo, hi = wilson(y, n_)
        age_rows.append(dict(period=per, age=g, known=int(n_), yes=int(y), share_known_pct=100 * n_ / kt,
                             pct=pct(p), lo=pct(lo), hi=pct(hi), absent_yes_cells=na,
                             pct_upper=pct((y + SUPP_MAX * na) / (n_ + SUPP_MAX * na)),
                             yes_per_year=y / len(PERIODS[per])))
    w10, nab10 = pooled_wide(c, 'age', {a: a for a in AGE10}, AGE10)
    for g in AGE10:
        y, n_ = w10.loc[g, 'Yes'], w10.loc[g, 'Yes'] + w10.loc[g, 'No']
        age10_rows.append(dict(period=per, age=g, known=int(n_), yes=int(y), absent_yes_cells=int(nab10[g]),
                               pct=pct(y / n_) if n_ else None,
                               pct_upper=pct((y + SUPP_MAX * nab10[g]) / (n_ + SUPP_MAX * nab10[g])) if n_ else None))
age_df = pd.DataFrame(age_rows)
age10_df = pd.DataFrame(age10_rows)
R['age'] = {}
for g in AGES6:
    a_ = age_df[(age_df.period == FIRST) & (age_df.age == g)].iloc[0]
    b_ = age_df[(age_df.period == LAST) & (age_df.age == g)].iloc[0]
    x = rr(a_.yes, a_.known, b_.yes, b_.known)
    R['age'][g] = dict(pct_first=a_.pct, pct_last=b_.pct, pct_last_upper=b_.pct_upper,
                       absent_last=int(b_.absent_yes_cells), rr=x[0], lo=x[1], hi=x[2])
# children: change from the first to the second period, and the peak
ch = age_df[age_df.age == '<15'].set_index('period')
x = rr(ch.loc[FIRST, 'yes'], ch.loc[FIRST, 'known'], ch.loc['2009-2014', 'yes'], ch.loc['2009-2014', 'known'])
R['age']['<15']['rr_p2_vs_p1'] = dict(rr=x[0], lo=x[1], hi=x[2])
# children: unknown status counted as not autopsied, and the unknown share
R['age']['<15']['unknown_as_no'] = {}
for per in PERIODS:
    w = AP[per]
    y, unk, n_all = w.loc['<15', 'Yes'], w.loc['<15', 'Unknown'], w.loc['<15'].sum()
    R['age']['<15']['unknown_as_no'][per] = dict(pct=pct(y / n_all), unknown_share_pct=pct(unk / n_all),
                                                 all_records=int(n_all))
R['suppression_age_pooled'] = {per: {k: int(v) for k, v in AP_ABS[per].items() if v} for per in PERIODS}
n1, y1 = nyk(AP[FIRST])
n2, y2 = nyk(AP[LAST])
R['decomposition_age'] = kit_record(n1, y1, n2, y2)
R['decomposition_age']['by_age_composition_pp'] = dict(zip(AGES6, R['decomposition_age'].pop('by_stratum_composition_pp')))
R['decomposition_age']['by_age_within_pp'] = dict(zip(AGES6, R['decomposition_age'].pop('by_stratum_within_pp')))
# direct age standardisation to the 2003-2024 known-status age distribution
std_w = sum((AP[p].Yes + AP[p].No).values for p in PERIODS)
R['age_standardised'] = {}
for per in PERIODS:
    w = AP[per]
    ps, se = direct_standardised(w.Yes.values, (w.Yes + w.No).values, std_w)
    R['age_standardised'][per] = dict(pct=pct(ps), se=pct(se))
s1, s2 = R['age_standardised'][FIRST], R['age_standardised'][LAST]
x = ratio_from_se(s1['pct'], s1['se'], s2['pct'], s2['se'])
R['age_standardised']['rel_decline_pct'] = 100 * (1 - x[0])
R['age_standardised']['rel_decline_lo'] = 100 * (1 - x[2])
R['age_standardised']['rel_decline_hi'] = 100 * (1 - x[1])
R['age_standardised']['standard'] = 'known-status deaths 2003-2024, six age groups'

# ---------------------------------------------------------------- brain stem (C71.7) by age
c717_rows = []
C717_PERIODS = list(PERIODS)
for per in C717_PERIODS:
    c, _ = load.c717_age_pooled(per)
    c = c[c.age != 'Not Stated']
    for grp, ages in (('<15', ['< 1 year', '1-4 years', '5-14 years']),
                      ('15+', [a for a in AGE10 if a not in ('< 1 year', '1-4 years', '5-14 years')])):
        sub = c[c.age.isin(ages)]
        yes = sub[sub.aut == 'Yes']
        no = sub[sub.aut == 'No']
        n_sup_yes = int(yes.suppressed.sum())
        n_sup_no = int(no.suppressed.sum())
        y = float(yes.deaths.fillna(0).sum())
        n_ = y + float(no.deaths.fillna(0).sum())
        lo_ = y / (n_ + SUPP_MAX * n_sup_no) if n_ else np.nan       # suppressed Yes = 0, suppressed No = 9
        hi_ = (y + SUPP_MAX * n_sup_yes) / (n_ + SUPP_MAX * n_sup_yes)  # suppressed Yes = 9, suppressed No = 0
        rec = dict(period=per, age=grp, yes_displayed=int(y), known_displayed=int(n_),
                   suppressed_yes_cells=n_sup_yes, suppressed_no_cells=n_sup_no,
                   pct_lower=pct(lo_), pct_upper=pct(hi_))
        if n_sup_yes == 0 and n_sup_no == 0:
            p, lo, hi = wilson(y, n_)
            rec.update(pct=pct(p), lo=pct(lo), hi=pct(hi))
        c717_rows.append(rec)
c717_df = pd.DataFrame(c717_rows)
R['c717'] = {per: {r.age: {k: v for k, v in r._asdict().items() if k not in ('Index', 'period', 'age')}
                   for r in c717_df[c717_df.period == per].itertuples()} for per in C717_PERIODS}
# share of childhood C71 deaths certified as brain stem (displayed known-status cells)
for per in C717_PERIODS:
    kn_all = int(age_df[(age_df.period == per) & (age_df.age == '<15')].known.iloc[0])
    R['c717'][per]['<15']['share_of_c71_known_pct_approx'] = 100 * R['c717'][per]['<15']['known_displayed'] / kn_all
# brain stem autopsies and known-status deaths per year under 15 (suppressed
# autopsy cells set to 0 and to 9; no suppressed count is derived)
for per in C717_PERIODS:
    r7 = R['c717'][per]['<15']
    ny = len(PERIODS[per])
    r7['yes_per_year_lower'] = r7['yes_displayed'] / ny
    r7['yes_per_year_upper'] = (r7['yes_displayed'] + SUPP_MAX * r7['suppressed_yes_cells']) / ny
    r7['known_per_year_lower'] = r7['known_displayed'] / ny
    r7['known_per_year_upper'] = (r7['known_displayed'] + SUPP_MAX * (r7['suppressed_yes_cells']
                                                                      + r7['suppressed_no_cells'])) / ny
ch_first = age_df[(age_df.period == FIRST) & (age_df.age == '<15')].iloc[0]
ch_last = age_df[(age_df.period == LAST) & (age_df.age == '<15')].iloc[0]
b1, b4 = R['c717'][FIRST]['<15'], R['c717'][LAST]['<15']
R['children_first_last_per_year'] = dict(
    all_c71_first=float(ch_first.yes_per_year), all_c71_last=float(ch_last.yes_per_year),
    all_c71_increase=float(ch_last.yes_per_year - ch_first.yes_per_year),
    c717_increase_lower=b4['yes_per_year_lower'] - b1['yes_per_year_upper'],
    c717_increase_upper=b4['yes_per_year_upper'] - b1['yes_per_year_lower'])
b2 = R['c717']['2009-2014']['<15']
R['children_c717_step_p1_p2_per_year'] = dict(lower=b2['yes_per_year_lower'] - b1['yes_per_year_upper'],
                                              upper=b2['yes_per_year_upper'] - b1['yes_per_year_lower'])
# children: brain stem against the other C71 sites. The other-site proportion
# is (all C71 - C71.7) / (all C71 - C71.7) over known-status deaths under 15;
# suppressed C71.7 cells (and absent all-C71 cells) are set to 0 or 9 and the
# extremes over these settings are reported, so no suppressed count is derived.
R['c717_children_other_sites'] = {}
for per in C717_PERIODS:
    r7 = R['c717'][per]['<15']
    ra = age_df[(age_df.period == per) & (age_df.age == '<15')].iloc[0]
    vals = []
    for ey7 in (0, SUPP_MAX * r7['suppressed_yes_cells']):
        for en7 in (0, SUPP_MAX * r7['suppressed_no_cells']):
            for eya in (0, SUPP_MAX * int(ra.absent_yes_cells)):
                yo = ra.yes + eya - (r7['yes_displayed'] + ey7)
                no_ = ra.known + eya - (r7['known_displayed'] + ey7 + en7)
                vals.append(100 * yo / no_)
    R['c717_children_other_sites'][per] = dict(pct_lower=min(vals), pct_upper=max(vals))
# ratio of the last to the first period, extremes over the bounds
R['children_site_ratio_bounds'] = {
    'C71.7': [R['c717'][LAST]['<15']['pct_lower'] / R['c717'][FIRST]['<15']['pct_upper'],
              R['c717'][LAST]['<15']['pct_upper'] / R['c717'][FIRST]['<15']['pct_lower']],
    'other C71 sites': [R['c717_children_other_sites'][LAST]['pct_lower'] / R['c717_children_other_sites'][FIRST]['pct_upper'],
                        R['c717_children_other_sites'][LAST]['pct_upper'] / R['c717_children_other_sites'][FIRST]['pct_lower']]}

# random variation in the bounded site contrasts: Katz intervals of the ratio at
# every combination of the suppression settings, reported as their envelope
def site_counts(per):
    r7 = R['c717'][per]['<15']
    ra = age_df[(age_df.period == per) & (age_df.age == '<15')].iloc[0]
    bs, os_ = [], []
    for ey7 in (0, SUPP_MAX * r7['suppressed_yes_cells']):
        for en7 in (0, SUPP_MAX * r7['suppressed_no_cells']):
            y7, n7 = r7['yes_displayed'] + ey7, r7['known_displayed'] + ey7 + en7
            bs.append((y7, n7))
            for eya in (0, SUPP_MAX * int(ra.absent_yes_cells)):
                os_.append((ra.yes + eya - y7, ra.known + eya - n7))
    return bs, os_


R['children_site_ratio_ci'] = {}
for lab, pa, pb in (('last_vs_first', FIRST, LAST), ('p2_vs_p1', FIRST, '2009-2014')):
    (ba, oa), (bb, ob) = site_counts(pa), site_counts(pb)
    rec = {}
    for site, A_, B_ in (('C71.7', ba, bb), ('other C71 sites', oa, ob)):
        xs = [rr(y1, n1_, y2, n2_) for (y1, n1_) in A_ for (y2, n2_) in B_]
        rec[site] = dict(rr_bounds=[min(x[0] for x in xs), max(x[0] for x in xs)],
                         ci_envelope=[min(x[1] for x in xs), max(x[2] for x in xs)])
    R['children_site_ratio_ci'][lab] = rec

# ---------------------------------------------------------------- sex, race, urbanisation
sr, srt, sr2, srt2 = load.sex_race()


def margin_table(d, var, levels):
    g = d.pivot_table(index=[var], columns='aut', values='deaths', aggfunc='sum').reindex(columns=STATUS)
    full = pd.MultiIndex.from_product([d.sex.unique(), d.race.unique()], names=['sex', 'race'])
    yes = d[d.aut == 'Yes'].set_index(['sex', 'race']).deaths.reindex(full)
    nabs = yes.isna().groupby(level=var).sum()
    out = {}
    for lev in levels:
        if lev not in g.index:
            continue
        y = 0 if np.isnan(g.loc[lev, 'Yes']) else g.loc[lev, 'Yes']
        n_ = y + (0 if np.isnan(g.loc[lev, 'No']) else g.loc[lev, 'No'])
        na = int(nabs.get(lev, 0))
        rec = dict(known=int(n_), yes_displayed=int(y), absent_yes_cells=na)
        if y >= 10:
            rec.update(wil(y, n_))
            rec['pct_upper'] = pct((y + SUPP_MAX * na) / (n_ + SUPP_MAX * na))
        else:
            rec['suppressed'] = True
        out[lev] = rec
    return out


R['sex'] = {'2003-2020': margin_table(sr, 'sex', ['Female', 'Male']),
            '2021-2024': margin_table(sr2, 'sex', ['Female', 'Male'])}
R['sex']['known_sum_2003_2020'] = sum(R['sex']['2003-2020'][k]['known'] for k in ('Female', 'Male'))
R['sex']['known_annual_2003_2020'] = int(A.loc[2003:2020, 'known'].sum())
R['race'] = {'2003-2020': margin_table(sr, 'race', sorted(sr.race.unique())),
             '2021-2024': margin_table(sr2, 'race', sorted(sr2.race.unique()))}
for per in ('2003-2020', '2021-2024'):
    b_, w_ = R['race'][per]['Black or African American'], R['race'][per]['White']
    x = rr(w_['y'], w_['n'], b_['y'], b_['n'])
    R['race'][per]['black_white_ratio'] = dict(rr=x[0], lo=x[1], hi=x[2])
fm = R['sex']['2003-2020']
x = rr(fm['Female']['y'], fm['Female']['n'], fm['Male']['y'], fm['Male']['n'])
R['sex']['male_female_ratio_2003_2020'] = dict(rr=x[0], lo=x[1], hi=x[2])


def race_within_place(name, black, white, period_label):
    """Black-White autopsy contrast within place of death; direct standardisation
    of Black decedents to the White place distribution; Kitagawa decomposition
    of the Black-White difference (place composition against within-place)."""
    c, _ = load.race_place(name)
    out = {'settings': {}}
    W_ = {}
    for r_ in (black, white):
        sub = c[c.race == r_]
        w, nab = pooled_wide(sub, 'pod', SET6, SETTINGS)
        W_[r_] = (w, nab)
    wb, nb = W_[black]
    ww, nw = W_[white]
    kb, kw = wb.Yes + wb.No, ww.Yes + ww.No
    for s_ in SETTINGS:
        rec = dict(black_share_pct=100 * kb[s_] / kb.sum(), white_share_pct=100 * kw[s_] / kw.sum(),
                   black_yes=int(wb.loc[s_, 'Yes']), black_known=int(kb[s_]), black_absent=int(nb[s_]),
                   white_yes=int(ww.loc[s_, 'Yes']), white_known=int(kw[s_]), white_absent=int(nw[s_]),
                   black_pct=pct(wb.loc[s_, 'Yes'] / kb[s_]), white_pct=pct(ww.loc[s_, 'Yes'] / kw[s_]),
                   black_pct_upper=pct((wb.loc[s_, 'Yes'] + SUPP_MAX * nb[s_]) / (kb[s_] + SUPP_MAX * nb[s_])))
        if nb[s_] == 0 and nw[s_] == 0 and wb.loc[s_, 'Yes'] >= 10 and ww.loc[s_, 'Yes'] >= 10:
            x = rr(ww.loc[s_, 'Yes'], kw[s_], wb.loc[s_, 'Yes'], kb[s_])
            rec.update(ratio=x[0], lo=x[1], hi=x[2])
        out['settings'][s_] = rec
    pb, pw = wb.Yes / kb, ww.Yes / kw
    crude_b, crude_w = float(wb.Yes.sum() / kb.sum()), float(ww.Yes.sum() / kw.sum())
    std_b = float(np.sum(kw / kw.sum() * pb))
    out.update(period=period_label, crude_black_pct=pct(crude_b), crude_white_pct=pct(crude_w),
               black_std_to_white_place_pct=pct(std_b), crude_ratio=crude_b / crude_w, std_ratio=std_b / crude_w,
               absent_black_yes={k: int(v) for k, v in nb.items() if v},
               absent_white_yes={k: int(v) for k, v in nw.items() if v})
    k = kitagawa(kw.values, ww.Yes.values, kb.values, wb.Yes.values)
    out['decomposition'] = dict(total_pp=pct(k['total']), composition_pp=pct(k['composition']),
                                within_pp=pct(k['within']), share_composition_pct=pct(k['share_composition']))
    # parametric bootstrap for the standardised ratio and composition share
    rng = np.random.default_rng(20260731)
    sr_, sh_ = [], []
    for _ in range(B_DECOMP):
        mb = rng.multinomial(int(kb.sum()), (kb / kb.sum()).values)
        mw = rng.multinomial(int(kw.sum()), (kw / kw.sum()).values)
        eb = rng.binomial(mb, pb.values)
        ew = rng.binomial(mw, pw.values)
        pbb = np.divide(eb, mb, out=np.zeros(len(mb)), where=mb > 0)
        sr_.append(np.sum(mw / mw.sum() * pbb) / (ew.sum() / mw.sum()))
        sh_.append(kitagawa(mw, ew, mb, eb)['share_composition'])
    out['std_ratio_ci'] = [float(np.percentile(sr_, 2.5)), float(np.percentile(sr_, 97.5))]
    # bounds over absent autopsy cells (each set to 0 or to 9, Black and White separately)
    if nb.sum() or nw.sum():
        shares, ratios = [], []
        for eb_ in (0, SUPP_MAX):
            for ew_ in (0, SUPP_MAX):
                yb = wb.Yes + eb_ * nb
                yw = ww.Yes + ew_ * nw
                nb_ = kb + eb_ * nb
                nw_ = kw + ew_ * nw
                kk = kitagawa(nw_.values, yw.values, nb_.values, yb.values)
                shares.append(pct(kk['share_composition']))
                ratios.append(float(np.sum(nw_ / nw_.sum() * (yb / nb_))) / float(yw.sum() / nw_.sum()))
        out['decomposition']['share_composition_bounds'] = [min(shares), max(shares)]
        out['std_ratio_bounds'] = [min(ratios), max(ratios)]
        out['crude_black_pct_upper'] = pct(float((wb.Yes + SUPP_MAX * nb).sum() / (kb + SUPP_MAX * nb).sum()))
    out['decomposition']['share_composition_ci'] = [pct(np.percentile(sh_, 2.5)), pct(np.percentile(sh_, 97.5))]
    return out


R['race_place'] = {'2003-2020': race_within_place('resp_aut_race_pod_2003_2020.xml', 'Black or African American',
                                                  'White', '2003-2020')}
R['race_place']['2021-2024'] = race_within_place('resp_aut_race_pod_2021_2024.xml', 'Black or African American',
                                                 'White', '2021-2024')

urb, urb_tot = load.urbanisation()
ug = urb.pivot(index='urb', columns='aut', values='deaths').reindex(columns=STATUS)
order_u = ['Large Central Metro', 'Large Fringe Metro', 'Medium Metro', 'Small Metro',
           'Micropolitan (Nonmetro)', 'NonCore (Nonmetro)']
R['urbanisation_2003_2020'] = {u: dict(**wil(ug.loc[u, 'Yes'], ug.loc[u, 'Yes'] + ug.loc[u, 'No']),
                                       unknown_share_pct=100 * ug.loc[u, 'Unknown'] / ug.loc[u].sum())
                               for u in order_u}
R['urbanisation_total'] = urb_tot

# ---------------------------------------------------------------- comparator causes (2003-2008 against 2021-2024)
EXTERNAL = ('#Accidents', '#Intentional self-harm', '#Assault', '#Legal intervention',
            'Events of undetermined intent', '#Complications of medical and surgical care',
            '#Operations of war')
NESTED_TOP = ('#Enterocolitis due to Clostridium difficile', '#COVID-19')


def cause_counts(d):
    w = d.pivot_table(index=['cause', 'level'], columns='aut', values='deaths', aggfunc='sum').reindex(columns=STATUS).fillna(0)
    w = w.reset_index()
    top = w[(w.level == 1) & ~w.cause.str.startswith(NESTED_TOP)]
    ext = top[top.cause.str.startswith(EXTERNAL)]
    cnsrow = w[w.cause.str.startswith('Malignant neoplasms of meninges')]
    allca = w[w.cause.str.startswith('#Malignant neoplasms (C00-C97)')]

    def s(df):
        return df[STATUS].sum()
    return {
        'All causes': s(top),
        'Natural causes': s(top) - s(ext),
        'External causes': s(ext),
        'Malignant neoplasms other than C70-C72': s(allca) - s(cnsrow),
        'Lung cancer': s(w[w.cause.str.startswith('Malignant neoplasms of trachea')]),
        'Pancreatic cancer': s(w[w.cause.str.startswith('Malignant neoplasm of pancreas')]),
        'Breast cancer': s(w[w.cause.str.startswith('Malignant neoplasm of breast')]),
        'Alzheimer disease': s(w[w.cause.str.startswith('#Alzheimer')]),
        'Parkinson disease': s(w[w.cause.str.startswith('#Parkinson')]),
        'Cerebrovascular diseases': s(w[w.cause.str.startswith('#Cerebrovascular')]),
        'Diseases of heart': s(w[w.cause.str.startswith('#Diseases of heart')]),
        'Accidents': s(w[w.cause.str.startswith('#Accidents')]),
        'Intentional self-harm': s(w[w.cause.str.startswith('#Intentional self-harm')]),
        'Assault': s(w[w.cause.str.startswith('#Assault')]),
    }


c1 = cause_counts(load.causes('resp_aut_site_2003_2008.xml'))
c2 = cause_counts(load.causes('resp_aut_site157.xml'))
# the C71 rows use the annual C71 table, not the 113-cause list
c1 = {'Malignant brain tumour (C71)': A.loc[2003:2008, STATUS].sum(), **c1}
c2 = {'Malignant brain tumour (C71)': A.loc[2021:2024, STATUS].sum(), **c2}
cause_rows = []
R['causes'] = {}
SE = {}
for k in c1:
    a, b = c1[k], c2[k]
    n1, n2 = a.Yes + a.No, b.Yes + b.No
    x = rr(a.Yes, n1, b.Yes, n2)
    xu = rr(a.Yes, a.sum(), b.Yes, b.sum())
    SE[k] = (x, xu)
    rec = dict(cause=k, yes_2003_2008=int(a.Yes), known_2003_2008=int(n1),
               unknown_share_2003_2008=100 * a.Unknown / a.sum(),
               pct_2003_2008=pct(a.Yes / n1), lo1=pct(wilson(a.Yes, n1)[1]), hi1=pct(wilson(a.Yes, n1)[2]),
               yes_2021_2024=int(b.Yes), known_2021_2024=int(n2),
               unknown_share_2021_2024=100 * b.Unknown / b.sum(),
               pct_2021_2024=pct(b.Yes / n2), lo2=pct(wilson(b.Yes, n2)[1]), hi2=pct(wilson(b.Yes, n2)[2]),
               rr=x[0], rr_lo=x[1], rr_hi=x[2], rel_change_pct=100 * (x[0] - 1), rr_unknown_as_no=xu[0])
    cause_rows.append(rec)
    R['causes'][k] = {kk: vv for kk, vv in rec.items() if kk != 'cause'}
cause_df = pd.DataFrame(cause_rows)
# C71 against other cancers: the CI is dominated by the C71 term. Comparator
# ratios carry Katz intervals, which ignore year-to-year extra-binomial variation
C71, OCA = 'Malignant brain tumour (C71)', 'Malignant neoplasms other than C70-C72'
x = ratio_of_ratios(SE[C71][0], SE[OCA][0])
xu = ratio_of_ratios(SE[C71][1], SE[OCA][1])
R['cause_contrasts'] = {
    'C71 vs other cancers': dict(ratio=x[0], lo=x[1], hi=x[2]),
    'C71 vs other cancers, unknown as not autopsied': dict(ratio=xu[0], lo=xu[1], hi=xu[2]),
    'Natural vs external (descriptive)': dict(ratio=SE['Natural causes'][0][0] / SE['External causes'][0][0])}

# ---------------------------------------------------------------- integrity checks recorded
R['checks'] = dict(
    annual_margins_match_subtotals=bool((A[STATUS].sum(axis=1) == ann_tot.loc[2003:2024]).all()),
    deaths_2003_2020=int(A.loc[2003:2020, 'total'].sum()),
    urbanisation_total=R['urbanisation_total'],
    place_pooled_displayed_minus_margin={per: int(PP[per].values.sum() + place_unknown[per]
                                                  - R['periods'][per]['total']) for per in PERIODS},
    age_pooled_displayed_minus_margin={per: int(AP[per].values.sum() - R['periods'][per]['total']) for per in PERIODS})

# ---------------------------------------------------------------- request timing
# Every API response echoes the time at which the service ran the request (query-date) and every
# request-form page carries a "Query Date" row. For each date: number of requests, the shortest and the
# median interval between consecutive query times (form and API requests together); intervals above
# 15 minutes separate runs of requests and are not counted.
import re
from datetime import datetime
qt = []
for f_ in sorted(list(load.RAW_API.glob('resp_*.xml')) + list(load.RAW_FORM.glob('*.out'))):
    txt_ = f_.read_text(errors='replace')
    m_ = re.search(r'query-date="([^"]+)"', txt_) or re.search(r'Query Date:</th><td>([^<]+)</td>', txt_)
    if m_:
        qt.append(datetime.strptime(m_.group(1).strip(), '%b %d, %Y %I:%M:%S %p'))
qt.sort()
R['query_timing'] = {}
for day in sorted({t.date() for t in qt}):
    ts = [t for t in qt if t.date() == day]
    gaps = [g for g in ((b - a).total_seconds() for a, b in zip(ts[:-1], ts[1:])) if g <= 900]
    R['query_timing'][day.isoformat()] = dict(n=len(ts), min_gap_s=min(gaps) if gaps else None,
                                              median_gap_s=float(np.median(gaps)) if gaps else None)

# ---------------------------------------------------------------- write
annual_df.to_csv(TAB / 'annual.csv', index=False, float_format='%.4f')
period_df.to_csv(TAB / 'periods.csv', index=False, float_format='%.4f')
pod_df.to_csv(TAB / 'place_by_period.csv', index=False, float_format='%.4f')
age_df.to_csv(TAB / 'age_by_period.csv', index=False, float_format='%.4f')
age10_df.to_csv(TAB / 'age10_by_period.csv', index=False, float_format='%.4f')
c717_df.to_csv(TAB / 'c717_by_age.csv', index=False, float_format='%.4f')
val_df.to_csv(TAB / 'bounds_validation.csv', index=False, float_format='%.4f')
cause_df.to_csv(TAB / 'causes.csv', index=False, float_format='%.4f')


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return None if np.isnan(o) else float(o)
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    return o


json.dump(clean(R), open(OUT / 'results.json', 'w'), indent=1)
print('wrote', OUT / 'results.json')
