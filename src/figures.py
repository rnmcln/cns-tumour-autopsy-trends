"""Figures from outputs/results.json and outputs/tables/*.csv.

Writes vector PDF, 1200 dpi TIFF (journal line-art requirement) and a 300 dpi
PNG preview for each figure to figures/.
"""
import json

import matplotlib
import matplotlib.lines
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

import load

matplotlib.use('Agg')
OUT = load.ROOT / 'outputs'
FIG = load.ROOT / 'figures'
FIG.mkdir(exist_ok=True)
R = json.loads((OUT / 'results.json').read_text())

ACCENT = '#3a6f8f'   # muted blue
GREY = '#7a7a7a'
DARK = '#262626'
LIGHT = '#bdbdbd'
MM = 1 / 25.4
SINGLE, DOUBLE = 85 * MM, 175 * MM

plt.rcParams.update({
    'font.family': 'Inter', 'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6.5,
    'ytick.labelsize': 6.5, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5,
    'ytick.major.width': 0.5, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'lines.linewidth': 0.8, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.edgecolor': DARK, 'axes.labelcolor': DARK, 'xtick.color': DARK, 'ytick.color': DARK,
    'text.color': DARK, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
    'legend.frameon': False, 'figure.dpi': 150})


def panel(ax, letter, x=-0.16, y=1.02):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=8, va='bottom', ha='left')


def save(fig, name):
    fig.savefig(FIG / (name + '.pdf'))
    fig.savefig(FIG / (name + '.png'), dpi=300)
    fig.savefig(FIG / (name + '.tiff'), dpi=1200, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)
    # journals expect RGB without an alpha channel
    from PIL import Image
    im = Image.open(FIG / (name + '.tiff'))
    im.convert('RGB').save(FIG / (name + '.tiff'), compression='tiff_lzw', dpi=(1200, 1200))


# --------------------------------------------------------------- figure 1
ann = pd.read_csv(OUT / 'tables' / 'annual.csv')
fig, (a1, a2) = plt.subplots(2, 1, figsize=(SINGLE, 95 * MM), sharex=True,
                             gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.18))
x = ann.year.values
a1.vlines(x, ann.lo, ann.hi, color=ACCENT, lw=0.6)
a1.plot(x, ann.pct_primary, 'o', ms=3.2, mfc='white', mec=ACCENT, mew=0.7, zorder=3)
a1.vlines(x + 0.28, ann.lo_u, ann.hi_u, color=GREY, lw=0.6)
a1.plot(x + 0.28, ann.pct_unknown_as_no, 's', ms=2.8, mfc='white', mec=GREY, mew=0.7, zorder=3)
a1.set_ylim(0, 2.2)
a1.set_ylabel('Autopsy performed (%)')
a1.text(2003.3, 2.07, 'Unknown status excluded', color=ACCENT, fontsize=6.5)
a1.text(2003.3, 0.62, 'Unknown counted as not performed', color=GREY, fontsize=6.5)
a1.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
a1.yaxis.set_major_formatter(FuncFormatter(lambda v, _: '%g' % v))
panel(a1, 'A', x=-0.17)
a2.plot(x, ann.unknown_share, 'o', ms=2.8, mfc='white', mec=DARK, mew=0.6)
a2.plot(x, ann.unknown_share, color=DARK, lw=0.5)
a2.set_ylim(0, 22)
a2.set_yticks([0, 10, 20])
a2.set_ylabel('Status unknown (%)')
a2.set_xticks([2004, 2008, 2012, 2016, 2020, 2024])
a2.set_xlim(2002.3, 2024.8)
panel(a2, 'B', x=-0.17)
fig.subplots_adjust(left=0.16, right=0.97, top=0.96, bottom=0.08)
save(fig, 'figure1')

# --------------------------------------------------------------- figure 2
pod = pd.read_csv(OUT / 'tables' / 'place_by_period.csv')
# Plotted at the precision of Table 2.
COMPLEMENT = 'Outpatient, emergency department or dead on arrival'
_m = pod.setting == COMPLEMENT
pod.loc[_m, 'share_known_pct'] = pod.loc[_m, 'share_known_pct'].round(1)
pod.loc[_m, ['pct', 'lo', 'hi']] = pod.loc[_m, ['pct', 'lo', 'hi']].round(0)
SET = ['Hospital inpatient', 'Outpatient, emergency department or dead on arrival', 'Home',
       'Other', 'Hospice facility', 'Nursing home or long-term care']
SHORT = {'Hospital inpatient': 'Hospital inpatient',
         'Outpatient, emergency department or dead on arrival': 'Outpatient, ED or DOA',
         'Home': 'Home', 'Other': 'Other', 'Hospice facility': 'Hospice facility',
         'Nursing home or long-term care': 'Nursing home or LTC'}
fig = plt.figure(figsize=(DOUBLE, 70 * MM))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 1.0], wspace=0.55, left=0.16, right=0.985,
                      top=0.86, bottom=0.17)
yy = np.arange(len(SET))[::-1].astype(float)
P1, P4 = '2003-2008', '2021-2024'
ax = fig.add_subplot(gs[0])
for i, s_ in enumerate(SET):
    d = pod[pod.setting == s_].set_index('period')
    v1, v2 = d.loc[P1, 'share_known_pct'], d.loc[P4, 'share_known_pct']
    ax.plot([v1, v2], [yy[i]] * 2, color=LIGHT, lw=0.8, zorder=1)
    ax.plot(v1, yy[i], 'o', ms=3.4, mfc='white', mec=GREY, mew=0.7, zorder=2)
    ax.plot(v2, yy[i], 'o', ms=3.4, mfc=ACCENT, mec=ACCENT, mew=0.7, zorder=2)
ax.set_yticks(yy)
ax.set_yticklabels([SHORT[s] for s in SET])
ax.set_xlim(0, 60)
ax.set_xticks([0, 20, 40, 60])
ax.set_xlabel('Share of deaths (%)')
ax.spines['left'].set_visible(False)
ax.tick_params(axis='y', length=0)
ax.set_ylim(-0.6, len(SET) - 0.3)
panel(ax, 'A', x=-0.55)
# period key, above panels A and B
fig.lines.append(matplotlib.lines.Line2D([0.16], [0.955], marker='o', ms=3.4, mfc='white', mec=GREY, mew=0.7,
                                         transform=fig.transFigure, ls=''))
fig.text(0.168, 0.955, '2003 to 2008', color=GREY, fontsize=6.5, va='center')
fig.lines.append(matplotlib.lines.Line2D([0.275], [0.955], marker='o', ms=3.4, mfc=ACCENT, mec=ACCENT, mew=0.7,
                                         transform=fig.transFigure, ls=''))
fig.text(0.283, 0.955, '2021 to 2024', color=ACCENT, fontsize=6.5, va='center')

ax = fig.add_subplot(gs[1])
for i, s_ in enumerate(SET):
    d = pod[pod.setting == s_].set_index('period')
    for per, dy, col, mfc in ((P1, 0.16, GREY, 'white'), (P4, -0.16, ACCENT, ACCENT)):
        r = d.loc[per]
        yv = yy[i] + dy
        ax.plot([r.lo, r.hi], [yv, yv], color=col, lw=0.6)
        ax.plot(r.pct, yv, 'o', ms=3, mfc=mfc, mec=col, mew=0.7)
ax.set_yticks(yy)
ax.set_yticklabels([])
ax.tick_params(axis='y', length=0)
ax.spines['left'].set_visible(False)
ax.set_ylim(-0.6, len(SET) - 0.3)
ax.set_xlim(0, 8.5)
ax.set_xticks([0, 2, 4, 6, 8])
ax.set_xlabel('Autopsy performed (%)')
panel(ax, 'B', x=-0.04)

ax = fig.add_subplot(gs[2])
D = R['decomposition_place']
rows = [('Primary', D['primary'], True), ('Chained periods', D['chained'], False),
        ('Unknown assigned\nwithin place', D['mar_within_place'], False),
        ('Unknown counted\nas not performed', D['all_records'], True)]
yv = np.arange(len(rows))[::-1].astype(float)
for (lab, d, ci_), y0 in zip(rows, yv):
    if ci_:
        b = d['bootstrap']
        ax.plot(b['composition'], [y0 + 0.15] * 2, color=ACCENT, lw=0.6)
        ax.plot(b['within'], [y0 - 0.15] * 2, color=DARK, lw=0.6)
    ax.plot(d['composition_pp'], y0 + 0.15, 'o', ms=3, mfc=ACCENT, mec=ACCENT)
    ax.plot(d['within_pp'], y0 - 0.15, 's', ms=2.8, mfc='white', mec=DARK, mew=0.7)
ax.axvline(0, color=LIGHT, lw=0.5, zorder=0)
ax.set_yticks(yv)
ax.set_yticklabels([r[0] for r in rows], fontsize=6.3)
ax.tick_params(axis='y', length=0)
ax.spines['left'].set_visible(False)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_xlim(-0.6, 0.05)
ax.set_xticks([-0.6, -0.4, -0.2, 0])
ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: ('%.1f' % v).replace('-', '−') if v else '0'))
ax.set_xlabel('Contribution (percentage points)')
panel(ax, 'C', x=-0.42)
# component key above panel C
x0 = 0.74
fig.lines.append(matplotlib.lines.Line2D([x0], [0.955], marker='o', ms=3, mfc=ACCENT, mec=ACCENT,
                                         transform=fig.transFigure, ls=''))
fig.text(x0 + 0.008, 0.955, 'Place of death', color=ACCENT, fontsize=6.5, va='center')
fig.lines.append(matplotlib.lines.Line2D([x0 + 0.115], [0.955], marker='s', ms=2.8, mfc='white', mec=DARK, mew=0.7,
                                         transform=fig.transFigure, ls=''))
fig.text(x0 + 0.123, 0.955, 'Within setting', color=DARK, fontsize=6.5, va='center')
save(fig, 'figure2')

# --------------------------------------------------------------- figure 3 (age)
age = pd.read_csv(OUT / 'tables' / 'age_by_period.csv')
# Plotted at the precision of Table 4.
WHOLE = ('2015-2020', '2021-2024')
_c = ['pct', 'lo', 'hi', 'pct_upper']
_m = age.age == '<15'
age.loc[_m, _c] = age.loc[_m, _c].round(1)
_m = _m & age.period.isin(WHOLE)
age.loc[_m, _c] = age.loc[_m, _c].round(0)
c717 = pd.read_csv(OUT / 'tables' / 'c717_by_age.csv')
AGES = ['<15', '15-24', '25-44', '45-64', '65-74', '75+']
ALAB = {'<15': 'Under 15', '15-24': '15 to 24', '25-44': '25 to 44', '45-64': '45 to 64', '65-74': '65 to 74',
        '75+': '75 or over'}
PERS = ['2003-2008', '2009-2014', '2015-2020', '2021-2024']
PLAB = ['2003–08', '2009–14', '2015–20', '2021–24']
fig, (a1, a2) = plt.subplots(1, 2, figsize=(DOUBLE, 72 * MM), gridspec_kw=dict(width_ratios=[1.7, 1], wspace=0.35))
xs = np.arange(len(PERS))
for g in AGES:
    d = age[age.age == g].set_index('period').loc[PERS]
    col = ACCENT if g in ('<15', '15-24') else DARK
    off = (AGES.index(g) - 2.5) * 0.06
    a1.plot(xs + off, d.pct, color=col, lw=0.6)
    for j, per in enumerate(PERS):
        r = d.loc[per]
        if r.absent_yes_cells:
            # range from setting the suppressed autopsy cell to 9, drawn to the left of the point
            a1.plot([j + off - 0.06] * 2, [r.pct, r.pct_upper], color=col, lw=3.6, alpha=0.7, solid_capstyle='butt')
            a1.plot([j + off] * 2, [r.lo, r.hi], color=col, lw=0.5)
        else:
            a1.plot([j + off] * 2, [r.lo, r.hi], color=col, lw=0.5)
        a1.plot(j + off, r.pct, 's' if g == '15-24' else 'o', ms=3 if g != '15-24' else 2.8,
                mfc='white' if (col == DARK or g == '15-24') else col, mec=col, mew=0.7)
    nudge = {'<15': 1.09, '15-24': 0.92, '65-74': 0.84, '75+': 1.17}.get(g, 1.0)
    a1.text(len(PERS) - 1 + 0.26, d.pct.iloc[-1] * nudge, ALAB[g], fontsize=6.3, color=col, va='center')
a1.set_yscale('log')
a1.set_ylim(0.2, 15)
a1.yaxis.set_major_locator(FixedLocator([0.25, 0.5, 1, 2, 5, 10]))
a1.yaxis.set_minor_locator(NullLocator())
a1.yaxis.set_major_formatter(FuncFormatter(lambda v, _: '%g' % v))
a1.set_xticks(xs)
a1.set_xticklabels(PLAB)
a1.set_xlim(-0.3, len(PERS) - 0.3 + 0.65)
a1.set_ylabel('Autopsy performed (%, log scale)')
panel(a1, 'A', x=-0.13)
# panel B: children, brain stem (C71.7) against other C71 sites (bounds)
other = {k: {b: round(v, 0 if k in WHOLE else 1) for b, v in o.items()}
         for k, o in R['c717_children_other_sites'].items()}
for j, per in enumerate(PERS):
    if per not in R['c717']:
        continue
    r = R['c717'][per]['<15']
    a2.plot([j - 0.08] * 2, [r['pct_lower'], r['pct_upper']], color=ACCENT, lw=1.6, alpha=0.6, solid_capstyle='butt')
    a2.plot(j - 0.08, r['pct_lower'], 'o', ms=3, mfc='white', mec=ACCENT, mew=0.7)
    o = other[per]
    a2.plot([j + 0.08] * 2, [o['pct_lower'], o['pct_upper']], color=GREY, lw=1.6, alpha=0.6, solid_capstyle='butt')
    a2.plot(j + 0.08, o['pct_lower'], 's', ms=2.8, mfc='white', mec=GREY, mew=0.7)
last = [p for p in PERS if p in R['c717']][-1]
jl = PERS.index(last)
a2.text(jl + 0.2, max(R['c717'][last]['<15']['pct_upper'], other[last]['pct_upper']) + 0.4,
        'Brain stem\n(C71.7)', fontsize=6.3, color=ACCENT, va='bottom')
a2.text(jl + 0.2, min(R['c717'][last]['<15']['pct_lower'], other[last]['pct_lower']) - 0.4, 'Other C71\nsites',
        fontsize=6.3, color=GREY, va='top')
a2.set_xticks(xs)
a2.set_xticklabels(PLAB)
a2.set_xlim(-0.4, len(PERS) - 0.4 + 0.7)
a2.set_ylim(0, 15)
a2.set_yticks([0, 5, 10, 15])
a2.set_ylabel('Autopsy performed, under 15 years (%)')
panel(a2, 'B', x=-0.22)
fig.subplots_adjust(left=0.08, right=0.98, top=0.92, bottom=0.12)
save(fig, 'figure3')

# --------------------------------------------------------------- figure 4 (causes)
cz = pd.read_csv(OUT / 'tables' / 'causes.csv')
ORDER = ['Malignant brain tumour (C71)', 'Malignant neoplasms other than C70-C72', 'Lung cancer',
         'Pancreatic cancer', 'Cerebrovascular diseases', 'Diseases of heart', 'Alzheimer disease',
         'Parkinson disease', 'Natural causes', 'External causes', 'Accidents', 'Intentional self-harm',
         'All causes']
LAB = {'Malignant brain tumour (C71)': 'Malignant brain tumour (C71)',
       'Malignant neoplasms other than C70-C72': 'Other malignant neoplasms'}
cz = cz.set_index('cause').loc[ORDER]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(DOUBLE, 80 * MM), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.08))
yy = np.arange(len(ORDER))[::-1].astype(float)
for i, c in enumerate(ORDER):
    r = cz.loc[c]
    col = ACCENT if c.startswith('Malignant brain') else DARK
    a1.plot([r.pct_2003_2008, r.pct_2021_2024], [yy[i]] * 2, color=LIGHT, lw=0.8, zorder=1)
    a1.plot(r.pct_2003_2008, yy[i], 'o', ms=3.2, mfc='white', mec=col, mew=0.7, zorder=2)
    a1.plot(r.pct_2021_2024, yy[i], 'o', ms=3.2, mfc=col, mec=col, mew=0.7, zorder=2)
    if c.startswith('Malignant brain'):
        a2.plot([r.rr_lo, r.rr_hi], [yy[i]] * 2, color=col, lw=0.7)
    a2.plot(r.rr, yy[i], 's', ms=2.8, mfc='white' if col == DARK else col, mec=col, mew=0.7)
a1.set_xscale('log')
a1.set_xlim(0.2, 80)
a1.xaxis.set_major_locator(FixedLocator([0.3, 1, 3, 10, 30]))
a1.xaxis.set_minor_locator(NullLocator())
a1.xaxis.set_major_formatter(FuncFormatter(lambda v, _: ('%g' % v)))
a1.set_yticks(yy)
a1.set_yticklabels([LAB.get(c, c) for c in ORDER])
a1.tick_params(axis='y', length=0)
a1.spines['left'].set_visible(False)
a1.set_xlabel('Autopsy performed (%, log scale)')
r0 = cz.loc['Malignant brain tumour (C71)']
a1.text(r0.pct_2003_2008 * 1.15, yy[0] + 0.45, '2003 to 2008', fontsize=6, color=GREY, ha='left')
a1.text(r0.pct_2021_2024 / 1.15, yy[0] + 0.45, '2021 to 2024', fontsize=6, color=GREY, ha='right')
for ysep in (yy[7] - 0.5, yy[11] - 0.5):
    a1.axhline(ysep, color=LIGHT, lw=0.4, xmin=0, xmax=1)
    a2.axhline(ysep, color=LIGHT, lw=0.4)
panel(a1, 'A', x=-0.42)
a2.axvline(1, color=LIGHT, lw=0.5, zorder=0)
a2.set_xscale('log')
a2.set_xlim(0.3, 1.1)
a2.xaxis.set_major_locator(FixedLocator([0.4, 0.6, 0.8, 1.0]))
a2.xaxis.set_minor_locator(NullLocator())
a2.xaxis.set_major_formatter(FuncFormatter(lambda v, _: '%.1f' % v))
a2.set_yticks(yy)
a2.set_yticklabels([])
a2.tick_params(axis='y', length=0)
a2.spines['left'].set_visible(False)
a2.set_xlabel('Ratio, 2021 to 2024 against 2003 to 2008 (log scale)')
panel(a2, 'B', x=-0.02)
fig.subplots_adjust(left=0.2, right=0.98, top=0.92, bottom=0.14)
save(fig, 'figure4')
print('figures written to', FIG)
