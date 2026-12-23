"""Expected-totals checks on the cached WONDER responses.

Run after (re)downloading responses: python3 checks/check_totals.py
Exits with status 1 if any check fails.
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'src'))
import load  # noqa: E402
from load import STATUS  # noqa: E402

EXP = json.loads((HERE / 'expected_totals.json').read_text())
fails = []


def check(name, got, want):
    ok = got == want
    print('%-60s %-12s %s' % (name, got, 'ok' if ok else 'FAIL (expected %s)' % want))
    if not ok:
        fails.append(name)


def labels_digest(cells, cols):
    """SHA-256 of the labels of the displayed cells and whether each is shown as
    'Suppressed', in sorted order. Counts are not covered."""
    rows = sorted('|'.join(str(r[c]).strip() for c in cols) + '|' +
                  ('Suppressed' if r['suppressed'] else 'shown')
                  for _, r in cells.iterrows())
    return hashlib.sha256('\n'.join(rows).encode()).hexdigest()


ann, tot = load.annual()
check('C71 deaths 1999-2002, all autopsy status unknown',
      int(ann.loc[1999:2002, 'Unknown'].sum()), EXP['c71_1999_2002_unknown'])
check('C71 deaths 1999-2002 coded Yes or No', int(ann.loc[1999:2002, ['Yes', 'No']].sum().sum()), 0)
check('C71 deaths 2003-2020', int(ann.loc[2003:2020].sum().sum()), EXP['c71_2003_2020'])
check('C71 deaths 2021-2024', int(ann.loc[2021:2024].sum().sum()), EXP['c71_2021_2024'])
check('C71 autopsies 2003-2024', int(ann.loc[2003:2024, 'Yes'].sum()), EXP['c71_autopsies_2003_2024'])
check('annual status cells sum to WONDER yearly subtotals',
      bool((ann[STATUS].sum(axis=1) == tot.loc[ann.index]).all()), True)
pooled, pt = load.place_pooled_2003_2020()
check('place of death pooled 2003-2020, grand total',
      int(pt[pt.depth == 2].deaths.iloc[0]), EXP['c71_2003_2020'])
urb, ut = load.urbanisation()
check('urbanisation 2003-2020, grand total', ut, EXP['c71_2003_2020'])
a, ta, b, tb = load.sex_race()
check('sex and race 2021-2024, grand total', int(tb[tb.depth == 3].deaths.iloc[0]), EXP['c71_2021_2024'])
s1 = load.causes('resp_aut_site.xml')
s2 = load.causes('resp_aut_site0320.xml')
k = ['cause', 'aut']
m = s1.merge(s2, on=k, how='outer', suffixes=('_9920', '_0320')).fillna(0)
known = m[m.aut.isin(['Yes', 'No'])]
check('113-cause Yes/No identical for 1999-2020 and 2003-2020 files',
      bool((known.deaths_9920 == known.deaths_0320).all()), True)
for name, n in EXP['displayed_cells'].items():
    cells, _ = load._api(name, ['a', 'b', 'c'][:n['ncols']])
    check('displayed cells in %s' % name, len(cells), n['cells'])
# Period-pooled tables (show-zeros and show-suppressed requests where set).
# WONDER reports the sum of shown rows for some of these tables and no grand
# total for others, so the check uses displayed cells: their number, the number
# shown as suppressed and a SHA-256 digest of their labels. No counts are stored
# for these tables. The displayed sum may not
# exceed the C71 total for the period from the annual table (site tables are
# all-cause and are excluded from that comparison).
span = {p: (int(p[:4]), int(p[-4:])) for p in ['2003-2008', '2009-2014', '2015-2020', '2021-2024', '2003-2020']}
for name, n in EXP['pooled_tables'].items():
    cols = ['a', 'b', 'c'][:n['ncols']]
    cells, _ = load.pooled(name, cols)
    check('displayed cells in %s' % name, len(cells), n['cells'])
    check('suppressed cells in %s' % name, int(cells.suppressed.sum()), n['suppressed_cells'])
    got = int(cells.deaths.fillna(0).sum())
    check('digest of cell labels in %s' % name, labels_digest(cells, cols), n['labels_sha256'])
    if 'site' not in name and 'c717' not in name:
        y0, y1 = span[n['period']]
        check('displayed deaths in %s within period total' % name, got <= int(ann.loc[y0:y1].sum().sum()), True)
sys.exit(1 if fails else 0)
