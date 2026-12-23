"""Parsers for cached CDC WONDER responses (XML API and HTML request form)."""
import re
import xml.etree.ElementTree as ET
import pandas as pd


def _num(x):
    if x is None:
        return None
    x = x.replace(',', '').strip()
    return int(x) if x.isdigit() else None


def parse_api(path, names):
    """Parse a WONDER XML API response into (cells, totals) DataFrames.

    names: grouping-variable names in B_1..B_k order. Only displayed cells are
    returned; suppressed and zero cells are absent from WONDER output.
    totals holds subtotal rows, keyed by the leading grouping columns.
    """
    root = ET.parse(path).getroot()
    dt = root.find('.//data-table')
    k = len(names)
    carry = [None] * k  # per column: [label, remaining rowspan]
    rows, totals = [], []
    for r in dt.findall('r'):
        cells = list(r)
        labs = [(c.get('l'), int(c.get('r') or 1), c.get('h')) for c in cells if c.get('l') is not None]
        ctot = [c for c in cells if c.get('c') is not None]
        vals = [c.get('v') if c.get('v') is not None else c.get('dt')
                for c in cells if c.get('v') is not None or c.get('dt') is not None]
        width = k - int(ctot[0].get('c')) if ctot else k
        nmiss = width - len(labs)
        out, lev = [], []
        for i in range(nmiss):
            out.append(carry[i][0])
            lev.append(carry[i][2])
            carry[i][1] -= 1
        for j, (lab, span, h) in enumerate(labs):
            out.append(lab)
            lev.append(h)
            carry[nmiss + j] = [lab, span - 1, h]
        rec = dict(zip(names[:width], out), deaths=_num(vals[0]), raw=vals[0])
        if lev and lev[0] is not None:
            rec['level'] = int(lev[0])
        if ctot:
            rec['depth'] = int(ctot[0].get('c'))
            totals.append(rec)
        else:
            rows.append(rec)
    return pd.DataFrame(rows), pd.DataFrame(totals)


def request_parameters(path):
    s = open(path, encoding='utf-8').read()
    m = re.search(r'<request-parameters>(.*?)</request-parameters>', s, re.S)
    ps = re.findall(r'<parameter>\s*<name>(.*?)</name>\s*<value>(.*?)</value>', m.group(1), re.S)
    return [(n.strip(), v.strip()) for n, v in ps], m.group(0)


def parse_form(path, names):
    """Parse an HTML results page from the WONDER interactive request form."""
    o = open(path, encoding='utf-8', errors='replace').read()
    m = re.search(r'<tbody>(.*?)</tbody>', o[o.find('Deaths'):], re.S)
    body = m.group(1)
    k = len(names)
    carry = [None] * k
    rows = []
    for r in re.findall(r'<tr[^>]*>(.*?)</tr>', body, re.S):
        ths = re.findall(r'<th([^>]*)>(.*?)</th>', r, re.S)
        tds = re.findall(r'<td[^>]*>(.*?)</td>', r, re.S)
        labs = []
        for attr, txt in ths:
            t = re.sub('<[^>]+>', '', txt).replace('&nbsp;', ' ').strip()
            span = int((re.search(r'rowspan="(\d+)"', attr) or ['', '1'])[1])
            labs.append((t, span))
        vals = [re.sub('<[^>]+>', '', x).strip() for x in tds]
        if not vals:
            continue
        nmiss = k - len(labs)
        out = [carry[i][0] for i in range(nmiss)]
        for j, (lab, span) in enumerate(labs):
            out.append(lab)
            carry[nmiss + j] = [lab, span - 1]
        rows.append(dict(zip(names, out), deaths=_num(vals[0]), raw=vals[0]))
    return pd.DataFrame(rows)
