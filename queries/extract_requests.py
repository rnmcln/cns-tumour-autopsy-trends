"""Build complete WONDER request documents.

Every XML API response repeats the <request-parameters> block that produced
it. That echo is not a sendable request by itself: this script merges it over
the request-form defaults of the dataset and sets the Finder modes so that the
echoed selections are read (see wonder_request.py).

Three groups of documents are written to queries/api/, all of which have been
sent and are used in the analysis:

1. the twelve original requests, rebuilt from the echo of their responses;
2. follow-up requests with years pooled within each period (place of death,
   age, race by place of death, and the 113-cause list for 2003-2008), derived
   from the same templates;
3. requests for brain stem tumours (C71.7) by age and period, and race by
   place of death for 2021-2024, which ask WONDER to display zero and
   suppressed cells so that the two can be told apart.

Usage: python3 queries/extract_requests.py   (needs the cached responses of
group 1 in data/raw/api/, which serve as templates)
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW = HERE.parent / 'data' / 'raw' / 'api'
API = HERE / 'api'
sys.path.insert(0, str(HERE))
import wonder_request as W  # noqa: E402

ORIGINAL = ['aut_year', 'aut_year157', 'aut_pod', 'aut_pod_yr', 'aut_pod_yr157', 'aut_age_yr',
            'aut_age_yr157', 'aut_sexrace', 'aut_sexrace157', 'aut_site', 'aut_site0320', 'aut_site157']
PERIODS = {'2003_2008': ('D77', range(2003, 2009)), '2009_2014': ('D77', range(2009, 2015)),
           '2015_2020': ('D77', range(2015, 2021)), '2021_2024': ('D157', range(2021, 2025))}


def block(path):
    s = path.read_text(encoding='utf-8')
    return re.search(r'<request-parameters>.*?</request-parameters>', s, re.S).group(0)


def setp(xml, name, value):
    pat = r'(<parameter>\s*<name>%s</name>\s*<value>).*?(</value>)' % re.escape(name)
    new, n = re.subn(pat, lambda m: m.group(1) + value + m.group(2), xml, flags=re.S)
    if n != 1:
        raise KeyError(name)
    return new


def sendable(block_xml, **extra):
    """Complete request document for an echoed (and possibly edited) parameter block."""
    p = W.read_params(block_xml)
    p.update(extra)
    return W.to_xml(W.complete(p))


def write(name, xml):
    (API / (name + '.xml')).write_text(xml, encoding='utf-8')
    print('wrote', 'queries/api/%s.xml' % name)


def main():
    API.mkdir(exist_ok=True)
    tmpl = {n: block(RAW / ('resp_%s.xml' % n)) for n in ORIGINAL}
    # 1. original requests
    for n in ORIGINAL:
        write(n, sendable(tmpl[n]))

    # 2. pooled follow-up requests
    for per, (ds, yrs) in PERIODS.items():
        years = '\n'.join(str(y) for y in yrs)
        t_pod = tmpl['aut_pod_yr157' if ds == 'D157' else 'aut_pod_yr']
        t_age = tmpl['aut_age_yr157' if ds == 'D157' else 'aut_age_yr']
        for kind, t, var in (('pod', t_pod, '%s.V21' % ds), ('age', t_age, '%s.V5' % ds)):
            x = setp(t, 'B_1', var)
            x = setp(x, 'B_2', '%s.V20' % ds)
            x = setp(x, 'B_3', '*None*')
            x = setp(x, 'V_%s.V1' % ds, years)
            write('aut_%s_pooled_%s' % (kind, per), sendable(x))
    x = setp(tmpl['aut_site0320'], 'V_D77.V1', '\n'.join(str(y) for y in range(2003, 2009)))
    write('aut_site_2003_2008', sendable(x))
    x = setp(tmpl['aut_pod'], 'B_1', 'D77.V8')
    x = setp(x, 'B_2', 'D77.V21')
    x = setp(x, 'B_3', 'D77.V20')
    write('aut_race_pod_2003_2020', sendable(x))

    # 3. brain stem (C71.7) by ten-year age group and autopsy, one request per
    # period; race (single race, six groups) by place of death, 2021-2024
    show = dict(O_show_zeros='true', O_show_suppressed='true')
    for per, (ds, yrs) in PERIODS.items():
        t_age = tmpl['aut_age_yr157' if ds == 'D157' else 'aut_age_yr']
        x = setp(t_age, 'B_1', '%s.V5' % ds)
        x = setp(x, 'B_2', '%s.V20' % ds)
        x = setp(x, 'B_3', '*None*')
        x = setp(x, 'V_%s.V1' % ds, '\n'.join(str(y) for y in yrs))
        x = setp(x, 'V_%s.V2' % ds, 'C71.7')
        write('aut_c717_age_pooled_%s' % per, sendable(x, **show))
    x = setp(tmpl['aut_pod_yr157'], 'B_1', 'D157.V42')
    x = setp(x, 'B_2', 'D157.V21')
    x = setp(x, 'B_3', 'D157.V20')
    write('aut_race_pod_2021_2024', sendable(x, **show))


if __name__ == '__main__':
    main()
