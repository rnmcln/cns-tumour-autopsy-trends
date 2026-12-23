"""Send the request documents to the live CDC WONDER XML API.

Usage:
  python3 queries/run_queries.py                  # all of queries/api/*.xml
  python3 queries/run_queries.py aut_year aut_pod # selected requests by name
  python3 queries/run_queries.py --interval 120   # seconds between requests

Each document is a complete request and is posted unchanged, one request at a
time, 60 s apart by default (at least 30 s); CDC asks for about two minutes
between queries in bulk use. Responses are written to
data/raw/api/resp_<name>.xml (data/raw is not tracked). By submitting, you
accept the CDC WONDER data use restrictions
(https://wonder.cdc.gov/DataUse.html); in particular, counts of 1 to 9 must
not be presented or used to derive suppressed values.
"""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / 'data' / 'raw' / 'api'
sys.path.insert(0, str(HERE))
import wonder_request as W  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('names', nargs='*', help='request names (file stems in queries/api); default all')
    ap.add_argument('--interval', type=float, default=60.0,
                    help='seconds between requests (default 60, minimum 30)')
    a = ap.parse_args()
    sender = W.Sender(a.interval)
    OUT.mkdir(parents=True, exist_ok=True)
    files = sorted((HERE / 'api').glob('*.xml'))
    if a.names:
        files = [f for f in files if f.stem in set(a.names)]
    for f in files:
        xml = f.read_text(encoding='utf-8')
        try:
            resp = sender.post(W.dataset_of(W.read_params(xml)), xml)
        except Exception as e:  # network or server error: report and continue
            print('%-40s error: %s' % (f.name, e))
            continue
        (OUT / ('resp_%s.xml' % f.stem)).write_text(resp, encoding='utf-8')
        ok = '<data-table' in resp
        print('%-40s %s' % (f.name, 'ok' if ok else 'no data table: %s' % W.messages(resp)[:2]))


if __name__ == '__main__':
    main()
