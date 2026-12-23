# Autopsy after death from malignant brain tumour in the United States, 2003 to 2024

Analysis code and query specifications for a national study of how often deaths from malignant brain tumour (ICD-10 C71 as underlying cause) are followed by autopsy, using the CDC WONDER Multiple Cause of Death files.

## Summary

- **Population.** Between 2003 and 2024, 336,424 deaths in the United States had malignant brain tumour as the underlying cause. Of these, 3,926 were recorded as autopsied and 23,256 (6.9%) had unknown autopsy status.
- **Start year.** NCHS did not compile the certificate autopsy item for data years 1995 to 2002. Every record for 1999 to 2002 is coded unknown, and the analysis starts in 2003.
- **Overall decline.** Among deaths with known status, the proportion autopsied fell from 1.69% in 2003 to 2008 to 1.01% in 2021 to 2024, a relative decline of 40% (95% CI 35% to 46%). With unknown status counted as not autopsied, the decline was 33%; with 2005 to 2008 as reference, 40%; age-standardised, 31%. The annual change was -3.3% (95% CI -3.8 to -2.8).
- **Current volume.** About 173 autopsies a year (161 to 186) are now recorded after these deaths.
- **Place of death.** In tables pooled within each period, a symmetric Kitagawa decomposition attributes 39% (95% CI 32% to 48%) of the decline to the shift of deaths out of hospital. The remainder reflects less frequent autopsy within each place of death.
- **Age.** The decline was largest at 45 to 74 years (ratios 0.39 to 0.46); at 25 to 44 years the ratio was 0.88 (95% CI 0.72 to 1.08). Under 15 years the proportion rose from 6.8% in 2003 to 2008 to 9% in 2021 to 2024 (ratio 1.3, 95% CI 1.1 to 1.7), mainly in a step after 2008. Within the bounds set by suppressed cells, the step between 2003 to 2008 and 2009 to 2014 was concentrated in brain stem (C71.7) tumour deaths (ratio 2.36 to 3.57) and absent at other C71 sites (1.03 to 1.18); for 2021 to 2024 against 2003 to 2008 the site-specific intervals overlap.
- **Comparison with other cancers.** With 2003 to 2008 as reference, the relative decline was similar to that after deaths from other cancers (ratio of ratios 1.02, 95% CI 0.93 to 1.13).

CDC WONDER does not display counts of 1 to 9. Suppressed cells are bounded (set to 0 and 9) or, where stated, set to 0; they are never derived from margins.

## Repository layout

```
src/wonder_parse.py     parsers for WONDER XML API responses and form result pages
src/load.py             loads cached responses into tidy tables
src/stats.py            Wilson intervals, ratio intervals, log-binomial trend and joinpoint
                        models, Kitagawa decomposition and bootstrap
src/analysis.py         all estimates -> outputs/results.json and outputs/tables/*.csv
src/figures.py          Figures 1 to 4 -> figures/ (PDF, 1200 dpi TIFF, 300 dpi PNG)
checks/check_totals.py  expected-total and internal-consistency checks
queries/api/            complete request documents of the 27 API queries used
queries/form/           queries that require the interactive request form (one used, one pending)
queries/extract_requests.py  rebuilds queries/api from cached responses
queries/run_queries.py  submits requests to the live API, one at a time, 60 s apart
queries/wonder_request.py  builds complete request documents and sends them
```

## Reproducing the analysis

Requirements: Python 3.10 or later and the packages in `requirements.txt`. The figures use the Inter typeface, which must be installed for matplotlib to find it.

```
pip install -r requirements.txt

# 1. Obtain the data (not tracked; written to data/raw/)
python3 queries/run_queries.py          # 27 API queries -> data/raw/api/resp_*.xml
# The urbanisation table needs the interactive form: follow queries/form/README.md
# and save the results page as data/raw/form/w_aut_urb.out

# 2. Check totals
python3 checks/check_totals.py

# 3. Analysis and figures
python3 src/analysis.py                 # about 35 s; --quick reduces bootstrap replicates
python3 src/figures.py
```

To send selected requests only, name them: `python3 queries/run_queries.py aut_year aut_year157`. Each response echoes its request specification, and `checks/expected_totals.json` records the totals that the cached responses produced and, for the period-pooled tables, the number of displayed cells and a digest of their labels (no counts are stored for these tables). The brain stem requests and the 2021 to 2024 race by place request set the show-zeros and show-suppressed options, so that zero cells can be told apart from suppressed cells.

### How the request documents were validated

Each file in `queries/api/` is a complete request that is posted unchanged. The documents were built from the parameters echoed in the cached responses, merged over the request-form defaults of the dataset (`queries/form_defaults_*.json`). The echo alone is not a valid request, and merged naively over the form defaults it returns a table in which the ICD-10 and year Finder selections are ignored without any message, because the form puts those Finders in regular mode. `queries/wonder_request.py` therefore switches every restricted Finder to advanced mode. Rebuilt in this way, the requests for six tables of different structure from both files (D77 and D157) were sent again in December 2026 and returned tables identical cell for cell to the cached responses; the fifteen period-pooled, brain stem and race by place requests were then sent in the same form. Requests were sent one at a time; the query times recorded in the responses were at least 12 s apart (median 17 s) in the July 2026 extraction and at least 31 s apart (median 32 s) in December 2026. `queries/run_queries.py` defaults to 60 s (`--interval`, minimum 30 s). CDC asks for about two minutes between queries in bulk use.

By submitting queries you accept the CDC WONDER data use restrictions (https://wonder.cdc.gov/DataUse.html).

## Data sources

- Centers for Disease Control and Prevention, National Center for Health Statistics. Multiple Cause of Death 1999-2020 on CDC WONDER Online Database (dataset D77).
- Centers for Disease Control and Prevention, National Center for Health Statistics. Multiple Cause of Death by Single Race 2018-2024 on CDC WONDER Online Database (dataset D157).

## Citation

See `CITATION.cff`.

## Licence

Code: MIT (see LICENSE). The data are public statistics from NCHS and are not redistributed here.
