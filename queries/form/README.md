# Queries that require the WONDER interactive request form

The XML API returns national data only; groupings by state, county or
urbanisation must be submitted through the interactive form at
https://wonder.cdc.gov/mcd-icd10.html (Multiple Cause of Death, 1999-2020,
dataset D77) or https://wonder.cdc.gov/mcd-icd10-expanded.html (2018-2024,
dataset D157). Settings not listed below were left at their defaults.

## w_aut_urb (cached; used in the analysis)

Saved as data/raw/form/w_aut_urb.out.

- Dataset: D77, Multiple Cause of Death, 1999-2020
- Group by: 2006 Urbanization; Autopsy
- UCD - ICD-10 codes: C71.0, C71.1, C71.2, C71.3, C71.4, C71.5, C71.6, C71.7, C71.8, C71.9
- Year: 2003 to 2020 (each year selected)
- Show totals: true
- Expected total: 265,714 deaths

## aut_state_year (pending; not run)

Purpose: identify, for each state, the first data year in which the autopsy
item is populated, and the state-level share of records coded unknown, so that
the national series can be restricted to states that reported the item
throughout. Not yet run; the request needs the interactive form.
A second request with the UCD restricted to C71.0 to C71.9 gives
the C71-specific series for the same restriction.

- Dataset: D77 (2003-2020) and D157 (2021-2024), one request each
- Group by: State; Year; Autopsy
- UCD: all causes (no restriction)
- Year: 2003 to 2020 (D77); 2021 to 2024 (D157)
- Show zero values: true; show suppressed: true
