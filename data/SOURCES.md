# Data sources

Values in `data/husavik/husavik_plant.csv` were transcribed from the two papers
below, retrieved on 2026-12-31. The papers themselves are not redistributed
here (they carry a Geothermal Resources Council notice restricting
redistribution); only individual numerical values are quoted, with the page
where each is printed. Nothing was adjusted after transcription.

| ID | Reference | URL fetched |
|---|---|---|
| D1 | H. M. Leibowitz and H. A. Mlcak, "Design of a 2 MW Kalina Cycle Binary Module for Installation in Husavik, Iceland", Geothermal Resources Council Transactions, Vol. 23, 1999, pp. 75-80 | https://publications.mygeoenergynow.org/grc/1016447.pdf |
| D2 | H. Mlcak, M. Mirolli, H. Hjartarson, Orkuveita Husavikur and M. Ralph, "Notes from the North: A Report on the Debut Year of the 2 MW Kalina Cycle Geothermal Power Plant in Husavik, Iceland", Geothermal Resources Council Transactions, Vol. 26, 2002, pp. 715-718 | https://publications.mygeoenergynow.org/grc/1019686.pdf |

## What the values are

- `kind = design`: the design point of the plant as published before
  construction (D1), plus the design brine outlet temperature as given in D2.
- `kind = operating description`: temperatures and pressures that D2 gives when
  describing the running plant. They are not a logged test.
- `kind = measured`: the performance test of 28 and 29 November 2001 (D2,
  Table 1): brine inlet temperature and gross and net electrical power.

## What the papers do not give

No working-fluid mass flow, no turbine, pump or generator efficiency, no
thermal efficiency, and no pressures or working-fluid temperatures during the
November 2001 test. Anything the comparison needs beyond the table above is an
assumption and is listed as such in `examples/real_case.py` and the README.

## Known inconsistencies in the sources

- D2 body text gives 1,719 kW net for 29 November 2001; its Table 1 gives
  1,709 kW, which equals gross minus auxiliaries (1,836 - 127). The table value
  is used.
- Separator vapour quality is 73.8 % in the D1 process description and about
  70 % in its summary; D2 gives 75 % for the running plant.

The IAPWS verification points used in `tests/test_props.py` are from the IAPWS
Guideline on the IAPWS Formulation 2001 for the Thermodynamic Properties of
Ammonia-Water Mixtures (Tables 7 and 8), https://iapws.org/documents/release/nh3h2o.download ,
retrieved 2026-12-31.
