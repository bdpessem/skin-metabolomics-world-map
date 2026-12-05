# Skin metabolomics studies: GNPS2 Quant Atlas world map

Britta De Pessemier, AI Day, December 4, 2026

An interactive world map of public skin metabolomics studies. Open `index.html` in a browser: it is a single self-contained file. Hover a dot for study details, click to pin it, and use the buttons to change which feature group sets the dot size.

## Contents

| File | Content |
|---|---|
| `index.html` | the interactive map |
| `data/skin_studies.csv` | one row per study on the map: location, sites, condition, DOI and counts |

## Totals (60 studies with Quant Atlas counts, of 84 listed)

| Measure | Count |
|---|---|
| Metabolite features | 10,923,489 |
| Features with MS/MS | 1,556,053 |
| Features with a library annotation | 67,428 (0.6% of features, 4.3% of features with MS/MS) |

## How to read the counts

- Counts come from the GNPS2 Quant Atlas, retrieved in November and December 2026.
- Annotations are MS/MS library matches. They are putative, not confirmed identifications.
- Features are summed over studies and acquisition groups, so they are not unique compounds.
- For mixed datasets only the skin-matched file groups are counted. Blanks, QC and some non-skin files remain.
- The Atlas reports annotations as unavailable for some file groups, so counts may be underestimates.
- Dot size shows numbers of annotated features, not abundance.
- Some locations are country centres or author institutions; each hover card states the source.
