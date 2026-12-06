# Skin metabolomics studies: GNPS2 Quant Atlas world map

Britta De Pessemier, AI Day, December 4, 2026

An interactive world map of public skin metabolomics studies. Open `index.html` in a browser: it is a single self-contained file. Hover a dot for study details, click to pin it, and use the buttons to change which feature group sets the dot size.

## Contents

| File | Content |
|---|---|
| `index.html` | the interactive map |
| `data/skin_studies.csv` | one row per study on the map: location, sites, condition, DOI and counts |
| `data/skin_microbiome_studies.csv` | skin microbiome layer: one row per ENA study and country: assay (16S / amplicon, shotgun), skin samples and runs, sites, condition, audited location, DOI |
| `scripts/build_skin_microbiome.py` | builds the microbiome CSV from the all-sites ENA sweep and its geography audit, plus a top-up of newer ENA runs |
| `scripts/embed_microbiome.py` | embeds the microbiome CSV into `index.html`, so the page stays a single file |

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

## Skin microbiome layer (diamonds)

Samuel Degregori, December 2026. Diamonds mark public human skin microbiome studies in ENA, coloured by assay and sized by number of skin samples. Use the "Show" buttons to switch the metabolomics and microbiome layers on and off.

| Measure | Count |
|---|---|
| Studies | 547 (505 placed on the map, 42 with no country in ENA or the paper) |
| Skin samples | 102,686 |
| 16S / amplicon runs | 85,678 |
| Shotgun metagenome runs | 23,885 |
| Other sequencing runs (metatranscriptomes, targeted capture) | 3,141 |
| Countries | 67 |

- Source: an October 2026 sweep of every human microbiome project in ENA (all body sites, 16S and shotgun, at least 10 samples per project, with controls, mock communities, cultures and non-human hosts removed), restricted to runs classed as skin. A top-up adds skin metagenome projects first public between September 25 and December 5, 2026.
- Locations were audited against each study's paper. ENA often records the sequencing centre or the authors' institution instead of where samples were collected, or leaves the country blank. Diamonds use the sample latitude/longitude or city where available, otherwise a point near the country centre. Top-up studies keep the ENA country as deposited.
- Skin sites and conditions come from keyword matches on sample labels and project titles. Most ENA skin samples do not name the body part, so these fields are incomplete.

Rebuild: run `scripts/build_skin_microbiome.py` (inputs are listed in its docstring), then `scripts/embed_microbiome.py`.
