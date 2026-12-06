"""Build data/skin_microbiome_studies.csv: public human skin microbiome studies (16S / amplicon and
shotgun metagenomes) in ENA, one row per study x country, with coordinates.

Inputs
  --geo-master   master_sample_metadata_ALLSITES_GEO.tsv.gz   every human microbiome run in ENA (sweep of
                 2026-10, all body sites), with body site, assay and audited country per run
  --geo-points   geo_atlas_data.json                          audited coordinates per study x country
  --geo-lib      folder holding geo_lib.py                     GeoNames gazetteer, for the top-up rows
  --topup        ENA read_run TSVs (portal API) of skin runs published after the sweep

Run filters
  - body_site == skin in the sweep
  - drop runs that were called skin only from the project's other runs while their own taxon or isolation
    source names another body site (gut, oral, vaginal, blood, airway, faeces, saliva, milk, nose)
  - top-up: metagenome taxa only (no isolate genomes), projects not in the sweep, >= 10 samples per project
"""
import argparse, collections, glob, json, os, re, sys

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--geo-master", required=True)
ap.add_argument("--geo-points", required=True)
ap.add_argument("--geo-lib", required=True)
ap.add_argument("--topup", nargs="*", default=[])
ap.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "..", "data", "skin_microbiome_studies.csv"))
a = ap.parse_args()

COLS = ["run_accession", "sample_accession", "study_accession", "study_title", "assay", "body_site",
        "body_site_evidence", "isolation_source_raw", "country_corrected", "library_strategy",
        "doi", "pmid", "first_public", "scientific_name"]

NONSKIN_TAXA = re.compile(r"(?:gut|oral|vagin|blood|nasopharyn|respiratory|lung|urin|milk|feces|fecal)", re.I)
NONSKIN_SRC = re.compile(r"^(?:fae|sal|stool|feces|faeces|saliva|oral|milk|nasal|nose|nares|vagina\w*|"
                         r"meconium|urine|blood|throat|gut|rectal swab)\b", re.I)

SITES = [  # harmonised to the skin-site names used for the metabolomics studies
    ("head/neck", r"face|facial|forehead|cheek|scalp|retroauric|behind.{0,5}ear|\bear\b|glabella|chin|neck|"
                  r"occiput|nasolabial|alar crease|external auditory|eyelid|temple|head"),
    ("axilla", r"axill|armpit|underarm"),
    ("hand", r"hand|palm|finger|thumb|nail"),
    ("arm", r"forearm|antecubital|elbow|upper arm|\barm\b|extremity above elbow|cubital|wrist"),
    ("trunk", r"back|chest|abdom|belly|umbilic|navel|torso|trunk|gluteal|buttock|groin|inguinal|"
              r"perianal|perineum|breast|sternum|manubrium|interscapular|shoulder"),
    ("leg", r"leg|popliteal|knee|thigh|shin|calf|tibia|ankle"),
    ("foot", r"foot|feet|toe|plantar|heel|sole"),
    ("wound/ulcer", r"wound|ulcer|lesion|burn"),
]
SITES = [(n, re.compile(p, re.I)) for n, p in SITES]

CONDITIONS = [
    ("atopic dermatitis", r"atopic|eczema|dermatitis"), ("psoriasis", r"psoria"), ("acne", r"\bacne"),
    ("rosacea", r"rosacea"), ("hidradenitis", r"hidradenitis"), ("wound / ulcer", r"wound|ulcer|burn"),
    ("seborrhoeic / dandruff", r"seborrh|dandruff"), ("vitiligo", r"vitiligo"), ("leprosy", r"lepros|leprae"),
    ("skin infection", r"infection|impetigo|yaws|scabies|leishmani"), ("diabetes", r"diabet"),
    ("cancer / radiotherapy", r"cancer|tumou?r|melanoma|radiotherap|radiation"),
]
CONDITIONS = [(n, re.compile(p, re.I)) for n, p in CONDITIONS]


def assay_of(row):
    if row["assay"] == "16S" or (row["assay"] == "other" and row["library_strategy"] == "AMPLICON"):
        return "amplicon"
    if row["assay"] == "shotgun":
        return "shotgun"
    return "other"


def sites_of(texts):
    c = collections.Counter()
    for t in texts:
        hit = [n for n, p in SITES if p.search(t or "")]
        for n in hit:
            c[n] += 1
    return ", ".join(n for n, _ in c.most_common()) or "skin (site not given)"


def cond_of(title):
    hit = [n for n, p in CONDITIONS if p.search(title or "")]
    return "; ".join(hit)


# ------------------------------------------------------------------ sweep runs
it = pd.read_csv(a.geo_master, sep="\t", usecols=lambda c: c in COLS, dtype=str, chunksize=300_000)
r = pd.concat([c[c.body_site == "skin"] for c in it]).fillna("")
n0 = len(r)
inferred = r.body_site_evidence.str.startswith("project's other runs")
bad = r.scientific_name.str.contains(NONSKIN_TAXA) | (inferred & r.isolation_source_raw.str.contains(NONSKIN_SRC))
r = r[~bad].copy()
print(f"sweep skin runs {n0:,}; dropped as another body site {bad.sum():,}; kept {len(r):,} "
      f"in {r.study_accession.nunique()} studies", file=sys.stderr)
r["a"] = r.apply(assay_of, axis=1)
r["site_text"] = r.isolation_source_raw + " " + r.body_site_evidence

pts = json.load(open(a.geo_points))["points"]
P = collections.defaultdict(list)
for p in pts:
    if any(k.startswith("skin|") for k in p["sa"]):
        P[p["a"]].append(p)

STATUS = {"ok": "ENA country confirmed by paper text", "ok_per_sample": "per-sample countries confirmed",
          "unverified": "ENA country as deposited (no paper evidence found)",
          "missing_recovered": "country recovered from paper (blank in ENA)",
          "origin_conflict": "corrected from paper (ENA gave another country)",
          "facility_as_origin": "corrected (ENA gave the sequencing centre)",
          "affiliation_as_origin": "corrected (ENA gave the authors' institution)",
          "multi_country_collapsed": "split by country from paper"}

rows = []
for sid, g in r.groupby("study_accession"):
    title = g.study_title.iloc[0]
    base = dict(id=sid, title=title, sites=sites_of(g.site_text), cond=cond_of(title),
                doi=next((x for x in g.doi if x), ""), pmid=next((x for x in g.pmid if x), ""),
                year=(min(x for x in g.first_public if x)[:4] if any(g.first_public) else ""), src="sweep")
    # one point per audited country; prefer a located point (lat/lon or city) over a country centre
    best = {}
    for p in sorted(P.get(sid, []), key=lambda p: (p["p"] == "country", -p["k"])):
        best.setdefault(p["x"], p)
    if len(best) <= 1:
        groups = [(next(iter(best.values()), None), g)]
    else:
        cc = g.country_corrected.where(g.country_corrected.isin(best.keys()), "")
        top = cc[cc != ""].value_counts().idxmax()
        cc = cc.replace("", top)  # runs without an audited country join the study's main country
        groups = [(best[c], g[cc == c]) for c in best if (cc == c).any()]
    for p, sub in groups:
        ac = sub.a.value_counts()
        row = dict(base, runs=len(sub), samples=sub.sample_accession.nunique(),
                   amplicon=int(ac.get("amplicon", 0)), shotgun=int(ac.get("shotgun", 0)),
                   other=int(ac.get("other", 0)))
        if p is None:
            row.update(country="", lat=None, lon=None, place="", geo="no country in ENA or paper")
        else:
            row.update(country=p["x"], lat=p["la"], lon=p["lo"],
                       place="country centre" if p["p"] == "country" else p["p"],
                       geo=STATUS.get(p["t"], p["t"]))
            if not row["doi"] and p.get("doi"):
                row["doi"] = p["doi"]
        rows.append(row)

# ------------------------------------------------------------------ top-up (ENA after the sweep)
sys.path.insert(0, a.geo_lib)
import geo_lib as G  # noqa: E402
import hashlib, math  # noqa: E402


def jitter(key, lat, lon, rad):
    h = int(hashlib.md5(key.encode()).hexdigest()[:8], 16)
    an, d = (h % 3600) / 3600 * 2 * math.pi, ((h >> 12) % 1000) / 1000 * rad
    return round(lat + d * math.sin(an), 3), round(lon + d * math.cos(an) / max(0.3, math.cos(math.radians(lat))), 3)


if a.topup:
    t = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in a.topup]).fillna("").drop_duplicates("run_accession")
    t = t[t.scientific_name.str.contains("metagenome") & ~t.scientific_name.str.contains(NONSKIN_TAXA)]
    t = t[~t.study_accession.isin(set(r.study_accession))]
    keep = t.groupby("study_accession").sample_accession.nunique()
    t = t[t.study_accession.isin(keep[keep >= 10].index)]
    t["a"] = t.library_strategy.map(lambda s: "amplicon" if s == "AMPLICON" else
                                    "shotgun" if s in ("WGS", "WGA") else "other")
    print(f"top-up runs kept {len(t):,} in {t.study_accession.nunique()} new projects", file=sys.stderr)
    for (sid, ctry_raw), g in t.groupby(["study_accession", "country"]):
        title = g.study_title.iloc[0]
        ctry = G.canon(ctry_raw)
        lat = lon = None
        place = ""
        if ctry:
            hint = ctry_raw.split(":", 1)[1] if ":" in ctry_raw else ""
            for tok in re.split(r"[,;/]", hint):
                hit = G.city_lookup(tok.strip(), ctry) if len(tok.strip()) > 2 else None
                if hit:
                    lat, lon = jitter(sid + ctry, hit[0], hit[1], 0.15)
                    place = hit[2]
                    break
            if lat is None and ctry in G.COUNTRY_CENTROID:
                c = G.COUNTRY_CENTROID[ctry]
                lat, lon = jitter(sid + ctry, c[0], c[1], 1.6)
                place = "country centre"
        ac = g.a.value_counts()
        rows.append(dict(id=sid, title=title, sites=sites_of(g.isolation_source), cond=cond_of(title),
                         doi="", pmid="", year=min(g.first_public)[:4], src="ENA top-up",
                         runs=len(g), samples=g.sample_accession.nunique(),
                         amplicon=int(ac.get("amplicon", 0)), shotgun=int(ac.get("shotgun", 0)),
                         other=int(ac.get("other", 0)), country=ctry, lat=lat, lon=lon, place=place,
                         geo="ENA country as deposited (published after the audit)" if ctry
                         else "no country in ENA"))

out = pd.DataFrame(rows)
out["assay"] = out.apply(lambda x: "both" if x.amplicon and x.shotgun else "shotgun" if x.shotgun
                         else "amplicon" if x.amplicon else "other", axis=1)
cols = ["id", "title", "assay", "samples", "runs", "amplicon", "shotgun", "other", "sites", "cond", "country",
        "lat", "lon", "place", "geo", "doi", "pmid", "year", "src"]
out = out[cols].sort_values(["id", "country"])
out.to_csv(a.out, index=False)
s = out.groupby("id").agg(samples=("samples", "sum"), assay=("assay", "first"))
print(f"wrote {len(out)} rows, {out.id.nunique()} studies, {out.samples.sum():,} samples, "
      f"{out.runs.sum():,} runs; amplicon runs {out.amplicon.sum():,}, shotgun runs {out.shotgun.sum():,}, "
      f"other {out.other.sum():,}; unplaced studies {out[out.lat.isna()].id.nunique()}", file=sys.stderr)
