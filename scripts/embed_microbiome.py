"""Embed data/skin_microbiome_studies.csv into index.html (between the /*MB*/ markers) and refresh the
microbiome totals, so the page stays a single self-contained file."""
import json, os, re

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
d = pd.read_csv(os.path.join(ROOT, "data", "skin_microbiome_studies.csv"), dtype={"pmid": str, "year": str})
d = d.where(d.notna(), None)
keys = dict(id="id", title="t", assay="a", samples="n", runs="r", amplicon="am", shotgun="sg", other="ot",
            sites="s", cond="c", country="co", lat="la", lon="lo", place="pl", geo="g", doi="doi", pmid="pm",
            year="y", src="src")
rows = [{keys[k]: v for k, v in r.items() if v not in (None, "") and v == v} for r in d.to_dict("records")]
js = json.dumps(rows, separators=(",", ":"), ensure_ascii=False)

stats = {
    "studies": d.id.nunique(),
    "samples": int(d.samples.sum()),
    "amp": int(d.amplicon.sum()),
    "sg": int(d.shotgun.sum()),
    "countries": d.country.dropna().nunique(),
}
tiles = "".join(
    f'<div class=mt><div class=mv>{v:,}</div><div class=ml>{l}</div></div>' for v, l in [
        (stats["studies"], "skin microbiome studies (ENA)"),
        (stats["samples"], "skin samples"),
        (stats["amp"], "16S / amplicon runs"),
        (stats["sg"], "shotgun metagenome runs"),
        (stats["countries"], "countries"),
    ])

p = os.path.join(ROOT, "index.html")
h = open(p, encoding="utf-8").read()
h, n1 = re.subn(r"/\*MB\*/.*?/\*MB\*/", lambda m: "/*MB*/" + js + "/*MB*/", h, flags=re.S)
h, n2 = re.subn(r"<!--MBT-->.*?<!--MBT-->", lambda m: "<!--MBT-->" + tiles + "<!--MBT-->", h, flags=re.S)
assert n1 == 1 and n2 == 1, (n1, n2)
open(p, "w", encoding="utf-8").write(h)
print(stats, f"{len(js) / 1024:.0f} KB embedded")
