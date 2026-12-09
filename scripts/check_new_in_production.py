"""
Read-only check before the SLSN-I production run.

The production dry run says 148 catalog objects are "not in OTTER by name or
position". This script double-checks that with looser matching, so we don't
create duplicates:

  1. downloads name, aliases, _ra/_dec, coordinate[0] and classes of EVERY
     production transient (read-only, user-guest);
  2. for every JSON in slsn-otter-json, looks for production records that
     - share a name after loose normalization (case, spaces, hyphens,
       underscores and a leading SN/AT ignored), or
     - lie within SEARCH_RADIUS, using _ra/_dec, or coordinate[0] when a record
       has no _ra/_dec (replace_in_otter.py's cone search only uses _ra/_dec);
  3. lists production records labelled SLSN-anything that no catalog object
     matched.

Nothing is written to the database.
"""

import json
import os
import re
from pathlib import Path

import astropy.units as u
import numpy as np
import requests
from astropy.coordinates import SkyCoord

# ---------------------------------------------------------------- settings ---
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
JSON_DIR = ROOT / "slsn-otter-json"
CURSOR_URL = "https://otter.idies.jhu.edu/api/_db/otter/_api/cursor"
USERNAME = "user-guest"
PASSWORD = os.environ.get("ARANGO_USER_PASSWORD", "test")
SEARCH_RADIUS = 30.0  # arcsec, deliberately much larger than CONE_RADIUS (3")
STRICT_RADIUS = 3.0  # arcsec, the replace script's CONE_RADIUS
OUTPUT_FILE = ROOT / "slsn-otter-backups" / "check_new_in_production.txt"
# -----------------------------------------------------------------------------


def norm(name):
    s = re.sub(r"[\s\-_]", "", str(name)).lower()
    return re.sub(r"^(sn|at)(?=\d{4})", "", s)


def fetch_all():
    query = """
    FOR t IN transients
      RETURN {k: t._key, n: t.name.default_name, a: t.name.alias[*].value,
              ra: t._ra, dec: t._dec, c: t.coordinate[0],
              cls: t.classification.value[*].object_class}
    """
    auth = (USERNAME, PASSWORD)
    r = requests.post(
        CURSOR_URL, json={"query": query, "batchSize": 5000}, auth=auth, timeout=120
    )
    r.raise_for_status()
    out = r.json()
    docs = list(out["result"])
    while out.get("hasMore"):
        r = requests.put(f"{CURSOR_URL}/{out['id']}", auth=auth, timeout=120)
        r.raise_for_status()
        out = r.json()
        docs += out["result"]
    return docs


def prod_position(d):
    """Return (ra_deg, dec_deg, how) or (nan, nan, 'none')."""
    if d.get("ra") is not None and d.get("dec") is not None:
        try:
            return float(d["ra"]), float(d["dec"]), "_ra/_dec"
        except (TypeError, ValueError):
            pass
    c = d.get("c") or {}
    if c.get("ra") is not None and c.get("dec") is not None:
        units = str(c.get("ra_units", "deg")).lower()
        ra_unit = u.hourangle if units.startswith("h") else u.deg
        try:
            sc = SkyCoord(c["ra"], c["dec"], unit=(ra_unit, u.deg))
            return sc.ra.deg, sc.dec.deg, "coordinate"
        except Exception:
            pass
    return np.nan, np.nan, "none"


lines = []


def say(text=""):
    print(text)
    lines.append(text)


docs = fetch_all()
say(f"{len(docs)} production transients read")

pos = [prod_position(d) for d in docs]
how = [p[2] for p in pos]
say(
    f"position from _ra/_dec: {how.count('_ra/_dec')}, only from coordinate: "
    f"{how.count('coordinate')}, no readable position: {how.count('none')}"
)

ok = np.array([h != "none" for h in how])
prod_idx = np.where(ok)[0]
prod_sc = SkyCoord(
    [pos[i][0] for i in prod_idx] * u.deg, [pos[i][1] for i in prod_idx] * u.deg
)

name_index = {}
for i, d in enumerate(docs):
    for nm in [d.get("n")] + list(d.get("a") or []):
        if nm:
            name_index.setdefault(norm(nm), set()).add(i)

hit_keys = set()
n_none = 0
say()
say(
    "Catalog objects with any production record by loose name or within "
    f'{SEARCH_RADIUS:.0f}":'
)
for path in sorted(JSON_DIR.glob("*.json")):
    t = json.loads(path.read_text())
    names = [t["name"]["default_name"]] + [a["value"] for a in t["name"]["alias"]]
    c = t["coordinate"][0]
    sc = SkyCoord(float(c["ra"]) * u.deg, float(c["dec"]) * u.deg)

    hits = {}
    for nm in names:
        for i in name_index.get(norm(nm), ()):
            hits.setdefault(i, set()).add("name")
    sep = sc.separation(prod_sc).arcsec
    for j in np.where(sep < SEARCH_RADIUS)[0]:
        hits.setdefault(prod_idx[j], set()).add(f'{sep[j]:.2f}"')

    if not hits:
        n_none += 1
        continue
    flag = ""
    if len(hits) > 1:
        flag = "  <-- MORE THAN ONE RECORD"
    for i, why in hits.items():
        if "name" not in why and all(float(w[:-1]) > STRICT_RADIUS for w in why):
            flag += '  <-- position-only beyond 3"'
        if how[i] == "coordinate":
            flag += "  <-- record has no _ra/_dec"
    say(f"{t['name']['default_name']}:{flag}")
    for i, why in hits.items():
        d = docs[i]
        hit_keys.add(d["k"])
        say(
            f"    _key {d['k']}  {d.get('n')}  [{', '.join(sorted(why))}]  "
            f"classes {d.get('cls')}  pos from {how[i]}"
        )

say()
say(f"Catalog objects with no production record at all: {n_none}")

say()
say("Production records with an SLSN class that no catalog object matched:")
n_unmatched = 0
for d in docs:
    cls = [str(x) for x in (d.get("cls") or [])]
    if any("SLSN" in x.upper() for x in cls) and d["k"] not in hit_keys:
        n_unmatched += 1
        say(f"    _key {d['k']}  {d.get('n')}  aliases {d.get('a')}  classes {cls}")
say(f"({n_unmatched} records)")

OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
OUTPUT_FILE.write_text("\n".join(lines) + "\n")
print(f"\nwritten to {OUTPUT_FILE}")
