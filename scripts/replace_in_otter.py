"""
Replace OTTER records with the catalog version: metadata and UVOIR photometry.

Takes the JSON files written by slsn_catalog_to_otter.py and, for each object:
  1. finds every OTTER record that is this object (the "match group"):
       - records whose name or any alias matches a catalog name (with or without the
         SN/AT prefix, spaces ignored), and
       - records within CONE_RADIUS of the catalog position (catches the same object
         under a different name, e.g. PS110awh vs PS1-10awh, and duplicates).
     Skipped and reported, with nothing written:
       - a record matches by name but is farther than MAX_NAME_SEP (probably a
         different object with a clashing name: sort it out by hand)
       - any record in the group is classified SLSN-II (any SKIP_CLASSES)
     No record found -> the catalog record is uploaded as a new object.
  2. saves every record in the group to BACKUP_DIR (your undo);
  3. builds ONE replacement record. From the catalog (replacing what OTTER had):
       default name, coordinates, redshift, classification, explosion and peak
       dates, all UVOIR photometry, the filters and the reference list.
     Kept from the old record(s), because the catalog doesn't have them:
       - aliases the catalog doesn't list (e.g. survey names like ZTF18...)
       - photometry whose obs_type is in KEEP_OBS_TYPES (radio, X-ray), with its
         filters and references
       - date types the catalog doesn't have (e.g. discovery date)
       - the host, if the catalog has none
     Dropped: old UVOIR photometry, old coordinates, old distances (including the
     luminosity/comoving distances derived from redshift), old classifications.
  4. validates it and prints an old -> new summary (also saved to BACKUP_DIR);
  5. only if DRY_RUN = False:
       - writes the replacement over the "primary" record of the group (same _key):
         the name match closest to the catalog position, else the closest record;
       - reads it back to confirm;
       - deletes the other records of the group (duplicates), now merged into it.

To undo: set RESTORE_BACKUP to a backup file path, or a list of them (the _old_*.json
files of one run), and DRY_RUN = False, then run. Each record is put back exactly as
it was, recreated with its original _key if it had been deleted.

Run it from anywhere:  python replace_in_otter.py
"""

import io
import os
import glob
import json
import datetime
import contextlib
from copy import deepcopy

import astropy.units as u
from astropy.coordinates import SkyCoord
from otter import Otter
from otter.schema import OtterSchema

# ----------------------------------------------------------------------------------
# Settings: edit these
# ----------------------------------------------------------------------------------

# Which database to write to: "local" (your Docker copy) or "production"
TARGET = "production"

TARGETS = {
    "local": dict(
        url="http://localhost:8529",
        username="root",
        password=os.environ.get("ARANGO_ROOT_PASSWORD"),
    ),
    "production": dict(
        url=os.environ.get("ARANGO_URL"),
        username="vetting-user",
        password=os.environ.get("VETTING_PASSWORD"),
    ),
}

# True: only report what would change. False: write to the database.
DRY_RUN = False

# Paths are relative to this script's folder (otter/scripts), so it runs from anywhere
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))  # .../astro-otter

# Folder with the JSON files from slsn_catalog_to_otter.py (its OUTPUT_DIR)
JSON_DIR = os.path.join(ROOT, "slsn-otter-json")

# Which files to process, by default_name (e.g. "SN2018lfe"). None = every JSON file.
NAMES = None

# Backups of the old records and the change reports go here
BACKUP_DIR = os.path.join(ROOT, "slsn-otter-backups")

# Photometry from the old record(s) that is kept (everything else is replaced)
KEEP_OBS_TYPES = ("radio", "xray")

# Position matching (arcsec). Records within CONE_RADIUS of the catalog position are
# the same object (merged). A record that matches by name but is farther than
# MAX_NAME_SEP stops that object instead.
CONE_RADIUS = 3.0
MAX_NAME_SEP = 11.0

# If any matched record's classification starts with one of these, skip the object
SKIP_CLASSES = ("SLSN-II",)

# Put records back from backups: a backup file path or a list of them (with
# DRY_RUN = False). Leave as None for a normal run.
RESTORE_BACKUP = None

# ----------------------------------------------------------------------------------


def connect():
    cfg = TARGETS[TARGET]
    if not cfg["url"] or not cfg["password"]:
        raise SystemExit(
            f"URL or password for TARGET={TARGET!r} not set (check ~/.zshrc)"
        )
    # Otter() prints the password it logs in with; keep it off the screen
    with contextlib.redirect_stdout(io.StringIO()):
        db = Otter(url=cfg["url"], username=cfg["username"], password=cfg["password"])
    return db


def as_list(v):
    return v if isinstance(v, list) else [v]


def name_variants(values):
    out = set()
    for v in values:
        v = v.replace(" ", "").replace("-", "")
        out.add(v)
        for pre in ("SN", "AT"):
            if v.startswith(pre) and v[2:3].isdigit():
                bare = v[2:]
                out.update({bare, "SN" + bare, "AT" + bare})
        if v[:4].isdigit():
            out.update({"SN" + v, "AT" + v})
    return sorted(out)


def name_matches(db, new):
    names = name_variants([a["value"] for a in new["name"]["alias"]])
    query = """
    FOR t IN transients
        FILTER LENGTH(INTERSECTION(
            FOR a IN t.name.alias
                RETURN SUBSTITUTE(SUBSTITUTE(a.value, " ", ""), "-", ""),
            @names)) > 0
        RETURN t
    """
    return list(db.AQLQuery(query, bindVars={"names": names}, rawResults=True))


def to_skycoord(c):
    """SkyCoord from an OTTER coordinate entry (degrees or sexagesimal)."""
    unit = c.get("ra_units", "deg")
    ra_unit = u.hourangle if unit in ("hour", "hourangle", "h") else u.deg
    if isinstance(c["ra"], str) and ":" in c["ra"]:
        ra_unit = u.hourangle
    return SkyCoord(c["ra"], c["dec"], unit=(ra_unit, u.deg))


def position(t):
    """Position of a record: _ra/_dec if the database added them, else the first
    coordinate entry. None if neither can be read."""
    if "_ra" in t and "_dec" in t:
        return SkyCoord(t["_ra"], t["_dec"], unit="deg")
    try:
        return to_skycoord(t["coordinate"][0])
    except Exception:
        return None


def separation(t, coord):
    """Separation in arcsec between a record and coord (None if unknown)."""
    pos = position(t)
    return None if pos is None else float(pos.separation(coord).arcsec)


def sep_or_far(t, coord):
    """Separation in arcsec, or 1e9 if unknown (an exact 0.0 stays 0.0)."""
    sep = separation(t, coord)
    return 1e9 if sep is None else sep


def cone_matches(db, coord, radius):
    """Records within radius (arcsec) of coord."""
    sep = radius / 3600
    query = """
    FOR t IN transients
        FILTER t._dec >= @dmin AND t._dec <= @dmax
        LET dra = ABS(t._ra - @ra)
        FILTER MIN([dra, 360 - dra]) * COS(RADIANS(@dec)) <= @sep
        RETURN t
    """
    bind = {
        "ra": coord.ra.deg,
        "dec": coord.dec.deg,
        "sep": sep,
        "dmin": coord.dec.deg - sep,
        "dmax": coord.dec.deg + sep,
    }
    found = list(db.AQLQuery(query, bindVars=bind, rawResults=True))
    return [t for t in found if sep_or_far(t, coord) <= radius]


def describe(t, coord):
    sep = separation(t, coord)
    where = f'{sep:.2f}"' if sep is not None else "position unknown"
    return f"_key {t['_key']} ({t['name']['default_name']}, {where})"


def check_json_files(paths):
    """Stop before touching the database if two JSON files describe the same object
    (e.g. a stale PS110ahf.json next to PS1-10ahf.json), judged by shared names
    (spaces/hyphens and SN/AT prefixes ignored)."""
    owner = {}
    clashes = []
    for path in paths:
        with open(path) as f:
            rec = json.load(f)
        fname = os.path.basename(path)
        for v in name_variants([a["value"] for a in rec["name"]["alias"]]):
            if v in owner and owner[v] != fname:
                clashes.append(f"{owner[v]} and {fname} (both called {v})")
            owner.setdefault(v, fname)
    if clashes:
        raise SystemExit(
            "These JSON files describe the same object; delete the stale one(s) "
            "and run again:\n  " + "\n  ".join(sorted(set(clashes)))
        )
    print(f"{len(paths)} JSON files to process, no duplicate objects among them.\n")


def find_group(db, new):
    """Return (records of this object, primary first; skip reason or None)."""
    coord = to_skycoord(new["coordinate"][0])
    by_name = name_matches(db, new)
    nearby = cone_matches(db, coord, CONE_RADIUS)

    far = [t for t in by_name if sep_or_far(t, coord) > MAX_NAME_SEP]
    if far:
        return [], (
            "matches by name but too far from the catalog position "
            f'(> MAX_NAME_SEP = {MAX_NAME_SEP}"): '
            + "; ".join(describe(t, coord) for t in far)
        )

    group = {t["_key"]: t for t in by_name + nearby}
    name_keys = {t["_key"] for t in by_name}
    # primary: a name match if there is one, then the closest
    records = sorted(
        group.values(),
        key=lambda t: (t["_key"] not in name_keys, sep_or_far(t, coord)),
    )

    for t in records:
        classes = [
            c["object_class"] for c in t.get("classification", {}).get("value", [])
        ]
        if any(c.startswith(SKIP_CLASSES) for c in classes):
            return [], f"{describe(t, coord)} is classified {classes}"
    return records, None


def build_replacement(olds, new):
    """Merge the catalog record with what is kept from the old records.
    Return (record, problems). olds[0] is the primary (its _key is kept)."""
    problems = []
    merged = deepcopy(new)

    # aliases the catalog doesn't have
    have = {a["value"].replace(" ", "") for a in merged["name"]["alias"]}
    for old in olds:
        for a in old.get("name", {}).get("alias", []):
            v = a["value"].replace(" ", "")
            if v not in have:
                merged["name"]["alias"].append(a)
                have.add(v)

    # photometry: keep non-UVOIR blocks (identical blocks in duplicates only once)
    kept_phot, seen = [], set()
    for old in olds:
        for i, p in enumerate(old.get("photometry", [])):
            types = set(as_list(p.get("obs_type")))
            if types and types <= set(KEEP_OBS_TYPES):
                sig = json.dumps(p, sort_keys=True)
                if sig not in seen:
                    seen.add(sig)
                    kept_phot.append(p)
            elif types & set(KEEP_OBS_TYPES):
                problems.append(
                    f"_key {old['_key']} photometry block {i} mixes {sorted(types)}; "
                    "split it by hand first"
                )
    if kept_phot:
        merged.setdefault("photometry", []).extend(kept_phot)

    # filters needed by the kept photometry
    kept_keys = {k for p in kept_phot for k in as_list(p["filter_key"])}
    filters = {f["filter_key"]: f for f in merged.get("filter_alias", [])}
    for old in olds:
        for f in old.get("filter_alias", []):
            k = f["filter_key"]
            if k not in kept_keys:
                continue
            if k in filters and filters[k] != f:
                problems.append(f"filter_key {k!r} defined differently in two records")
            elif k not in filters:
                merged.setdefault("filter_alias", []).append(f)
                filters[k] = f

    # date types the catalog doesn't have (e.g. discovery), each value once
    new_types = {d["date_type"] for d in merged.get("date_reference", [])}
    seen_dates = set()
    for old in olds:
        for d in old.get("date_reference", []):
            sig = (d.get("date_type"), str(d.get("value")))
            if d.get("date_type") not in new_types and sig not in seen_dates:
                merged.setdefault("date_reference", []).append(d)
                seen_dates.add(sig)

    # host: the first old one, if the catalog has none
    if "host" not in merged:
        for old in olds:
            if "host" in old:
                merged["host"] = old["host"]
                break

    # references needed by whatever was kept from the old records
    needed = set()
    for a in merged["name"]["alias"]:
        needed.update(as_list(a.get("reference", [])))
    for p in kept_phot:
        needed.update(as_list(p["reference"]))
    for d in merged.get("date_reference", []):
        needed.update(as_list(d.get("reference", [])))
    for h in as_list(merged.get("host", [])):
        if isinstance(h, dict):
            needed.update(as_list(h.get("reference", [])))
    have_refs = {r["name"] for r in merged["reference_alias"]}
    for old in olds:
        for r in old.get("reference_alias", []):
            if r["name"] in needed and r["name"] not in have_refs:
                merged["reference_alias"].append(r)
                have_refs.add(r["name"])
    missing = needed - have_refs
    if missing:
        problems.append(
            f"references used but not in reference_alias: {sorted(missing)}"
        )

    # keep the primary's database identity so the upload replaces it in place
    merged["_key"] = olds[0]["_key"]
    merged["_id"] = olds[0]["_id"]
    return merged, problems


def summary(t):
    """Short, comparable description of a record, one line per item."""
    if t is None:
        return []
    out = []
    out.append(f"name      {t['name']['default_name']}")
    for a in t["name"].get("alias", []):
        out.append(f"alias     {a['value']}")
    for c in t.get("coordinate", []):
        out.append(
            f"coord     {c.get('ra')} {c.get('dec')} ({c.get('ra_units')}) "
            f"{c.get('reference')}"
        )
    for d in t.get("distance", []):
        out.append(
            f"distance  {d.get('distance_type')} = {d.get('value')} "
            f"{d.get('unit', '')} {d.get('reference')}"
        )
    for c in t.get("classification", {}).get("value", []):
        out.append(
            f"class     {c['object_class']} conf={c['confidence']} {c.get('reference')}"
        )
    for d in t.get("date_reference", []):
        out.append(
            f"date      {d.get('date_type')} = {d.get('value')} "
            f"({d.get('date_format')}) {d.get('reference')}"
        )
    for p in t.get("photometry", []):
        n = len(as_list(p["raw"]))
        n_ul = sum(1 for x in as_list(p.get("upperlimit", False)) if x)
        keys = sorted(set(as_list(p["filter_key"])))
        types = sorted(set(as_list(p.get("obs_type"))))
        out.append(
            f"phot      {as_list(p['reference'])} {p.get('telescope', '')} {types} "
            f"{n} pts ({n_ul} UL) {keys}"
        )
    for f in t.get("filter_alias", []):
        out.append(f"filter    {f['filter_key']}")
    for r in t.get("reference_alias", []):
        out.append(f"ref       {r['name']}  ({r.get('human_readable_name')})")
    if "host" in t:
        out.append(f"host      {t['host']}")
    return out


def diff_text(olds, new):
    """Lines removed (-), added (+) and unchanged, old = all records of the group."""
    a = [line for old in olds for line in summary(old)]
    b = summary(new)
    lines = []
    for line in dict.fromkeys(a):
        if line not in b:
            lines.append("  - " + line)
    for line in b:
        if line not in a:
            lines.append("  + " + line)
    for line in b:
        if line in a:
            lines.append("    " + line)
    return "\n".join(lines)


def n_points(t):
    return sum(len(as_list(p["raw"])) for p in t.get("photometry", []))


def clean_for_upload(t):
    t = deepcopy(t)
    for k in ("_rev", "_ra", "_dec"):
        t.pop(k, None)
    return t


def exists(db, key):
    query = "RETURN DOCUMENT(CONCAT('transients/', @key)) != null"
    return list(db.AQLQuery(query, bindVars={"key": key}, rawResults=True))[0]


def delete(db, key):
    db.AQLQuery("REMOVE @key IN transients", bindVars={"key": key})


def restore(db):
    paths = RESTORE_BACKUP if isinstance(RESTORE_BACKUP, list) else [RESTORE_BACKUP]
    for path in paths:
        with open(path) as f:
            old = json.load(f)
        here = exists(db, old["_key"])
        what = "overwrite it" if here else "recreate it (it was deleted)"
        print(f"{old['name']['default_name']} (_key {old['_key']}) from {path}: {what}")
        if DRY_RUN:
            continue
        # written as-is (no validation: some old records don't pass the schema).
        # With _id pyArango PUTs over the existing document; without it, it POSTs a
        # new document with the same _key.
        doc = clean_for_upload(old)
        if not here:
            doc.pop("_id", None)
        db["transients"].createDocument(doc).save()
        print("    restored.")
    if DRY_RUN:
        print("DRY_RUN = True: nothing written. Set DRY_RUN = False to restore.")


def main():
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    os.makedirs(BACKUP_DIR, exist_ok=True)
    db = connect()
    print(f"Connected to {TARGET} ({TARGETS[TARGET]['url']}). DRY_RUN = {DRY_RUN}\n")

    if RESTORE_BACKUP:
        restore(db)
        return

    if NAMES is None:
        paths = sorted(glob.glob(os.path.join(JSON_DIR, "*.json")))
    else:
        paths = [os.path.join(JSON_DIR, f"{n}.json") for n in NAMES]
    check_json_files(paths)

    counts = {"replaced": 0, "merged": 0, "new": 0, "skipped": 0}
    for path in paths:
        with open(path) as f:
            new = json.load(f)
        name = new["name"]["default_name"]
        coord = to_skycoord(new["coordinate"][0])
        print("=" * 80)

        olds, skip = find_group(db, new)
        if skip:
            print(f"SKIPPED {name}: {skip}")
            counts["skipped"] += 1
            continue

        if not olds:
            merged, problems = deepcopy(new), []
            print(f"{name}: not in OTTER by name or position -> new record")
        else:
            merged, problems = build_replacement(olds, new)
            print(f"{name}: replaces {describe(olds[0], coord)}")
            for t in olds[1:]:
                print(f"    + merges and deletes duplicate {describe(t, coord)}")

        try:
            OtterSchema.model_validate(clean_for_upload(merged))
        except Exception as e:
            problems.append(f"OTTER schema: {e}")
        if problems:
            print(f"SKIPPED {name}:")
            for p in problems:
                print(f"    - {p}")
            counts["skipped"] += 1
            continue

        report = diff_text(olds, merged)
        print(report)
        n_old = sum(n_points(t) for t in olds)
        print(f"\n  photometry points: {n_old} -> {n_points(merged)}")

        base = os.path.join(BACKUP_DIR, f"{name}_{TARGET}_{stamp}")
        for t in olds:
            with open(f"{base}_old_{t['_key']}.json", "w") as f:
                json.dump(t, f, indent=2)
        with open(base + "_new.json", "w") as f:
            json.dump(clean_for_upload(merged), f, indent=2)
        with open(base + "_changes.txt", "w") as f:
            f.write(report + "\n")
        print(f"  saved {base}_*")

        kind = "new" if not olds else ("merged" if len(olds) > 1 else "replaced")
        counts[kind] += 1
        if DRY_RUN:
            print("  DRY_RUN = True: nothing written.")
            continue

        doc = db.upload(clean_for_upload(merged), collection="transients")
        check = db["transients"].fetchDocument(doc._key, rawResults=True)
        ok = n_points(check) == n_points(merged)
        print(
            f"  WRITTEN: _key {doc._key}; read back {n_points(check)} points "
            f"({'OK' if ok else 'MISMATCH, check it'})"
        )
        if not ok:
            print("  duplicates NOT deleted because the read-back didn't match")
            continue
        for t in olds[1:]:
            delete(db, t["_key"])
            print(f"  DELETED duplicate _key {t['_key']} (backup saved)")

    print("=" * 80)
    print(
        f"{counts['replaced']} replaced, {counts['merged']} replaced with duplicates "
        f"merged in, {counts['new']} new, {counts['skipped']} skipped"
    )
    if DRY_RUN:
        print("Dry run finished. Read the changes above, then set DRY_RUN = False.")


if __name__ == "__main__":
    main()
