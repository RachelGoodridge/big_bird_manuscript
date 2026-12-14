import os
import re
import pandas as pd

# The union of every source of Daphne parentage, one row per offspring, written to OUT (a new file; never overwritten):
#   nest_father / nest_mother   the social parents at the nest: social.father / mother in the master database, else nest.social.father /
#                               nest.social.mother, else the fam file's father / mother
#   bio_father                  the extra-pair father (EP.father, else nest.biofather) if known; blank if extra-pair paternity was found but the
#                               father is unknown (EP.father "yes but unknown", nest.biofather 9000); otherwise the nest father
#   bio_mother                  nest.biomother if known (egg dumping); blank if it is 9000 (unknown); otherwise the nest mother
#   other_father / other_mother every other parent named by any source for that offspring, separated by ";": a second social entry that
#                               disagrees with the first, bands marked uncertain with "?", a second extra-pair father, the fam file's parent
#                               when it is neither the nest nor the bio parent (a short number in nest.social.* that is the end of the
#                               social parent's band, e.g. "102" beside 6102, may be the same bird written short, but is listed here as
#                               recorded)
#   notes                       where every parent that is not simply the database's social / bio parent came from (each other_* entry, nest
#                               parents taken from the fam file, bio parents marked "?"),
#                               and bands that match several sampled birds. Not noted, as the table shows them: a blank bio parent
#                               (recorded as unknown) and a bare band number (matches no sampled bird)
# Parents are the birds' IDs (meaningful.unique) where the band is the number a Daphne bird's ID ends with, or its TubeNum, for exactly one
# bird; otherwise the band number as recorded (most likely a parent never sampled). NUM.07 and AltNum.08 are not used: they hold short codes
# and other numbers that can match an unrelated bird (the database's own notes call matches through them possibly incorrect). Unknown codes
# (0, 9000, 9999, "yes but unknown") are left blank.
DATABASE = "/local/storage/all_birds_highcov_lowcov/Finch_Database_V2.csv"
FAM = "/local/storage/Daphne_traits/all_finch_fams_V2_trios.fam"
TRIOS = "/local/storage/Daphne_traits/seq_fams_pedigree_trios.csv"  # every trio here is also in FAM (checked below)
OUT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "pedigree_union_all_sources.tsv"))
UNKNOWN = {"", "0", "9000", "9999", "yes but unknown"}
COLUMNS = ["offspring", "nest_father", "bio_father", "other_father", "nest_mother", "bio_mother", "other_mother", "notes"]
SOCIAL = {"father": ["social.father", "nest.social.father"], "mother": ["mother", "nest.social.mother"]}
BIO = {"father": ["EP.father", "nest.biofather"], "mother": ["nest.biomother"]}

db = pd.read_csv(DATABASE, low_memory=False, dtype=str)
db = db[db["meaningful.unique"].str.contains("Dap", na=False)]
PARENT_COLUMNS = SOCIAL["father"] + SOCIAL["mother"] + BIO["father"] + BIO["mother"]
# a bird's rows never disagree on a parent, but some rows leave the parents blank: take each parent from whichever row has it
assert (db.groupby("meaningful.unique")[PARENT_COLUMNS].nunique() <= 1).all().all(), "a bird's rows disagree on a parent"
db_parents = db.groupby("meaningful.unique")[PARENT_COLUMNS].first()
db = db.drop_duplicates("meaningful.unique")  # bands are matched against each bird's first row, as before
db[PARENT_COLUMNS] = db_parents.reindex(db["meaningful.unique"]).values
band_birds = {}  # column -> band -> the Daphne birds holding it there
for column, values in {"ID": db["meaningful.unique"].str.extract(r"Dap(\d+)$")[0], "TubeNum": db["TubeNum"]}.items():
    numbers = values.astype(str).str.strip().str.replace(r"\.0$", "", regex=True)
    ok = numbers.str.fullmatch(r"\d+") & ~numbers.isin(UNKNOWN)
    band_birds[column] = db.loc[ok, "meaningful.unique"].groupby(numbers[ok]).agg(lambda s: sorted(set(s)))
match_log = []  # (band, how it was matched)


def find_bird(band):
    """The bird ID for a band number (None if none or several) and how it was found ("ID", "TubeNum", "ambiguous ..." or "unmatched")."""
    for column, lookup in band_birds.items():
        birds = lookup.get(band)
        if birds is not None:
            return (birds[0], column) if len(birds) == 1 else (None, f"ambiguous ({column} of {', '.join(birds)})")
    return None, "unmatched"


def parse(value, column):
    """A parent entry of the database -> (ID or band, flag, column): flag "unknown" for unknown codes, "uncertain" for bands marked "?"."""
    if pd.isna(value):
        return None, None, column
    v = re.sub(r"\.0$", "", str(value).strip())
    if v in UNKNOWN:
        return None, "unknown", column
    uncertain = v.endswith("?")
    v = v.rstrip("?").strip()
    bird, how = find_bird(v)
    match_log.append((v, how))
    return (bird or v), ("uncertain" if uncertain else None), column


fam = pd.read_csv(FAM, sep=r"\s+", header=None, names=["fid", "iid", "father", "mother", "sex"], dtype=str).set_index("iid")
fam = fam[["father", "mother"]].where(fam[["father", "mother"]] != "0")
trios = pd.read_csv(TRIOS, dtype=str)
fam_pairs = {(o, p) for o, r in fam.iterrows() for p in r.dropna()}
assert all((r["offspring"], r[p]) in fam_pairs for _, r in trios.iterrows() for p in ["parent1", "parent2"]), "a trio of TRIOS is not in FAM"

db = db.set_index("meaningful.unique")
rows = []
for o in sorted(set(db.index) | set(fam.index)):
    d = db.loc[o] if o in db.index else pd.Series(dtype=str)
    f = fam.loc[o] if o in fam.index else pd.Series({"father": None, "mother": None})
    row, notes, start = {"offspring": o}, [], len(match_log)
    for role in ["father", "mother"]:
        other = []  # (parent, where it came from)
        # nest parent: the first known social entry, else the fam file's
        social = [parse(d.get(c), c) for c in SOCIAL[role]]
        known = [(p, c) for p, flag, c in social if p and flag != "uncertain"]
        if known:
            nest, nest_src = known[0]
        elif pd.notna(f[role]):
            nest, nest_src = f[role], "fam file"
            notes.append(f"nest_{role} {nest} from fam file")
        else:
            nest, nest_src = None, None
        # a second social entry that disagrees (including short numbers such as nest.social.father "102" beside social.father 6102,
        # possibly the same bird written short, which is not assumed)
        other += [(p, c) for p, c in known[1:] if p != nest]
        other += [(p, f"{c} (marked ?)") for p, flag, c in social if flag == "uncertain"]
        # bio parent: the known extra-pair / egg-dumping parent; blank if it is known not to be the nest parent but unidentified
        bio_entries = [parse(d.get(c), c) for c in BIO[role]]
        bio_known = [(p, c) for p, flag, c in bio_entries if p and flag != "uncertain"]
        bio_uncertain = [(p, f"{c} (marked ?)") for p, flag, c in bio_entries if flag == "uncertain"]
        if bio_known:
            bio = bio_known[0][0]
            other += [(p, c) for p, c in bio_known[1:] if p != bio]
        elif bio_uncertain or any(flag == "unknown" for _, flag, _ in bio_entries):
            bio = None
            if bio_uncertain:  # a blank bio parent with no note means it is recorded as unknown
                notes.append(f"biological {role} uncertain")
        else:
            bio = nest
        other += bio_uncertain
        # the fam file's parent, if it is neither
        if pd.notna(f[role]) and f[role] not in (nest, bio):
            other.append((f[role], "fam file"))
        sources = {}  # other parent -> the columns naming it (one note per parent)
        for p, c in other:
            if p and p not in (nest, bio):
                sources.setdefault(p, []).append(c)
        for p, cs in sources.items():
            notes.append(f"other_{role} {p} from {', '.join(dict.fromkeys(cs))} (nest_{role} {nest if nest else 'blank'}"
                         f"{' from ' + nest_src if nest_src else ''})")
        row.update({f"nest_{role}": nest, f"bio_{role}": bio, f"other_{role}": ";".join(sources) or None})
    # bands that match several sampled birds (a bare band number with no note matches no sampled bird)
    for band, how in dict.fromkeys(match_log[start:]):
        if how.startswith("ambiguous"):
            notes.append(f"band {band} {how}")
    row["notes"] = "; ".join(notes) or None
    if any(row[c] for c in COLUMNS[1:7]):
        rows.append(row)

pedigree = pd.DataFrame(rows, columns=COLUMNS)
if os.path.exists(OUT):
    raise SystemExit(f"{OUT} already exists; not overwriting")
pedigree.to_csv(OUT, sep="\t", index=False)
print(f"{OUT}: {len(pedigree)} offspring")
print(pedigree[COLUMNS[1:7]].notna().sum().to_string())
log = pd.DataFrame(list(dict.fromkeys(match_log)), columns=["band", "how"]).drop_duplicates("band")
print("parent bands matched by:", log["how"].str.replace(r" \(.*", "", regex=True).value_counts().to_dict())
print("ambiguous:", log[log["how"].str.startswith("ambiguous")].values.tolist())
for role in ["father", "mother"]:
    print(f"other_{role} used in {pedigree[f'other_{role}'].notna().sum()} rows")
# every other_* entry has a note naming its source
noted = all(f"other_{role} {p} from" in str(r["notes"]) for _, r in pedigree.iterrows() for role in ["father", "mother"]
            if pd.notna(r[f"other_{role}"]) for p in r[f"other_{role}"].split(";"))
print("every other_* entry noted:", noted)
# nothing lost: every parent named by the fam file appears somewhere in the offspring's row
named = pedigree.set_index("offspring")[COLUMNS[1:7]].apply(lambda r: {x for v in r.dropna() for x in str(v).split(";")}, axis=1)
print("fam parent-offspring pairs missing from the union:", sum(p not in named.get(o, set()) for o, p in fam_pairs))
