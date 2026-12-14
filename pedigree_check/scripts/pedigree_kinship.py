import os
import sys
import pandas as pd

# IBIS kinship of every parent-offspring pair of the union pedigree (build_pedigree.py) whose two birds were both in the IBIS run, written to
# pedigree_check/data/pedigree_kinship.tsv. Each pair is one parent of one offspring, labeled by what the pedigree says it is:
#   biological   the bio_father / bio_mother (the nest parent unless an extra-pair father / egg-dumping mother is recorded): expected 1st degree
#   nest only    a nest parent recorded as not the biological parent (extra-pair offspring, egg dumping): not expected to be 1st degree
#   other        named only in other_father / other_mother (the fam file disagrees with the database, uncertain bands)
PEDIGREE_CHECK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, f"{os.path.dirname(PEDIGREE_CHECK)}/figures_ibis/scripts")
from common import IBIS, degree_cutoffs  # noqa: E402

PEDIGREE = f"{PEDIGREE_CHECK}/data/pedigree_union_all_sources.tsv"
OUT = f"{PEDIGREE_CHECK}/data/pedigree_kinship.tsv"

pedigree = pd.read_csv(PEDIGREE, sep="\t", dtype=str)
ibis_birds = set(pd.read_csv(f"{IBIS}/dataset/Daphne_birds_for_ibis.txt", header=None, dtype=str)[0])

pairs = []
for _, r in pedigree.iterrows():
    for role in ["father", "mother"]:
        bio, nest = r[f"bio_{role}"], r[f"nest_{role}"]
        others = r[f"other_{role}"].split(";") if pd.notna(r[f"other_{role}"]) else []
        labeled = {}
        for parent, label in [(bio, "biological"), (nest, "nest only")] + [(o, "other") for o in others]:
            if pd.notna(parent) and parent not in labeled:
                labeled[parent] = label
        pairs += [{"offspring": r["offspring"], "parent": p, "role": role, "relationship": label} for p, label in labeled.items()]
pairs = pd.DataFrame(pairs)
pairs["both_in_ibis"] = pairs["offspring"].isin(ibis_birds) & pairs["parent"].isin(ibis_birds)
print("parent-offspring pairs:", pairs.groupby("relationship").size().to_dict(), "| with both birds in the IBIS run:",
      pairs[pairs["both_in_ibis"]].groupby("relationship").size().to_dict())
pairs = pairs[pairs["both_in_ibis"]].drop(columns="both_in_ibis")

coef = pd.read_csv(f"{IBIS}/output/finches.coef", sep="\t", dtype={"Individual1": str, "Individual2": str})
cutoffs = degree_cutoffs(coef, range(1, 5))
coef["key"] = [frozenset(k) for k in zip(coef["Individual1"], coef["Individual2"])]
pairs["key"] = [frozenset(k) for k in zip(pairs["offspring"], pairs["parent"])]
pairs = pairs.merge(coef[coef["key"].isin(set(pairs["key"]))][["key", "Kinship_Coefficient", "Degree"]], on="key", how="left")
assert pairs["Kinship_Coefficient"].notna().all(), "a pair of IBIS birds is missing from finches.coef"
pairs.drop(columns="key").to_csv(OUT, sep="\t", index=False)
pd.Series(cutoffs, index=[f"{d}/{d + 1}" for d in range(1, 5)], name="kinship").to_csv(f"{PEDIGREE_CHECK}/data/degree_cutoffs.tsv", sep="\t")

print("degree cutoffs (1st/2nd, 2nd/3rd, ...):", [round(c, 4) for c in cutoffs])
pairs["called"] = pairs["Degree"].map(lambda d: "unrelated" if d < 0 else f"degree {d}")
print(pd.crosstab([pairs["relationship"], pairs["role"]], pairs["called"], margins=True).to_string())
print(pairs.groupby("relationship")["Kinship_Coefficient"].describe().round(3).T.to_string())
