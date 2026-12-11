import glob
import os
import pandas as pd
from common import DATASET, LOAD_PROXY, load_master

# summary of the sensitivity tests (03_sensitivity.sh): for each test, each bird's FROH on the test chromosomes for ROH of at least 0.3, 1
# and 5 Mb, and the mean of the high coverage vs the imputed birds of each group, over all years and over the early years only (first year
# <= EARLY_YEAR, before outcrossing increased, when coverage is not confounded with the birds' age); the 2022 birds with and without their
# uncertain genotypes; and the chrZ of the same males, high coverage vs imputed
OUT = f"{LOAD_PROXY}/sensitivity"
FAI = "/local/storage/reference_small_tree_finch/small_tree_finch_genome.fna.fai"
HIGH_COV = "/local/storage/unphased_reference_panel/samples.txt"
CHROMS = ["chr1A", "chr5", "chr6", "chr7"]
MIN_LENGTHS = {"FROH_0.3Mb": 0.3e6, "FROH_1Mb": 1e6, "FROH_5Mb": 5e6}
GROUPS = ["fortis", "scandens", "hybrid", "B line", "Big Birds"]
EARLY_YEAR = 1991
TESTS = {"gt30 (baseline)": f"{LOAD_PROXY}/roh_bcftools/gt30/per_chrom", "gt20": f"{OUT}/gt20", "gt15": f"{OUT}/gt15", "gt10": f"{OUT}/gt10", "info90": f"{OUT}/info90",
         "info90_maf05": f"{OUT}/info90_maf05"}

length = pd.read_csv(FAI, sep="\t", header=None, index_col=0)[1]


def read_roh(paths):
    """The RG lines (one per ROH) of bcftools roh output files."""
    rows = [line.rstrip("\n").split("\t")[1:] for path in paths for line in open(path) if line.startswith("RG")]
    roh = pd.DataFrame(rows, columns=["sample", "chrom", "start", "end", "length", "n_markers", "quality"])
    return roh.astype({"start": int, "end": int, "length": int, "n_markers": int, "quality": float})


def froh(roh, birds, total_length):
    """Each bird's fraction of total_length in ROH of at least each of MIN_LENGTHS (0 for birds without any)."""
    return pd.DataFrame({name: roh[roh["length"] >= min_len].groupby("sample")["length"].sum().reindex(birds).fillna(0) / total_length
                         for name, min_len in MIN_LENGTHS.items()})


birds = pd.read_csv(f"{DATASET}/birds.txt", header=None)[0].tolist()
info = load_master().set_index("meaningful.unique").reindex(birds)
high_cov = {line.strip() for line in open(HIGH_COV)}
coverage = pd.Series(["high coverage" if b in high_cov else "imputed" for b in birds], index=birds)

# ---------------- autosomal tests: high coverage vs imputed birds of each group ----------------
test_length = length[CHROMS].sum()
per_bird = pd.concat({test: froh(read_roh([f"{path}/{c}.txt" for c in CHROMS]), birds, test_length) for test, path in TESTS.items()},
                     names=["test", "ind"]).reset_index()
per_bird["group"], per_bird["coverage"] = per_bird["ind"].map(info["Species"]), per_bird["ind"].map(coverage)
per_bird["early"] = per_bird["ind"].map(info["year"]) <= EARLY_YEAR
per_bird = per_bird[per_bird["group"].isin(GROUPS)]
per_bird.to_csv(f"{OUT}/per_bird_autosomes.tsv", sep="\t", index=False)

long = per_bird.melt(id_vars=["test", "ind", "group", "coverage", "early"], value_vars=list(MIN_LENGTHS), var_name="min_length", value_name="FROH")
for era, subset in [("all years", long), (f"first year <= {EARLY_YEAR}", long[long["early"]])]:
    n = subset[subset["test"] == "gt30 (baseline)"].drop_duplicates("ind").groupby(["group", "coverage"]).size().unstack(fill_value=0)
    means = subset.groupby(["min_length", "test", "group", "coverage"])["FROH"].mean().unstack(["group", "coverage"])
    means = means.reindex(columns=[(g, c) for g in GROUPS for c in ["high coverage", "imputed"] if (g, c) in means.columns])
    print(f"\n===== mean FROH on {', '.join(CHROMS)}, {era} =====")
    print("birds:", {g: dict(n.loc[g]) for g in n.index})
    print(means.round(3).to_string())
    means.to_csv(f"{OUT}/summary_autosomes_{'all' if era == 'all years' else 'early'}.tsv", sep="\t")

# ---------------- 2022 birds: with vs without their uncertain genotypes ----------------
birds_2022 = pd.read_csv(f"{OUT}/birds_2022.txt", header=None)[0].tolist()
baseline = froh(read_roh([f"{TESTS['gt30 (baseline)']}/{c}.txt" for c in CHROMS]), birds_2022, test_length)
masked = froh(read_roh([f"{OUT}/gp90_2022/{c}.txt" for c in CHROMS]), birds_2022, test_length)
gp = pd.concat({"all genotypes": baseline.mean(), "uncertain genotypes masked": masked.mean()}, axis=1).T
print(f"\n===== {len(birds_2022)} birds sequenced in 2022: mean FROH on {', '.join(CHROMS)} =====")
print(gp.round(3).to_string())
filled = sum(int(line.split()[1]) for path in glob.glob(f"{OUT}/gp90_2022/*.log") for line in open(path) if line.startswith("Filled"))
n_sites = sum(sum(1 for _ in open(f"{OUT}/gp90_2022/{c}.sites")) for c in CHROMS)
print(f"masked: {filled / (2 * n_sites * len(birds_2022)):.2%} of the alleles")
gp.to_csv(f"{OUT}/summary_gp90_2022.tsv", sep="\t")

# ---------------- chrZ of the same males, high coverage vs imputed ----------------
z_roh = read_roh([f"{OUT}/chrZ/roh.txt"])
males = pd.read_csv(f"{OUT}/chrZ_males.txt", header=None)[0].tolist()
z = pd.concat({"high coverage": froh(z_roh, males, length["chrZ"]),
               "imputed": froh(z_roh, [f"{m}_imputed" for m in males], length["chrZ"]).set_axis(males)}, axis=1)
z.insert(0, "group", z.index.map(info["Species"]))
print(f"\n===== chrZ of {len(males)} males, both versions of the same bird (FROH of the whole chrZ) =====")
print(z.round(3).to_string())
print(z.drop(columns="group").mean().round(3).to_string())
z.to_csv(f"{OUT}/summary_chrZ.tsv", sep="\t")
