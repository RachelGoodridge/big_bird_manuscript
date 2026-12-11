import pandas as pd
from common import DATASET, LOAD_PROXY, load_master

# comparison of the ROH callers, genome-wide: bcftools roh --GTs-only 10 (main) and 30 (02_roh_bcftools.sh) and the plink --homozyg grid
# (04_roh_plink.sh). For each, each bird's FROH (fraction of the autosomes in ROH of at least 0.3, 1 and 5 Mb); the mean of the high coverage vs
# the imputed birds of each group, over all years and over the early years only (first year <= EARLY_YEAR, as in summarize_sensitivity.py);
# and the correlation of each method's per-bird FROH with bcftools --GTs-only 10.
FAI = "/local/storage/reference_small_tree_finch/small_tree_finch_genome.fna.fai"
HIGH_COV = "/local/storage/unphased_reference_panel/samples.txt"
OUT = f"{LOAD_PROXY}/roh_plink"
MIN_LENGTHS = {"FROH_0.3Mb": 0.3e6, "FROH_1Mb": 1e6, "FROH_5Mb": 5e6}
GROUPS = ["fortis", "scandens", "hybrid", "B line", "Big Birds"]
EARLY_YEAR = 1991
MAIN = "bcftools gt10"
PLINK_RUNS = ["het0_whet1", "het0_whet3", "het3_whet1", "het3_whet3", "hetnone_whet1", "hetnone_whet3", "thin10kb_whet1", "thin10kb_whet2"]

chroms = [c.strip() for c in open(f"{LOAD_PROXY}/roh_bcftools/chroms.txt")]
genome = pd.read_csv(FAI, sep="\t", header=None, index_col=0)[1][chroms].sum()


def read_bcftools(gt):
    return pd.read_csv(f"{LOAD_PROXY}/roh_bcftools/gt{gt}/roh.tsv.gz", sep="\t", usecols=["sample", "length"])


def read_plink(run):
    hom = pd.read_csv(f"{OUT}/{run}/roh.hom", sep=r"\s+", usecols=["IID", "KB"])
    return pd.DataFrame({"sample": hom["IID"], "length": hom["KB"] * 1000})


def froh(roh, birds):
    """Each bird's fraction of the autosomes in ROH of at least each of MIN_LENGTHS (0 for birds without any)."""
    return pd.DataFrame({name: roh[roh["length"] >= min_len].groupby("sample")["length"].sum().reindex(birds).fillna(0) / genome
                         for name, min_len in MIN_LENGTHS.items()})


birds = pd.read_csv(f"{DATASET}/birds.txt", header=None)[0].tolist()
info = load_master().set_index("meaningful.unique").reindex(birds)
high_cov = {line.strip() for line in open(HIGH_COV)}

methods = {"bcftools gt10": read_bcftools(10), "bcftools gt30": read_bcftools(30)} | {f"plink {run}": read_plink(run) for run in PLINK_RUNS}
per_bird = pd.concat({m: froh(roh, birds) for m, roh in methods.items()}, names=["method", "ind"]).reset_index()
per_bird["group"] = per_bird["ind"].map(info["Species"])
per_bird["coverage"] = per_bird["ind"].map(lambda b: "high coverage" if b in high_cov else "imputed")
per_bird["early"] = per_bird["ind"].map(info["year"]) <= EARLY_YEAR

long = per_bird.melt(id_vars=["method", "ind", "group", "coverage", "early"], value_vars=list(MIN_LENGTHS), var_name="min_length",
                     value_name="FROH")
long = long[long["group"].isin(GROUPS)]
for era, subset in [("all years", long), (f"first year <= {EARLY_YEAR}", long[long["early"]])]:
    means = subset.groupby(["min_length", "method", "group", "coverage"])["FROH"].mean().unstack(["group", "coverage"])
    means = means.reindex(columns=[(g, c) for g in GROUPS for c in ["high coverage", "imputed"] if (g, c) in means.columns])
    print(f"\n===== mean FROH of the autosomes, {era} =====")
    print(means.round(3).to_string())
    means.to_csv(f"{OUT}/summary_methods_{'all' if era == 'all years' else 'early'}.tsv", sep="\t")

# per-bird agreement with the main method
wide = per_bird.pivot(index="ind", columns="method", values=list(MIN_LENGTHS))
corr = pd.DataFrame({m: {L: wide[L][m].corr(wide[L][MAIN]) for L in MIN_LENGTHS} for m in methods if m != MAIN}).T
print(f"\n===== Pearson correlation of each bird's FROH with {MAIN} (all {len(birds)} birds) =====")
print(corr.round(3).to_string())
corr.to_csv(f"{OUT}/summary_methods_correlation.tsv", sep="\t")
