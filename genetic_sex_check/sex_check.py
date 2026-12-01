import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Genetic sex from read depth (ratio of mean depth on chr4 to chrZ, cutoffs of Enbody et al. 2023), compared with genetic.sex in the
# database, for (A) the 2022 samples and (B) the 415 high coverage reference panel birds.
# 2022 samples: mean depth on a chromosome is its total depth from samtools depth (finch_genome_imputation) divided by its length.
# Reference panel: the panel VCF stores each bird's read depth (FORMAT/DP) at every variant site; mean depth on a chromosome is its DP summed
# over all of the chromosome's sites divided by the number of sites (a site with no DP counts as 0).
OUT = os.path.dirname(os.path.abspath(__file__))
DEPTH = "/SSD/reg259/finch_genome_imputation/project/results"
FAI = "/local/storage/reference_small_tree_finch/small_tree_finch_genome.fna.fai"
PANEL_VCF = "/local/storage/unphased_reference_panel/finches_sentieon_concat_SNPs_fil_setGT_PASS_BIALLELIC_ACf.vcf.gz"
DATABASE = "/local/storage/all_birds_highcov_lowcov/Finch_Database_V2.csv"
BCFTOOLS = "/programs/bcftools-1.20/bin/bcftools"
CHROMS = ["chr4", "chrZ"]  # whole chromosomes
MALE_MAX, FEMALE_MIN, MIN_DEPTH = 1.2, 1.7, 0.15  # cutoffs of Enbody et al. (2023)
GROUPS = ["Male", "Female", "Unassigned"]  # genetic sex in the database (blank = Unassigned)
COLORS = {"Male": "#1f77b4", "Female": "#d62728", "Unassigned": "#7f7f7f"}


def depth_2022():
    """Mean depth on chr4 and chrZ of each 2022 sample: total aligned bases (count x mean from samtools depth) / chromosome length."""
    depth = pd.concat([pd.read_csv(f"{DEPTH}/depth_stats_autosomes.csv"), pd.read_csv(f"{DEPTH}/depth_stats_Z.csv")])
    depth = depth[depth["chr"].isin(CHROMS)]
    bases = (depth["count"] * depth["mean"]).groupby([depth["name"], depth["chr"]]).sum().unstack()
    length = pd.read_csv(FAI, sep="\t", header=None, index_col=0)[1]
    return pd.DataFrame({f"{c}_depth": bases[c] / length[c] for c in CHROMS})


def panel_mean_depth(chrom):
    """Each panel bird's FORMAT/DP summed over every site on the chromosome, divided by the number of sites (a site with no DP counts as 0)."""
    samples = subprocess.run([BCFTOOLS, "query", "-l", PANEL_VCF], check=True, capture_output=True, text=True).stdout.split()
    awk = 'BEGIN{FS="\\t"} {for (i = 1; i <= NF; i++) if ($i != ".") s[i] += $i; n++} END{for (i = 1; i <= NF; i++) print s[i] / n}'
    out = subprocess.run(f"{BCFTOOLS} query -r {chrom} -f '[%DP\\t]\\n' {PANEL_VCF} | sed 's/\\t$//' | awk '{awk}'", shell=True,
                         check=True, capture_output=True, text=True).stdout.split()
    return pd.Series([float(v) for v in out], index=samples, name=f"{chrom}_depth")


def add_sexes(d, db):
    """The chr4:Z ratio, the sex it assigns (Unassigned between the cutoffs or with too little chr4 depth), and the database genetic sex."""
    d["chr4_to_Z"] = d["chr4_depth"] / d["chrZ_depth"]
    d["depth_sex"] = np.select([d["chr4_to_Z"] < MALE_MAX, d["chr4_to_Z"] > FEMALE_MIN], ["Male", "Female"], "Unassigned")
    d.loc[d["chr4_depth"] < MIN_DEPTH, "depth_sex"] = "Unassigned"
    d["database_genetic_sex"] = db["genetic.sex"].reindex(d.index).fillna("Unassigned")
    return d


db = pd.read_csv(DATABASE, low_memory=False).groupby("meaningful.unique")[["genetic.sex"]].first()
with ThreadPoolExecutor(len(CHROMS)) as pool:
    panel = pd.concat(pool.map(panel_mean_depth, CHROMS), axis=1)
datasets = {"2022 samples": add_sexes(depth_2022(), db), "High coverage reference panel": add_sexes(panel, db)}

for title, d in datasets.items():
    print(f"{title}: {len(d)} birds; chr4 depth {d['chr4_depth'].min():.2f}-{d['chr4_depth'].max():.2f}")
    print(pd.crosstab(d["depth_sex"], d["database_genetic_sex"], margins=True).to_string())
    print(d.groupby("database_genetic_sex")["chr4_to_Z"].agg(["min", "max"]).round(3).to_string())
    print("not assigned by read depth:")
    print(d.loc[d["depth_sex"] == "Unassigned", ["chr4_to_Z", "chr4_depth", "database_genetic_sex"]].round(3).to_string(), "\n")

# box plots: genetic sex in the database on x (and point color), chr4:Z ratio on y, with the cutoffs
rng = np.random.default_rng(1)
fig, axes = plt.subplots(1, 2, figsize=(12, 6), sharey=True)
for ax, letter, (title, d) in zip(axes, "AB", datasets.items()):
    groups = [g for g in GROUPS if (d["database_genetic_sex"] == g).any()]
    ax.boxplot([d.loc[d["database_genetic_sex"] == g, "chr4_to_Z"] for g in groups], positions=range(len(groups)), widths=0.5,
               showfliers=False, medianprops={"color": "black"})
    for i, g in enumerate(groups):
        pts = d[d["database_genetic_sex"] == g]
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(pts)), pts["chr4_to_Z"], s=12, alpha=0.6, color=COLORS[g], edgecolor="none")
    for y in (MALE_MAX, FEMALE_MIN):
        ax.axhline(y, color="grey", linestyle="--", linewidth=0.8)
    ax.set_xticks(range(len(groups)), [f"{g}\n(n = {(d['database_genetic_sex'] == g).sum()})" for g in groups])
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_xlabel("Genetic sex in the database")
    ax.set_title(title)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(-0.12, 1.04, letter, transform=ax.transAxes, fontsize=16, fontweight="bold")
axes[0].set_ylabel("Ratio of mean read depth on chr4 to chrZ")
fig.tight_layout(w_pad=3)
fig.savefig(f"{OUT}/sex_check.png", dpi=300, bbox_inches="tight")
plt.close(fig)
