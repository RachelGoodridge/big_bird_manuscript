import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Read-depth sex of the 415 high coverage birds, compared with genetic.sex in the database (which was set from this ratio on 30Nov26).
# The panel VCF stores each bird's read depth (FORMAT/DP) at every variant site; a bird's depth on a chromosome is its DP summed over all
# of the chromosome's sites divided by the number of sites (a site with no DP counts as 0), and the ratio is chr4 / chrZ.
OUT = os.path.dirname(os.path.abspath(__file__))
PANEL_VCF = "/local/storage/unphased_reference_panel/finches_sentieon_concat_SNPs_fil_setGT_PASS_BIALLELIC_ACf.vcf.gz"
DATABASE = "/local/storage/all_birds_highcov_lowcov/Finch_Database_V2.csv"
BCFTOOLS = "/programs/bcftools-1.20/bin/bcftools"
CHROMS = ["chr4", "chrZ"]  # whole chromosomes
MALE_MAX, FEMALE_MIN = 1.2, 1.7  # chr4:Z cutoffs of Enbody et al. (2023)
COLORS = {"Male": "#1f77b4", "Female": "#d62728", "missing": "#7f7f7f"}


def mean_depth(chrom):
    """Each bird's FORMAT/DP summed over every site on the chromosome, divided by the number of sites (a site with no DP counts as 0)."""
    samples = subprocess.run([BCFTOOLS, "query", "-l", PANEL_VCF], check=True, capture_output=True, text=True).stdout.split()
    awk = 'BEGIN{FS="\\t"} {for (i = 1; i <= NF; i++) if ($i != ".") s[i] += $i; n++} END{for (i = 1; i <= NF; i++) print s[i] / n}'
    out = subprocess.run(f"{BCFTOOLS} query -r {chrom} -f '[%DP\\t]\\n' {PANEL_VCF} | sed 's/\\t$//' | awk '{awk}'", shell=True,
                         check=True, capture_output=True, text=True).stdout.split()
    return pd.Series([float(v) for v in out], index=samples)


with ThreadPoolExecutor(len(CHROMS)) as pool:
    d = pd.DataFrame(dict(zip(CHROMS, pool.map(mean_depth, CHROMS)))).rename(columns=lambda c: f"{c}_depth")
d["chr4_to_Z"] = d["chr4_depth"] / d["chrZ_depth"]
d["depth_sex"] = np.select([d["chr4_to_Z"] < MALE_MAX, d["chr4_to_Z"] > FEMALE_MIN], ["Male", "Female"], "Unassigned")

db = pd.read_csv(DATABASE, low_memory=False).groupby("meaningful.unique")[["genetic.sex", "sex.consensus", "Island", "Species"]].first()
d = d.join(db.rename(columns={"genetic.sex": "database_genetic_sex", "sex.consensus": "database_sex_consensus"}))
d["agrees_with_database"] = d["depth_sex"] == d["database_genetic_sex"]
d.index.name = "bird"

print(f"{len(d)} birds")
print(pd.crosstab(d["depth_sex"], d["database_genetic_sex"].fillna("missing"), margins=True).to_string())
print(f"\nsex.consensus filled: {d['database_sex_consensus'].notna().sum()}")
print("\nbirds disagreeing with the database:")
print(d.loc[~d["agrees_with_database"], ["chr4_to_Z", "depth_sex", "database_genetic_sex", "Island"]].round(3).to_string())

# box plot: database genetic sex on x, chr4:Z ratio on y, with the cutoffs
d["database_genetic_sex"] = d["database_genetic_sex"].fillna("missing")
groups = [g for g in ["Male", "Female", "missing"] if (d["database_genetic_sex"] == g).any()]
rng = np.random.default_rng(1)
fig, ax = plt.subplots(figsize=(6, 6))
ax.boxplot([d.loc[d["database_genetic_sex"] == g, "chr4_to_Z"] for g in groups], positions=range(len(groups)), widths=0.5,
           showfliers=False, medianprops={"color": "black"})
for i, g in enumerate(groups):
    pts = d[d["database_genetic_sex"] == g]
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(pts)), pts["chr4_to_Z"], s=10, alpha=0.6, color=COLORS[g], edgecolor="none")
for y in (MALE_MAX, FEMALE_MIN):
    ax.axhline(y, color="grey", linestyle="--", linewidth=0.8)
ax.set_xticks(range(len(groups)), [f"{g}\n(n = {(d['database_genetic_sex'] == g).sum()})" for g in groups])
ax.set_xlabel("Genetic sex in the database")
ax.set_ylabel("Mean read depth on chr4 / on chrZ")
ax.set_title(f"High coverage birds (n = {len(d)})")
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(f"{OUT}/sex_check_panel.png", dpi=300, bbox_inches="tight")
plt.close(fig)
