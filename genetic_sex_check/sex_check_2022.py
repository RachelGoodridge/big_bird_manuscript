import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
DEPTH = "/SSD/reg259/finch_genome_imputation/project/results"
FAI = "/local/storage/reference_small_tree_finch/small_tree_finch_genome.fna.fai"
DATABASE = "/local/storage/all_birds_highcov_lowcov/Finch_Database_V2.csv"
MALE_MAX, FEMALE_MIN, MIN_DEPTH = 1.2, 1.7, 0.15  # cutoffs of Enbody et al. (2023)

# total aligned bases on chr4 and chrZ per sample
depth = pd.concat([pd.read_csv(f"{DEPTH}/depth_stats_autosomes.csv"), pd.read_csv(f"{DEPTH}/depth_stats_Z.csv")])
depth = depth[depth["chr"].isin(["chr4", "chrZ"])]
bases = (depth["count"] * depth["mean"]).groupby([depth["name"], depth["chr"]]).sum().unstack()
length = pd.read_csv(FAI, sep="\t", header=None, index_col=0)[1]

d = pd.DataFrame({"chr4_bases": bases["chr4"], "chrZ_bases": bases["chrZ"]})
d["chr4_depth"] = d["chr4_bases"] / length["chr4"]
d["chrZ_depth"] = d["chrZ_bases"] / length["chrZ"]
d["chr4_to_Z"] = d["chr4_depth"] / d["chrZ_depth"]
d["assigned_sex"] = np.select([d["chr4_to_Z"] < MALE_MAX, d["chr4_to_Z"] > FEMALE_MIN], ["Male", "Female"], "Unassigned")
d.loc[d["chr4_depth"] < MIN_DEPTH, "assigned_sex"] = "Unassigned"

# the sexes currently in the database (field Sex is coded 1 = male, 2 = female); a sample with several entries takes the first non-missing
db = pd.read_csv(DATABASE, low_memory=False)
db["field_sex"] = db["Sex"].map({1: "Male", 2: "Female"})
db = db.groupby("meaningful.unique")[["genetic.sex", "field_sex", "Species"]].first()
d = d.join(db.rename(columns={"genetic.sex": "database_genetic_sex"}))
d["agrees_with_database"] = d["assigned_sex"] == d["database_genetic_sex"]
d.index.name = "sample"

print(f"{len(d)} samples; chr4 depth {d['chr4_depth'].min():.2f}-{d['chr4_depth'].max():.2f}")
print(pd.crosstab(d["assigned_sex"], d["database_genetic_sex"].fillna("missing"), margins=True).to_string())
print("\nsamples not assigned:")
print(d.loc[d["assigned_sex"] == "Unassigned", ["chr4_to_Z", "chr4_depth", "database_genetic_sex"]].round(3).to_string())

# box plot: assigned genetic sex on x, chr4:Z ratio on y, points colored by the database genetic sex
groups = [g for g in ["Male", "Female", "Unassigned"] if (d["assigned_sex"] == g).any()]
colors = {"Male": "#1f77b4", "Female": "#d62728", "missing": "#7f7f7f"}
rng = np.random.default_rng(1)
fig, ax = plt.subplots(figsize=(6, 6))
ax.boxplot([d.loc[d["assigned_sex"] == g, "chr4_to_Z"] for g in groups], positions=range(len(groups)), widths=0.5, showfliers=False,
           medianprops={"color": "black"})
for i, g in enumerate(groups):
    sub = d[d["assigned_sex"] == g]
    for db_sex, pts in sub.groupby(sub["database_genetic_sex"].fillna("missing")):
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(pts)), pts["chr4_to_Z"], s=18, alpha=0.75, color=colors[db_sex], edgecolor="none",
                   label=db_sex)
ax.axhline(MALE_MAX, color="grey", linestyle="--", linewidth=0.8)
ax.axhline(FEMALE_MIN, color="grey", linestyle="--", linewidth=0.8)
handles, labels = ax.get_legend_handles_labels()
unique = dict(zip(labels, handles))
ax.legend([unique[k] for k in ["Male", "Female", "missing"] if k in unique], [k for k in ["Male", "Female", "missing"] if k in unique],
          title="Database genetic sex", frameon=False, loc="upper left")
ax.set_xticks(range(len(groups)), [f"{g}\n(n = {(d['assigned_sex'] == g).sum()})" for g in groups])
ax.set_xlabel("Genetic sex from read depth")
ax.set_ylabel("Ratio of reads on chr4 to chrZ")
ax.set_title("2022 samples")
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(f"{OUT}/sex_check_2022.png", dpi=300, bbox_inches="tight")
