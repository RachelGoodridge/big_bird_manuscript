import pandas as pd
from common import DATASET, LOAD_PROXY, load_master
from figures_common import load_max_kin

# Step 6 of the inbreeding analyses: one row per bird (the 3,655 Daphne birds of dataset/birds.txt), every inbreeding / load proxy as a column,
# written to inbreeding_per_bird.tsv:
#   bird          ind, group (master Species), year (first year), coverage (high coverage or imputed)
#   lineage       max_line / max_kin: the founder's descendant lineage of the bird's closest older relative and their kinship (fig 3; fortis and
#                 scandens only); scandens_descendant: scandens whose closest relative is a Big Bird, from SCANDENS_FROM on (fig 3B's purple
#                 points, without the single 2010 bird)
#   ROH           bcftools roh --GTs-only 10 (02_roh_bcftools.sh): n_ROH and ROH_length_Mb (all ROH), FROH (fraction of the autosomes in ROH
#                 of any length) and FROH_<x>Mb (in ROH of at least x Mb)
#   heterozygosity  heterozygous genotypes (dataset/autosomes.stats) per SNP site of the dataset (het_per_site) and per bp of the autosomes
#                 (het_per_bp; a lower bound: sites removed by the filters are not counted)
#   F             plink --het (05_het_F.sh) with the allele frequencies of the pre-1987 birds: F (fortis + scandens; the main F), F_fortis,
#                 F_scandens (thinned to SNPs >= 10 kb apart), F_all_SNPs (fortis + scandens, all SNPs)
FAI = "/local/storage/reference_small_tree_finch/small_tree_finch_genome.fna.fai"
HIGH_COV = "/local/storage/unphased_reference_panel/samples.txt"
MIN_LENGTHS_MB = [0.3, 1, 2, 5]
SCANDENS_FROM = 2011
OUT = f"{LOAD_PROXY}/inbreeding_per_bird.tsv"

birds = pd.read_csv(f"{DATASET}/birds.txt", header=None)[0].tolist()
master = load_master()
info = master.set_index("meaningful.unique").reindex(birds)
high_cov = {line.strip() for line in open(HIGH_COV)}
chroms = [c.strip() for c in open(f"{LOAD_PROXY}/roh_bcftools/chroms.txt")]
genome = pd.read_csv(FAI, sep="\t", header=None, index_col=0)[1][chroms].sum()

table = pd.DataFrame({"group": info["Species"], "year": info["year"].astype("Int64"),
                      "coverage": ["high coverage" if b in high_cov else "imputed" for b in birds]}, index=pd.Index(birds, name="ind"))

# kinship to the founder's descendants (fig 3)
pivot, _ = load_max_kin(master)
kin = pivot.set_index("Individual1")
table["max_line"] = kin["max_line"].astype(str).reindex(birds)
table["max_kin"] = kin["max_kin"].reindex(birds)
table["scandens_descendant"] = (table["group"] == "scandens") & (table["max_line"] == "Big Birds") & (table["year"] >= SCANDENS_FROM)

# ROH
roh = pd.read_csv(f"{LOAD_PROXY}/roh_bcftools/gt10/roh.tsv.gz", sep="\t", usecols=["sample", "length"])
by_bird = roh.groupby("sample")["length"]
table["n_ROH"] = by_bird.size().reindex(birds).fillna(0).astype(int)
table["ROH_length_Mb"] = by_bird.sum().reindex(birds).fillna(0) / 1e6
table["FROH"] = by_bird.sum().reindex(birds).fillna(0) / genome
for mb in MIN_LENGTHS_MB:
    table[f"FROH_{mb}Mb"] = roh[roh["length"] >= mb * 1e6].groupby("sample")["length"].sum().reindex(birds).fillna(0) / genome

# heterozygosity
psc = [line.rstrip("\n").split("\t") for line in open(f"{DATASET}/autosomes.stats") if line.startswith("PSC")]
psc = pd.DataFrame(psc).set_index(2)[[3, 4, 5]].astype(int).set_axis(["n_ref_hom", "n_alt_hom", "n_het"], axis=1).reindex(birds)
n_sites = psc.sum(axis=1)
assert n_sites.nunique() == 1, "birds differ in the number of called sites"
table["het_per_site"] = psc["n_het"] / n_sites
table["het_per_bp"] = psc["n_het"] / genome

# F
for column, run in [("F", "combined_thinned"), ("F_fortis", "fortis_thinned"), ("F_scandens", "scandens_thinned"), ("F_all_SNPs", "combined_all")]:
    table[column] = pd.read_csv(f"{LOAD_PROXY}/het_F/F_{run}.het", sep=r"\s+", index_col="IID")["F"].reindex(birds)

assert table[["FROH", "het_per_site", "F", "F_fortis", "F_scandens", "F_all_SNPs"]].notna().all().all()
table.to_csv(OUT, sep="\t", float_format="%.5g")
print(f"{OUT}: {len(table)} birds x {table.shape[1]} columns, {n_sites.iloc[0]} SNP sites, autosomes {genome / 1e6:.1f} Mb")
print(table["group"].value_counts().to_string())
print(f"scandens descendants of the Big Birds from {SCANDENS_FROM}: {table['scandens_descendant'].sum()}")
focal = table.assign(focal=table["group"].where(table["group"].isin(["B line", "Big Birds"]), None).where(~table["scandens_descendant"], "scandens descendants"))
print(focal.groupby("focal")[["year", "FROH", "FROH_5Mb", "het_per_site", "F"]].agg(["min", "mean", "max"]).round(3).T.to_string())
