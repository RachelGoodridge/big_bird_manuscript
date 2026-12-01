import importlib.util
import os
import sys
import matplotlib.pyplot as plt
import seaborn as sns
from common import COLOR_MAP, count_snps, ibd_label, load_founder_ibis, load_master, negative_controls, read_bim, set_plot_theme

# the panel letters of the manuscript figures (figures_ibis; loaded by path since both files are named common.py)
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_spec = importlib.util.spec_from_file_location("figures_common", f"{REPO}/figures_ibis/scripts/common.py")
sys.modules["figures_common"] = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sys.modules["figures_common"])
from figures_common import add_panel_letters  # noqa: E402

set_plot_theme()

# load the IBIS segments shared with the founder
seg, coef = load_founder_ibis("output/finches")

# fraction of all SNPs that each bird shares IBD with the founder
bim = read_bim("plink/dataset")
seg["SNP_count"] = count_snps(seg, bim)
fraction_snps_ibd = seg.groupby("ind")["SNP_count"].sum() / len(bim)

# get the birds used in IBIS (birds with no segments share 0% IBD)
master = load_master()
master = master[master["meaningful.unique"].isin(coef["ind"])].copy()
master["fraction_snps_ibd"] = master["meaningful.unique"].map(fraction_snps_ibd).fillna(0)


############################
# get the max error rate for negative controls
neg_max_error = negative_controls(master)["fraction_snps_ibd"].max()

# one figure: (A) generation vs. fraction of SNPs in IBD, (B) generation vs. kinship coefficient, (C) generation vs. distribution of segment
# lengths
fig, (ax_frac, ax_kin, ax_len) = plt.subplots(1, 3, figsize=(19.8, 5))
sns.scatterplot(x="Generation", y="fraction_snps_ibd", hue="Species", palette=COLOR_MAP, data=master[~master["Generation"].isna()], s=50, alpha=0.7,
                ax=ax_frac)
ax_frac.set_xlabel("Generations from the Founder")
ax_frac.set_ylabel(ibd_label("Fraction of all SNPs in IBD"))
ax_frac.set_title(ibd_label("IBD Segments Detected with IBIS"))
sns.despine(top=True, right=True, left=True, bottom=True, ax=ax_frac)
ax_frac.legend(title=None)

coef["Generation"] = coef["ind"].map(master.set_index("meaningful.unique")["Generation"])
sns.scatterplot(x="Generation", y="Kinship_Coefficient", hue="Degree", data=coef[~coef["Generation"].isna()], s=50, alpha=0.7, ax=ax_kin)
ax_kin.set_xlabel("Generations from the Founder (Actual)")
ax_kin.set_ylabel("Kinship Coefficient")
ax_kin.set_title("Kinship Coefficients from IBIS")
ax_kin.legend(title="Generation\n  (Inferred)", loc="lower right")
sns.despine(top=True, right=True, left=True, bottom=True, ax=ax_kin)

seg["Generation"] = seg["ind"].map(master.set_index("meaningful.unique")["Generation"])
seg["Species"] = seg["ind"].map(master.set_index("meaningful.unique")["Species"])
sns.boxplot(x="Generation", y="genetic_seg_length", hue="Species", palette=COLOR_MAP, data=seg[~seg["Generation"].isna()], ax=ax_len)
ax_len.set_xlabel("Generations from the Founder")
ax_len.set_ylabel(ibd_label("IBD Segment Lengths (cM)"))
ax_len.set_title(ibd_label("IBD Segments Detected with IBIS"))
sns.despine(top=True, right=True, left=True, bottom=True, ax=ax_len)
ax_len.legend(title=None, loc="upper right")

fig.tight_layout()
add_panel_letters(fig, [ax_frac, ax_kin, ax_len], anchor="label")
fig.savefig("tuning_plots/gen_vs_ibd_kinship_seg_len.png", dpi=450, bbox_inches="tight", pad_inches=0.05)
plt.close(fig)


############################
# first output all segments shared with the founder
seg.drop(columns=["Generation", "Species"]).to_pickle("output/seg_all_founder.pkl")
coef.drop(columns=["Generation"]).to_pickle("output/coef_all_founder.pkl")

# then filter for those above the negative control max error rate
inds_to_keep = fraction_snps_ibd[fraction_snps_ibd > neg_max_error].index
seg = seg[seg["ind"].isin(inds_to_keep)].copy()
seg.reset_index(drop=True, inplace=True)
seg.to_pickle("output/seg_founder_neg_max_error.pkl")
