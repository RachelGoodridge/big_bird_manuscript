import importlib.util
import os
import sys
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from common import assign_y_levels, ibd_label, load_chr_labels, read_bim, set_plot_theme

# the panel letters of the manuscript figures (figures_ibis; loaded by path since both files are named common.py)
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_spec = importlib.util.spec_from_file_location("figures_common", f"{REPO}/figures_ibis/scripts/common.py")
sys.modules["figures_common"] = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sys.modules["figures_common"])
from figures_common import add_panel_letters  # noqa: E402

set_plot_theme()
chr_dict = load_chr_labels()
bim = read_bim("plink/dataset")

# get the data set before trimming
seg_untrim = pd.read_pickle("output/seg_founder_neg_max_error.pkl")
seg_untrim["length_Mb"] = (seg_untrim["phys_end_pos"] - seg_untrim["phys_start_pos"]) / 1e6
num_ind = seg_untrim.ind.nunique()

# get the dataset after trimming (positions in Mb)
trim_seg = pd.read_pickle("output/trim_seg_founder_neg_max_error.pkl")

# setup the plot: one panel per chromosome (31 with chrZ) in 8 rows of 4, the last one empty
fig, axes = plt.subplots(8, 4, figsize=(24, 24), sharex=False, sharey=True)
axes = axes.flatten()
for ax in axes[len(chr_dict):]:
    ax.set_visible(False)

for ax, chrom in zip(axes, chr_dict):
    # plot the locations of the IBD segments
    seg_chr = assign_y_levels(trim_seg[trim_seg["chrom"] == chrom].copy(), num_ind)
    for _, row in seg_chr.iterrows():
        ax.hlines(y=row["y"], xmin=row["phys_start_pos"], xmax=row["phys_end_pos"], color="steelblue", lw=1.5)

    # set the x limits to the span of SNPs on the chromosome
    chrom_pos = bim[bim["chrom"] == chrom]["pos"] / 1e6
    ax.set_xlim(chrom_pos.min(), chrom_pos.max())
    ax.set_xlabel(f"Physical Position (Mb) on Chromosome {chr_dict[chrom]}")
    ax.set_ylabel(ibd_label("Freq. of IBD Segs"))
    sns.despine(top=True, right=True, left=True, bottom=True, ax=ax)

plt.tight_layout()
plt.savefig("trimming_plots/IBD_loc_post_trim.png", dpi=450, bbox_inches="tight", pad_inches=0.05)
plt.close()


############################
# Calculate SNPs per Mb before and after trimming
seg_untrim["SNP_per_Mb"] = seg_untrim["SNP_count"] / seg_untrim["length_Mb"]

# Print summary statistics
print("SNPs per Mb before trimming:")
print(seg_untrim["SNP_per_Mb"].describe())
print("\nSNPs per Mb after trimming:")
print(trim_seg["SNP_per_Mb"].describe())

# Create two side-by-side panels
fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.8))

# Before trimming
sns.histplot(data=seg_untrim, x="SNP_per_Mb", ax=axes[0])
axes[0].set_ylabel(ibd_label("Number of IBD Segments"))
axes[0].set_title("SNPs per Mb Before Trimming")
axes[0].set_xlabel("SNPs per Mb")
sns.despine(top=True, right=True, left=True, bottom=True, ax=axes[0])

# After trimming
sns.histplot(data=trim_seg, x="SNP_per_Mb", ax=axes[1])
axes[1].set_ylabel(ibd_label("Number of IBD Segments"))
axes[1].set_title("SNPs per Mb After Trimming")
axes[1].set_xlabel("SNPs per Mb")
sns.despine(top=True, right=True, left=True, bottom=True, ax=axes[1])

# Adjust layout and save as a single figure
plt.tight_layout()
add_panel_letters(fig, axes, anchor="label")
plt.savefig("trimming_plots/SNPs_per_Mb.png", dpi=450, bbox_inches="tight", pad_inches=0.05)
plt.close()
