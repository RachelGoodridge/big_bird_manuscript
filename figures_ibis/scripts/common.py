import importlib.util
import os
import string
import sys
import numpy as np
import pandas as pd
import matplotlib.cm as cm
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import seaborn as sns
import statsmodels.api as sm
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from pandas.api.types import CategoricalDtype
from scipy import linalg, stats
from scipy.optimize import minimize_scalar
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

# paths are found from this file's location, so scripts work from any working directory
FIGURES = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(FIGURES)
IBIS = f"{REPO}/tune_trim_ibis"
GENOTYPING = f"{REPO}/locus_genotyping"  # large-effect beak loci positions and genotype calls
ASSOCIATION = f"{REPO}/ibd_phenotype_association"  # LOCO GRMs and the IBD-phenotype association test

# reuse the bird metadata and plot theme from the IBIS pipeline (loaded by path since both files are named common.py)
_spec = importlib.util.spec_from_file_location("ibis_common", f"{IBIS}/scripts/common.py")
sys.modules["ibis_common"] = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sys.modules["ibis_common"])
from ibis_common import COLOR_MAP, DESCENDANT_LINEAGES, FOUNDER, PLOT_NAMES, UNSAMPLED_YEARS, load_chr_labels, load_chr_map, load_master, ibd_label, negative_controls, read_bim, set_plot_theme, species_label

# axis label for the fraction of SNPs in IBD with the founder
IBD_LABEL = ibd_label("Proportion of SNPs in IBD")
MEAN_IBD_LABEL = ibd_label("Mean Proportion of SNPs in IBD")

# groups of birds shown in the figures
FOCAL_SPECIES = ["fortis", "scandens"]
GROUPS = ["fortis", "scandens", "A line", "B line", "Big Birds"]


############################ IBIS data ############################
def load_bim():
    return read_bim(f"{IBIS}/plink/dataset")


def load_chromosomes():
    """Map from the integer chromosome codes used by IBIS to chromosome names (without "chr")."""
    return load_chr_map(f"{IBIS}/dataset/chr_map.txt")


def load_chromosome_labels():
    """As load_chromosomes, but with the chromosome names as shown in plots (LGE22 as 29)."""
    return load_chr_labels(f"{IBIS}/dataset/chr_map.txt")


# birds with more than this fraction of chrZ missing (females whose low coverage, hemizygous chrZ calls were set to missing) are left out of
# everything on chrZ (its association windows, the chrZ region test, and the chrZ vs autosomal IBD plot); they are kept for the autosomes
MAX_CHRZ_MISSING = 0.05


def chrz_missing_birds():
    """The birds with more than MAX_CHRZ_MISSING of the chrZ SNPs of the IBIS dataset missing (plink .bed: SNP-major, 2 bits per bird, 01 =
    missing)."""
    prefix = f"{IBIS}/plink/dataset"
    fam = np.loadtxt(f"{prefix}.fam", dtype=str, usecols=1)
    snp_bytes = (len(fam) + 3) // 4
    chrz = next(code for code, name in load_chromosomes().items() if name == "Z")
    z_rows = np.flatnonzero((load_bim()["chrom"] == chrz).to_numpy())
    raw = np.fromfile(f"{prefix}.bed", dtype=np.uint8, offset=3).reshape(-1, snp_bytes)[z_rows]
    codes = np.stack([(raw >> shift) & 3 for shift in (0, 2, 4, 6)], axis=2).reshape(len(z_rows), -1)[:, :len(fam)]
    return set(fam[(codes == 1).mean(axis=0) > MAX_CHRZ_MISSING])


def load_trimmed_segments():
    """Trimmed IBD segments shared with the founder (positions in Mb)."""
    return pd.read_pickle(f"{IBIS}/output/trim_seg_founder_neg_max_error.pkl")


def load_founder_coef():
    """Kinship coefficients between the founder and every other bird in the IBIS run."""
    return pd.read_pickle(f"{IBIS}/output/coef_all_founder.pkl")


def load_all_coef():
    """Kinship coefficients between all pairs of birds in the IBIS run."""
    return pd.read_csv(f"{IBIS}/output/finches.coef", sep="\t")


def add_bird_info(df, master, col="ind"):
    """Add species and the first/last year alive from the master database, dropping birds without years."""
    info = master.set_index("meaningful.unique")
    df["Species"] = df[col].map(info["Species"])
    df["Year"] = df[col].map(info["year"])
    df["Last_Year"] = df[col].map(info["last.year"])
    return df.dropna(subset=["Year", "Last_Year"])


def expand_years_alive(df):
    """One row per year each bird was alive (Year_alive), leaving out the years without fieldwork (UNSAMPLED_YEARS)."""
    alive = df.assign(Year_alive=df.apply(lambda row: range(int(row.Year), int(row.Last_Year) + 1), axis=1)).explode("Year_alive")
    return alive[~alive["Year_alive"].isin(UNSAMPLED_YEARS)]


def founder_ibd_per_bird(master):
    """Every bird in the IBIS run with its fraction of SNPs in (trimmed) IBD with the founder (0 if none)."""
    snp_counts = load_trimmed_segments().groupby("ind")["SNP_count"].sum()
    birds = load_founder_coef()[["ind"]].copy()
    birds["fraction_snps_ibd"] = (birds["ind"].map(snp_counts) / len(load_bim())).fillna(0)
    return add_bird_info(birds, master)


def yearly_summary(birds):
    """Per year and species: mean fraction of SNPs in IBD, birds alive, birds with IBD, and relative abundance."""
    alive = expand_years_alive(birds)
    grouped = alive.groupby(["Year_alive", "Species"])["fraction_snps_ibd"]
    summary = pd.DataFrame({"fraction_snps_ibd_mean": grouped.mean(), "count_all": grouped.count(),
                            "count_ibd": grouped.apply(lambda x: (x > 0).sum())}).reset_index().rename(columns={"Year_alive": "Year"})
    summary["ibd_fraction"] = summary["count_ibd"] / summary["count_all"]
    summary["spp_fraction"] = summary["count_all"] / summary.groupby("Year")["count_all"].transform("sum")
    return summary


def yearly_abundance(master):
    """Per year and species / lineage: birds alive and relative abundance, counting every bird recorded in the master database (whether
    measured / genotyped or not; master from load_master)."""
    birds = add_bird_info(master[["meaningful.unique"]].rename(columns={"meaningful.unique": "ind"}), master)
    summary = expand_years_alive(birds).groupby(["Year_alive", "Species"]).size().rename("count_all").reset_index()
    summary = summary.rename(columns={"Year_alive": "Year"})
    summary["spp_fraction"] = summary["count_all"] / summary.groupby("Year")["count_all"].transform("sum")
    return summary


def order_groups(df, groups, by="Species"):
    """Keep only the given species/lineages, in that order (for plotting and legends)."""
    df = df[df["Species"].isin(groups)].copy()
    df["Species"] = df["Species"].astype(CategoricalDtype(categories=groups, ordered=True))
    return df.sort_values(by=by)


def plot_ibd_over_time(axes, birds, summary, point_scale=1, line_scale=1, bird_point_size=35):
    """Figure 2 panels: (a) each bird's fraction of SNPs in IBD, (b) yearly mean in fortis / scandens, (c) IBD segment carrier frequency.
    Point sizes and line widths are multiplied by point_scale and line_scale (bird_point_size: size of the points of panel a, the yearly means
    being 25).
    Returns the legend handles and labels of panel a (it has every group), for one legend shared by all panels."""
    ax_a, ax_b, ax_c = axes

    # (a) individual scatter points
    sns.scatterplot(x="Year", y="fraction_snps_ibd", hue="Species", palette=COLOR_MAP, data=birds, s=bird_point_size * point_scale, alpha=0.75, ax=ax_a, zorder=2)
    ax_a.set_ylabel(IBD_LABEL)
    ax_a.set_ylim(-0.02, 1.0)

    # (b) average lines and (c) carrier frequency
    for ax, y_col, y_label in [(ax_b, "fraction_snps_ibd_mean", MEAN_IBD_LABEL), (ax_c, "ibd_fraction", ibd_label("IBD Carrier Frequency"))]:
        sns.lineplot(x="Year", y=y_col, hue="Species", palette=COLOR_MAP, data=summary, linewidth=1.5 * line_scale, ax=ax, zorder=2)
        sns.scatterplot(x="Year", y=y_col, hue="Species", palette=COLOR_MAP, edgecolor="none", data=summary, s=25 * point_scale, ax=ax, zorder=3, legend=False)
        ax.set_ylabel(y_label)
        y_max = summary[y_col].max() * 1.05  # room above the highest point, and the same small margin below zero
        ax.set_ylim(-0.026 * y_max, y_max)

    for ax in axes:
        format_year_axis(ax)
        ax.tick_params(axis="x", rotation=30)
        ax.get_legend().remove()
        sns.despine(top=True, right=True, left=False, bottom=False, ax=ax)
    return ax_a.get_legend_handles_labels()


def add_bill_pcs(df):
    """PCs of standardized bill length, depth, and width, signed so larger values mean bigger / more pointed beaks."""
    bill = df[["bill.length", "bill.depth", "bill.width"]]
    pcs = PCA(n_components=2).fit_transform(StandardScaler().fit_transform(bill))
    df["PC(Beak Size)"] = pcs[:, 0] * np.sign(np.corrcoef(pcs[:, 0], bill.sum(axis=1))[0, 1])
    df["PC(Beak Pointedness)"] = pcs[:, 1] * np.sign(np.corrcoef(pcs[:, 1], bill["bill.length"] / bill["bill.depth"])[0, 1])
    return df


def add_body_pc(df):
    """First PC of standardized weight, wing, and tarsus, signed so larger values mean heavier birds."""
    pc = PCA(n_components=1).fit_transform(StandardScaler().fit_transform(df[["weight", "wing", "tarsus"]]))[:, 0]
    df["PC(Body Size)"] = pc * np.sign(np.corrcoef(pc, df["weight"])[0, 1])
    return df


def add_beak_body_ratio(df):
    """Beak volume (length x depth x width) relative to body mass, log transformed (closer to normal) and standardized across df (unitless)."""
    beak_volume = df["bill.length"] * df["bill.depth"] * df["bill.width"]
    df["Beak:Body Ratio"] = StandardScaler().fit_transform(np.log(beak_volume / df["weight"]).to_frame()).ravel()
    return df


############################ beak traits over time ############################
def load_measured_fortis_scandens(master):
    """Every fortis / scandens on Daphne with beak length, depth, and width (whether or not in the IBIS run), with years alive."""
    birds = master[master["Species"].isin(FOCAL_SPECIES)].dropna(subset=["bill.length", "bill.depth", "bill.width"]).rename(columns={"meaningful.unique": "ind"})
    return add_bird_info(birds, master)


def yearly_trait_summary(birds, traits, min_birds=20):
    """Per year and species, counting each bird in every year it was alive: mean, sd, coefficient of variation ((sd / mean) * 100,
    as in Grant & Grant) and a point size for the number of birds. Years with fewer than min_birds birds of a species are dropped."""
    alive = expand_years_alive(birds)
    alive = alive[alive.groupby(["Year_alive", "Species"])["ind"].transform("size") >= min_birds]
    grouped = alive.groupby(["Year_alive", "Species"])[list(traits)]
    mean, sd = grouped.mean(), grouped.std()
    n_birds = grouped.size()
    return mean, sd, sd / mean * 100, 5 + 40 * n_birds / n_birds.max()


def plot_trait_means(ax, mean, sd, point_size, trait, point_scale=1, line_scale=1, error_bars=True):
    """Yearly mean +/- sd (the error bars, if wanted) of a trait for fortis and scandens (point size = number of birds).
    Point sizes and line / error bar widths are multiplied by point_scale and line_scale."""
    for spp in FOCAL_SPECIES:
        years = mean.xs(spp, level="Species").index
        m, s = mean.xs(spp, level="Species")[trait], sd.xs(spp, level="Species")[trait]
        if error_bars:
            ax.errorbar(years, m, yerr=s, color=COLOR_MAP[spp], ecolor=COLOR_MAP[spp], elinewidth=0.8 * line_scale, capsize=2 * line_scale,
                        capthick=plt.rcParams["lines.markeredgewidth"] * line_scale, alpha=0.6, linewidth=0, zorder=1)
        ax.plot(years, m, color=COLOR_MAP[spp], linewidth=1.5 * line_scale, zorder=2, label=spp)
        ax.scatter(years, m, s=point_size.xs(spp, level="Species") * point_scale, color=COLOR_MAP[spp], edgecolor="none", zorder=3)


############################ beak shape vs IBD ############################
def load_ibd_beak_birds(master):
    """Birds carrying IBD with the founder, with beak and body measurements, sex (male = 0, female = 1; missing for some), and the beak and body
    size PCs fit on all of them together (every group), so all species share the same axes."""
    birds = founder_ibd_per_bird(master)
    birds = birds[birds["fraction_snps_ibd"] > 0].sort_values(by="ind")
    birds = order_groups(birds, GROUPS)
    info = master.set_index("meaningful.unique")
    for col in ["bill.length", "bill.depth", "bill.width", "weight", "wing", "tarsus", "sex"]:
        birds[col] = birds["ind"].map(info[col])
    return add_body_pc(add_bill_pcs(birds.dropna(subset=["bill.length", "bill.depth", "bill.width", "weight", "wing", "tarsus"])))


def format_pvalue(p):
    if p < 0.001:
        return "p < 0.001"
    elif p < 0.01:
        return "p < 0.01"
    else:
        return f"p = {p:.2f}"


BEAK_IBD_COVARIATES = ["sex", "PC(Body Size)"]  # fixed covariates of the beak ~ IBD fits (no relatedness matrix: the genome-wide IBD fraction
                                                 # is itself much of what relates these birds, so a genome-wide GRM would absorb its effect)


def fit_beak_vs_ibd(group, y_col):
    """Least squares fit of a beak trait on the genome-wide fraction of SNPs in IBD, with BEAK_IBD_COVARIATES, for one species' birds (those with
    known sex). Returns the fit (statsmodels) and the birds used."""
    group = group.dropna(subset=BEAK_IBD_COVARIATES)
    X = sm.add_constant(group[["fraction_snps_ibd"] + BEAK_IBD_COVARIATES].astype(float))
    return sm.OLS(group[y_col].astype(float), X).fit(), group


def plot_beak_vs_ibd(ax, birds, y_col, show_legend, point_size=25, line_width=2, stats_fontsize="small", stats_y=(1.11, 1.03)):
    """A beak trait against the genome-wide fraction of SNPs in IBD for every group, with a fit for fortis and scandens (fit_beak_vs_ibd: the
    trait on IBD, sex and body size; the line is the IBD effect with sex and body size at the species' means, and the IBD slope and its p-value
    are printed above the panel at heights stats_y, in axes fractions)."""
    sns.scatterplot(x="fraction_snps_ibd", y=y_col, hue="Species", palette=COLOR_MAP, data=birds, s=point_size, alpha=0.75, ax=ax, zorder=2, legend=show_legend)

    for y_text, (species, group) in zip(stats_y, birds[birds["Species"].isin(FOCAL_SPECIES)].groupby("Species", observed=True)):
        fit, used = fit_beak_vs_ibd(group, y_col)
        x_sorted = np.sort(used["fraction_snps_ibd"])
        at_means = fit.params["const"] + sum(fit.params[c] * used[c].astype(float).mean() for c in BEAK_IBD_COVARIATES)
        ax.plot(x_sorted, at_means + fit.params["fraction_snps_ibd"] * x_sorted, color=COLOR_MAP[species], linewidth=line_width)
        label = rf"{species_label(species)}: $\beta$ = {fit.params['fraction_snps_ibd']:.2f}, {format_pvalue(fit.pvalues['fraction_snps_ibd'])}"
        ax.text(0.03, y_text, label, transform=ax.transAxes, va="bottom", ha="left", fontsize=stats_fontsize, color=COLOR_MAP[species])

    ax.set_xlabel(IBD_LABEL)
    ax.set_ylabel(y_col)
    ax.set_xlim(-0.02, 0.98)
    sns.despine(top=True, right=True, left=True, bottom=True, ax=ax)


############################ allometry ############################
def load_allometry_birds():
    """Every measured Daphne bird (genotyped or not, the founder included) and Española conirostris, with IBD fraction and body / beak size
    PCs."""
    master = load_master(island=None)
    daphne = master["Island"] == "Daphne"
    conirostris = (master["Island"] == "Espanola") & (master["Species"] == "conirostris")
    birds = master[daphne | conirostris].dropna(subset=["bill.length", "bill.depth", "bill.width", "weight", "wing", "tarsus"]).copy()

    # IBD with the founder (0 for birds not in the IBIS run, conirostris, and the founder, which were not tested)
    ibd = founder_ibd_per_bird(load_master()).set_index("ind")["fraction_snps_ibd"]
    birds["fraction_snps_ibd"] = birds["meaningful.unique"].map(ibd).fillna(0)

    # PCs fit on all of these birds, so both allometry figures share the same axes
    return add_bill_pcs(add_body_pc(birds))


def plot_trait_scatter(ax, birds, x, y):
    """One trait (y) vs. another (x) for every bird, colored by species (outline width = fraction of SNPs in IBD). Returns the legend handles."""
    birds = birds.sort_values(by="fraction_snps_ibd")
    ax.scatter(birds[x], birds[y], c=birds["Species"].map(COLOR_MAP), alpha=0.5, edgecolors="black", linewidths=birds["fraction_snps_ibd"])
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    sns.despine(top=True, right=True, ax=ax)
    return [Line2D([], [], color=color, marker="o", linestyle="None", markersize=6, label=s) for s, color in COLOR_MAP.items() if s in set(birds["Species"])]


def plot_allometry(ax, birds, fit_birds, fit_label):
    """Beak size vs. body size (outline width = fraction of SNPs in IBD) with a regression fit to fit_birds. Returns the legend handles."""
    handles = plot_trait_scatter(ax, birds, "PC(Body Size)", "PC(Beak Size)")

    fit = stats.linregress(fit_birds["PC(Body Size)"], fit_birds["PC(Beak Size)"])
    x = np.sort(fit_birds["PC(Body Size)"])
    ax.plot(x, fit.intercept + fit.slope * x, color="black", linewidth=2)
    ax.text(0.05, 0.99, fit_label, transform=ax.transAxes, ha="left", va="top", fontsize=11.5)
    ax.text(0.05, 0.94, f"$R^2$ = {fit.rvalue ** 2:.3f}", transform=ax.transAxes, ha="left", va="top", fontsize=11.5)
    return handles


############################ negative controls as founders ############################
def control_yearly_summary(master):
    """Carrier frequency and mean fraction of SNPs in IBD among fortis / scandens alive each year, for the founder and each
    negative control (each treated as a founder, see tune_trim_ibis/05_control_birds.sh)."""
    # fortis and scandens alive each year in the IBIS run
    birds = add_bird_info(pd.DataFrame({"ind": list(load_founder_coef()["ind"]) + [FOUNDER]}), master)
    alive = expand_years_alive(birds)
    alive = alive[alive["Species"].isin(FOCAL_SPECIES)].drop(columns="Year").rename(columns={"Year_alive": "Year"})
    n_alive = alive.groupby(["Year", "Species"]).size()

    # fraction of SNPs each bird shares in IBD with each focal bird, for every year the bird was alive
    segs = pd.read_pickle(f"{IBIS}/output/trim_seg_controls.pkl")
    pairs = (segs.groupby(["focal", "partner"])["SNP_count"].sum() / len(load_bim())).rename("fraction_snps_ibd").reset_index()
    pairs = expand_years_alive(add_bird_info(pairs, master, col="partner"))
    pairs = pairs[pairs["Species"].isin(FOCAL_SPECIES)].drop(columns="Year").rename(columns={"Year_alive": "Year"})
    sums = pairs.groupby(["focal", "Year", "Species"])["fraction_snps_ibd"].agg(n_ibd="count", ibd_sum="sum")

    # every focal bird x year x species, excluding the focal bird itself from the number alive
    focal_birds = sorted(set(negative_controls(master)["meaningful.unique"]) & set(birds["ind"])) + [FOUNDER]
    summary = pd.MultiIndex.from_product([focal_birds, n_alive.index.get_level_values("Year").unique().sort_values(), FOCAL_SPECIES],
                                         names=["focal", "Year", "Species"]).to_frame(index=False)
    summary = summary.join(sums, on=["focal", "Year", "Species"]).fillna({"n_ibd": 0, "ibd_sum": 0})
    is_self = summary.set_index(["focal", "Year", "Species"]).index.isin(alive.set_index(["ind", "Year", "Species"]).index)
    summary["n_alive"] = summary.join(n_alive.rename("n"), on=["Year", "Species"])["n"].fillna(0) - is_self
    summary = summary[summary["n_alive"] > 0].copy()
    summary["carrier_freq"] = summary["n_ibd"] / summary["n_alive"]
    summary["mean_ibd"] = summary["ibd_sum"] / summary["n_alive"]
    summary["is_founder"] = summary["focal"] == FOUNDER
    return summary


def plot_controls(ax, summary, y_col, y_label):
    """Each negative control (thin), their mean (thick), and the founder (points) over time for fortis and scandens; returns legend handles."""
    colors = {"fortis": {"founder": "#1C86EE", "mean": "#67abed", "control": "#B2CFEC"},
              "scandens": {"founder": "#43CD80", "mean": "#84ddac", "control": "#C6EDD8"}}
    for spp in FOCAL_SPECIES:
        sub = summary[summary["Species"] == spp]
        controls = sub[~sub["is_founder"]]
        for _, bird in controls.groupby("focal"):
            ax.plot(bird["Year"], bird[y_col], color=colors[spp]["control"], linewidth=0.8, alpha=0.8, zorder=1)
        mean = controls.groupby("Year")[y_col].mean()
        ax.plot(mean.index, mean.values, color=colors[spp]["mean"], linewidth=2, zorder=4)
        founder = sub[sub["is_founder"]]
        ax.plot(founder["Year"], founder[y_col], color=colors[spp]["founder"], linewidth=2, marker="o", markersize=3.5, zorder=2)

    handles = [Line2D([0], [0], color=colors[spp][kind], lw=2 if kind != "control" else 0.8, marker="o" if kind == "founder" else None, markersize=3,
                      label=f"{species_label(spp)} – {label}")
               for kind, label in [("founder", "founder"), ("mean", "mean of controls"), ("control", "each control")] for spp in FOCAL_SPECIES]
    ax.set_ylabel(y_label)
    format_year_axis(ax)
    ax.set_xlim(1973, 2024)
    ax.set_xticks(range(1975, 2025, 5))
    sns.despine(top=True, right=True, ax=ax)
    return handles


############################ IBD along the genome ############################
def chromosome_lengths(bim):
    """Position of the last SNP on each chromosome (Mb)."""
    return bim.groupby("chrom")["pos"].max() / 1e6


def compute_freq_profile(df, species, chrom, chrom_len_mb, n_ind, bin_size=0.1):
    """Fraction of birds of a species with an IBD segment overlapping each bin along a chromosome."""
    bins = np.arange(0, chrom_len_mb + bin_size, bin_size)
    bin_centers = bins[:-1] + bin_size / 2
    counts = np.zeros(len(bins) - 1)
    sub = df[(df["Species"] == species) & (df["chrom"] == chrom)]
    if sub.empty:
        return bin_centers, counts
    for ind, grp in sub.groupby("ind"):
        covered = np.zeros(len(bins) - 1, dtype=bool)
        for _, row in grp.iterrows():
            lo = max((np.searchsorted(bins, row["phys_start_pos"], side="right") - 1), 0)
            hi = min((np.searchsorted(bins, row["phys_end_pos"], side="left")), len(covered))
            covered[lo:hi] = True
        counts += covered.astype(float)
    freq = counts / n_ind[species]
    return bin_centers, freq


def ibd_frequency_profiles(master, year, chrom_lengths, bin_size=0.1):
    """IBD frequency profiles for fortis and scandens alive in a given year, keyed by (species, chromosome)."""
    def alive_in(df):
        df = expand_years_alive(add_bird_info(df, master))
        return df[df["Species"].isin(FOCAL_SPECIES) & (df["Year_alive"] == year)].copy()

    segs = alive_in(load_trimmed_segments())
    n_ind = alive_in(load_founder_coef()[["ind"]].copy())["Species"].value_counts()
    return {(species, chrom): compute_freq_profile(segs, species, chrom, chrom_lengths[chrom], n_ind, bin_size)
            for species in FOCAL_SPECIES for chrom in chrom_lengths.index}


# genomic windows for IBD frequencies: non-overlapping, and a bird is in IBD in a window if its segments together cover at least 80% of it
WINDOW_SIZE = 100_000
WINDOW_COVERAGE = 0.8


def make_windows(bim):
    """Non-overlapping windows from the first to the last SNP of each chromosome (the last window may be shorter), with names chrom_index."""
    windows = []
    for chrom, pos in bim.groupby("chrom")["pos"]:
        starts = np.arange(pos.min(), pos.max(), WINDOW_SIZE)
        windows.append(pd.DataFrame({"chrom": chrom, "start": starts, "end": np.minimum(starts + WINDOW_SIZE, pos.max())}))
    windows = pd.concat(windows, ignore_index=True)
    windows["name"] = windows["chrom"].astype(str) + "_" + windows.groupby("chrom").cumcount().astype(str)
    return windows


def window_coverage(seg, windows):
    """Fraction of every window (index into windows) covered by each bird's segments, for the windows each bird touches (columns ind, window,
    coverage). A bird's segments never overlap each other, so their overlaps are summed. Segment positions in Mb, window positions in bp."""
    seg = seg.reset_index(drop=True)
    starts_bp, ends_bp = np.rint(seg["phys_start_pos"] * 1e6), np.rint(seg["phys_end_pos"] * 1e6)

    # length of each segment's overlap with every window it touches
    pieces = []
    for chrom, win in windows.groupby("chrom"):
        chrom_starts, chrom_ends, offset = win["start"].to_numpy(), win["end"].to_numpy(), win.index[0]
        for k in np.flatnonzero(seg["chrom"] == chrom):
            lo, hi = np.searchsorted(chrom_ends, starts_bp[k], side="right"), np.searchsorted(chrom_starts, ends_bp[k], side="left")
            overlap = np.minimum(ends_bp[k], chrom_ends[lo:hi]) - np.maximum(starts_bp[k], chrom_starts[lo:hi])
            pieces.append(pd.DataFrame({"ind": seg.at[k, "ind"], "window": offset + np.arange(lo, hi), "overlap": overlap}))

    covered = pd.concat(pieces).groupby(["ind", "window"], as_index=False)["overlap"].sum()
    covered["coverage"] = covered["overlap"] / (windows["end"] - windows["start"]).to_numpy()[covered["window"]]
    return covered.drop(columns="overlap")


def ibd_window_frequencies(master):
    """Proportion of fortis / scandens alive each year in IBD with the founder in each window (year x window table per species)."""
    windows = make_windows(load_bim())

    # trimmed segments of fortis and scandens, and the birds of each species alive each year
    seg = add_bird_info(load_trimmed_segments(), master)
    seg = seg[seg["Species"].isin(FOCAL_SPECIES)].reset_index(drop=True)
    alive = expand_years_alive(founder_ibd_per_bird(master))
    n_alive = alive[alive["Species"].isin(FOCAL_SPECIES)].groupby(["Species", "Year_alive"]).size()

    # a bird is in IBD in a window if its segments together cover at least 80% of the window
    covered = window_coverage(seg, windows)
    covered = covered[covered["coverage"] >= WINDOW_COVERAGE]

    # count the birds in IBD in each window for every year they were alive
    birds = seg.drop_duplicates("ind").set_index("ind")[["Species", "Year", "Last_Year"]]
    covered_years = expand_years_alive(covered.join(birds, on="ind"))
    years = sorted(covered_years["Year_alive"].unique())
    freqs = {}
    for spp in FOCAL_SPECIES:
        sub = covered_years[covered_years["Species"] == spp]
        counts = np.zeros((len(years), len(windows)))
        np.add.at(counts, (np.searchsorted(years, sub["Year_alive"].astype(int)), sub["window"].to_numpy(dtype=int)), 1)
        freqs[spp] = pd.DataFrame(counts / n_alive[spp].reindex(years).to_numpy()[:, None], index=years, columns=windows["name"])
    return freqs, windows


def set_genome_plot_theme():
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.facecolor": "white", "axes.edgecolor": "none", "axes.grid": False,
                         "xtick.color": "black", "ytick.color": "black", "xtick.major.size": 0, "ytick.major.size": 0})


def add_freq_colorbar(fig, rect, cmap, vmax, label=ibd_label("IBD frequency"), fontsize=17, orientation="vertical"):
    """Colorbar of IBD segment frequency from 0 to vmax (vertical, or horizontal with the label below)."""
    cm_sm = cm.ScalarMappable(cmap=cmap, norm=Normalize(vmin=0, vmax=vmax))
    cm_sm.set_array([])
    cb = fig.colorbar(cm_sm, cax=fig.add_axes(rect), orientation=orientation)
    cb.ax.tick_params(labelsize=fontsize)
    tick_vals = np.linspace(0, vmax, 5)
    cb.set_ticks(tick_vals)
    cb.set_ticklabels([f"{v:.2f}" for v in tick_vals])
    cb.set_label(label, fontsize=fontsize + 2, labelpad=10)
    return cb


def plot_ibd_track(fig, ax, profiles, years, chr_dict, chrom_lengths, vmax, bin_size=0.1, fontsize=15, combine=(("13", "15"), ("17", "29"))):
    """Manhattan-style tracks of IBD segment frequency: chromosomes laid end to end, one track per species and year
    (fortis then scandens, years in the given order), colored by frequency on a 0 to vmax scale (gray where no IBD).
    Each (first, last) run of chromosomes in combine shares one x tick label."""
    chroms_ordered = list(chr_dict.keys())
    ax.grid(False)
    ax.set_facecolor("white")
    # in a pdf the tracks (everything below zorder 3: the gray background and the colored bins) are saved as one image. As thousands of
    # separate thin rectangles, some pdf viewers leave hairlines of the gray background between neighboring bins, which dulls the colors
    ax.set_rasterization_zorder(3)

    # gap scales with the largest chromosome so tiny chromosomes stay visually distinct without wasting space on huge ones.
    # Wide enough that the white axes background reads as a clear boundary instead of a thin separator line.
    chrom_gap_mb = chrom_lengths.max() * 0.02
    chrom_offset = {}
    cum_pos = 0.0
    for chrom in chroms_ordered:
        chrom_offset[chrom] = cum_pos
        cum_pos += chrom_lengths[chrom] + chrom_gap_mb
    total_genome_mb = cum_pos - chrom_gap_mb

    track_height = 0.5
    row_pitch = track_height * 1.2  # vertical gap between rows of 0.1 track heights
    track_rows = [(species, yr) for species in FOCAL_SPECIES for yr in years]
    n_rows = len(track_rows)
    cmap = plt.get_cmap("Reds")
    norm = Normalize(vmin=0, vmax=vmax)

    row_y0 = {}
    for row_idx, (species, yr) in enumerate(track_rows):
        y0 = (n_rows - 1 - row_idx) * row_pitch
        row_y0[row_idx] = y0
        for chrom in chroms_ordered:
            x_off = chrom_offset[chrom]
            ax.add_patch(Rectangle((x_off, y0), chrom_lengths[chrom], track_height, facecolor="#d8d8d8", edgecolor="none", zorder=1))
            bc, fq = profiles[yr][(species, chrom)]
            for bcenter, f in zip(bc, fq):
                if f <= 0:
                    continue
                x_lo = x_off + max(bcenter - bin_size / 2, 0.0)
                x_hi = x_off + min(bcenter + bin_size / 2, chrom_lengths[chrom])
                if x_hi - x_lo <= 0:
                    continue
                ax.add_patch(Rectangle((x_lo, y0), x_hi - x_lo, track_height, facecolor=cmap(norm(f)), edgecolor="none", zorder=2))

    # thin outline box around each species' rows (chromosome and row boundaries are shown by the white gaps)
    species_row_indices = {}
    for row_idx, (species, yr) in enumerate(track_rows):
        species_row_indices.setdefault(species, []).append(row_idx)
    for species, rows in species_row_indices.items():
        block_y0 = row_y0[max(rows)]
        block_y1 = row_y0[min(rows)] + track_height
        ax.add_patch(Rectangle((0, block_y0), total_genome_mb, block_y1 - block_y0, facecolor="none", edgecolor="#333333", linewidth=1.0, zorder=5, clip_on=False))

    ax.set_xlim(0, total_genome_mb)
    ax.set_ylim(0, (n_rows - 1) * row_pitch + track_height)

    # runs of small chromosomes too narrow for separate labels share one tick (e.g. "11-15"), centered under them; the others have their own
    names = [str(chr_dict[c]) for c in chroms_ordered]
    groups = [[c] for c in chroms_ordered]
    for first, last in combine:
        i, j = names.index(first), names.index(last)
        groups = [g for g in groups if g[0] not in chroms_ordered[i:j + 1]] + [chroms_ordered[i:j + 1]]
    groups.sort(key=lambda g: chroms_ordered.index(g[0]))
    ax.set_xticks([(chrom_offset[g[0]] + chrom_offset[g[-1]] + chrom_lengths[g[-1]]) / 2 for g in groups])
    ax.set_xticklabels([str(chr_dict[g[0]]) if len(g) == 1 else f"{chr_dict[g[0]]}-{chr_dict[g[-1]]}" for g in groups], fontsize=fontsize)
    ax.set_xlabel("Chromosome", fontsize=fontsize + 4, labelpad=8)

    # unlabeled minor ticks: one centered in each inter-chromosome gap, plus one at the very start and end of the genome
    boundary_ticks = [0.0] + [(chrom_offset[a] + chrom_lengths[a] + chrom_offset[b]) / 2 for a, b in zip(chroms_ordered[:-1], chroms_ordered[1:])] + [total_genome_mb]
    ax.set_xticks(boundary_ticks, minor=True)
    ax.tick_params(axis="x", which="minor", length=3, color="#aaaaaa", width=0.8)
    ax.tick_params(axis="x", which="major", length=0)
    ax.set_yticks([])

    # two label columns hugging the left edge of the axis, both rotated vertical: species name spanning its rows,
    # and the year of each row closer to the axis (offsets in points so the gap stays fixed regardless of the axes' width)
    row_y_centers = [(n_rows - 1 - i) * row_pitch + track_height / 2 for i in range(n_rows)]
    base_trans = mtransforms.blended_transform_factory(ax.transAxes, ax.transData)
    species_trans = mtransforms.offset_copy(base_trans, fig=fig, x=-30, y=0, units="points")
    year_trans = mtransforms.offset_copy(base_trans, fig=fig, x=-10, y=0, units="points")
    for species, rows in species_row_indices.items():
        y_center = (row_y_centers[min(rows)] + row_y_centers[max(rows)]) / 2
        ax.text(0.0, y_center, species_label(species), transform=species_trans, ha="center", va="center", rotation=90, fontsize=fontsize, clip_on=False)
    for row_idx, (species, yr) in enumerate(track_rows):
        ax.text(0.0, row_y_centers[row_idx], f"{yr}", transform=year_trans, ha="center", va="center", rotation=90, fontsize=fontsize, clip_on=False)

    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#aaaaaa")
    ax.spines["bottom"].set_linewidth(0.8)
    ax.tick_params(axis="both", length=0)


############################ plot formatting ############################
def italicize_species_legend(leg):
    """Species in a legend written as an italic "G. fortis" (other groups unchanged)."""
    for text in leg.get_texts():
        text.set_text(species_label(text.get_text()))


def style_legend(ax, **kwargs):
    """White legend with a thin frame and species names in italics, with the genus."""
    leg = ax.legend(facecolor="white", framealpha=1.0, **kwargs)
    leg.get_frame().set_linewidth(0.3)
    italicize_species_legend(leg)
    return leg


def add_panel_letters(fig, axes, fontsize=24, pad=12, shift=None, align=None, anchor="ticks"):
    """Bold A, B, C ... above the top left corner of each panel in axes, pad points above the top of the plot area. Each letter starts at the
    left edge of (anchor="ticks") the panel's y axis tick labels, or the axis itself if it has none, or of (anchor="label") everything the
    panel draws, so above its y axis label.
    shift: {panel number (from 0): inches} moves those letters further left; align: lists of panel numbers whose letters are then lined up
    under each other, at the leftmost of them. Call once the layout is final."""
    fig.canvas.draw()  # so the panels' final positions are known
    renderer = fig.canvas.get_renderer()
    to_figure = fig.transFigure.inverted()
    lefts = []
    for k, ax in enumerate(axes):
        tick_labels = [t for t in ax.get_yticklabels() if t.get_visible() and t.get_text() and ax.yaxis.get_tick_params()["labelleft"]]
        edges = [t.get_window_extent(renderer).transformed(to_figure).x0 for t in tick_labels]
        left = ax.get_tightbbox(renderer).transformed(to_figure).x0 if anchor == "label" else min(edges + [ax.get_position().x0])
        lefts.append(left - (shift or {}).get(k, 0) / fig.get_figwidth())
    for group in align or []:
        for k in group:
            lefts[k] = min(lefts[j] for j in group)
    for letter, ax, left in zip(string.ascii_uppercase, axes, lefts):
        top = ax.get_position().y1 + pad / 72 / fig.get_figheight()
        fig.text(left, top, letter, ha="left", va="bottom", fontsize=fontsize, fontweight="bold", color="black")


def save_figure(path, fig=None, pdf=False):
    """Save (and close) a figure with the settings shared by all figures (path relative to figures_ibis/, e.g. main/x.png). pdf: also save it
    as a vector pdf of the same name (for the journal), with its text kept as text."""
    fig = fig or plt.gcf()
    fig.savefig(f"{FIGURES}/{path}", dpi=450, bbox_inches="tight", pad_inches=0.05)
    if pdf:
        with plt.rc_context({"pdf.fonttype": 42}):
            fig.savefig(f"{FIGURES}/{os.path.splitext(path)[0]}.pdf", dpi=450, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def degree_cutoffs(coef, degrees):
    """Kinship coefficients halfway between each degree of relatedness and the next (closest first)."""
    return [(coef[coef["Degree"] == deg]["Kinship_Coefficient"].min() + coef[coef["Degree"] == deg + 1]["Kinship_Coefficient"].max()) / 2 for deg in degrees]


def format_year_axis(ax):
    ax.set_xlabel(None)
    ax.set_xticks(np.arange(1975, 2025, 5))
    ax.set_xlim(1977, 2024)


############################ linear mixed model ############################
def load_loco_grm(spp, chrom):
    """GEMMA centered relatedness matrix of a species' birds built without one chromosome (IBIS chromosome code), and the bird IDs in its order."""
    ids = pd.read_csv(f"{ASSOCIATION}/grm/{spp}/plink.fam", sep=r"\s+", header=None, usecols=[1], dtype=str)[1].to_list()
    return np.loadtxt(f"{ASSOCIATION}/grm/{spp}/loco_chr{chrom}.cXX.txt"), ids


def drop_chrz_missing(K, ids, chrom):
    """For chrZ (IBIS chromosome code), a relatedness matrix and its bird IDs (from load_loco_grm) without the birds with much of chrZ missing
    (chrz_missing_birds); for the autosomes, both unchanged."""
    if load_chromosomes()[chrom] != "Z":
        return K, ids
    keep = ~np.isin(ids, list(chrz_missing_birds()))
    return K[np.ix_(keep, keep)], [i for i, k in zip(ids, keep) if k]


def eigen_grm(K):
    """Eigendecomposition of a relatedness matrix (eigenvalues below 1e-10 set to 0, as in GEMMA)."""
    eigvals, eigvecs = np.linalg.eigh(K)
    eigvals[eigvals < 1e-10] = 0
    return eigvals, eigvecs


def _ml_fit(eigvals, Uty, UtX):
    """Maximum likelihood fit of y = Xb + g + e, with g ~ N(0, sg K) and e ~ N(0, se I), in the eigenbasis of K. The variance ratio
    delta = se / sg is found on a log10 grid from -5 to 5 (as in GEMMA) and refined with Brent's method. Returns b and the log likelihood."""
    n = len(Uty)

    def neg_ll(log_delta):
        d = eigvals + 10 ** log_delta
        UtX_w = UtX / d[:, None]
        b = linalg.solve(UtX_w.T @ UtX, UtX_w.T @ Uty, assume_a="pos")
        sigma2 = np.sum((Uty - UtX @ b) ** 2 / d) / n
        return 0.5 * (n * np.log(2 * np.pi * sigma2) + np.sum(np.log(d)) + n), b

    grid = np.linspace(-5, 5, 41)
    best = grid[np.argmin([neg_ll(x)[0] for x in grid])]
    opt = minimize_scalar(lambda x: neg_ll(x)[0], bounds=(max(best - 0.25, -5), min(best + 0.25, 5)), method="bounded")
    nll, b = neg_ll(opt.x)
    return b, -nll


def lmm_lrt(y, X, eig, test_col=1):
    """Likelihood ratio test of one column of X in a linear mixed model with a relatedness matrix (eig = eigen_grm(K)) as a random effect,
    as in GEMMA -lmm 2: the variance ratio is fit by maximum likelihood separately with and without the column. Returns its effect (beta) and p-value."""
    eigvals, eigvecs = eig
    Uty, UtX = eigvecs.T @ y, eigvecs.T @ X
    b_full, ll_full = _ml_fit(eigvals, Uty, UtX)
    _, ll_null = _ml_fit(eigvals, Uty, np.delete(UtX, test_col, axis=1))
    return b_full[test_col], stats.chi2.sf(max(2 * (ll_full - ll_null), 0), df=1)


############################ kinship to the founder's descendants ############################
def load_max_kin(master):
    """For every fortis / scandens, the kinship to its closest older relative among the founder's descendants (max_kin), which lineage that
    relative is in (max_line), and the kinship cutoffs between degrees of relatedness (1st to 4th; 5th degree and beyond are shown together)."""
    info = master.set_index("meaningful.unique")
    coef = load_all_coef()
    for i in [1, 2]:
        coef[f"year{i}"] = coef[f"Individual{i}"].map(info["year"])
        coef[f"spp{i}"] = coef[f"Individual{i}"].map(info["Species"])

    # include both orientations of each pair, then keep fortis/scandens paired with older descendants of the founder
    swapped = coef.rename(columns={"Individual1": "Individual2", "Individual2": "Individual1", "year1": "year2", "year2": "year1", "spp1": "spp2", "spp2": "spp1"})
    pairs = pd.concat([coef, swapped], ignore_index=True)
    pairs = pairs[pairs["spp1"].isin(FOCAL_SPECIES) & pairs["spp2"].isin(DESCENDANT_LINEAGES) & (pairs["year1"] > pairs["year2"])]

    # closest relative in each lineage for each bird, and which lineage is closest
    pivot = pairs.pivot_table(index=["Individual1", "spp1", "year1"], columns="spp2", values="Kinship_Coefficient", aggfunc="max").reset_index()
    pivot[DESCENDANT_LINEAGES] = pivot[DESCENDANT_LINEAGES].fillna(0)
    pivot["max_line"] = pivot[DESCENDANT_LINEAGES].idxmax(axis=1).astype(CategoricalDtype(categories=DESCENDANT_LINEAGES, ordered=True))
    pivot["max_kin"] = pivot[DESCENDANT_LINEAGES].max(axis=1)
    pivot = pivot.sort_values(by="max_line")
    pivot["year1"] = pivot["year1"].astype(int)
    return pivot, degree_cutoffs(coef, range(1, 5))


def plot_max_kin(axes, pivot, cutoffs, y_limits=(-0.002, 0.25), point_size=50):
    """One panel per focal species (axes sharing their y axis): each bird's kinship to its closest relative among the founder's descendants
    against its first year, colored by that relative's lineage, with the degrees of relatedness marked on the right of the last panel."""
    for ax, spp in zip(axes, FOCAL_SPECIES):
        sns.scatterplot(x="year1", y="max_kin", hue="max_line", data=pivot[pivot["spp1"] == spp], palette=COLOR_MAP, s=point_size, alpha=0.6, ax=ax, zorder=2)

        # circle the first degree Big Birds
        target_point = pivot[(pivot["spp1"] == spp) & (pivot["max_line"] == "Big Birds") & (pivot["max_kin"] > cutoffs[0])]
        if not target_point.empty:
            sns.scatterplot(data=target_point, x="year1", y="max_kin", facecolor="none", edgecolor="black", s=point_size, linewidth=1, zorder=3, ax=ax)

        ax.set_xlabel(None)
        ax.set_ylabel("Kinship coefficient to closest relative")
        ax.set_title(species_label(spp))
        style_legend(ax, title=None, loc="upper left")
        ax.grid(axis="y")
        ax.set_xticks(np.arange(1975, 2025, 5))
        ax.set_ylim(*y_limits)
        ax.set_xlim(1978, 2024)
        sns.despine(top=True, right=True, ax=ax)

        # show the cutoffs between degrees of relatedness
        for c in cutoffs:
            ax.axhline(y=c, color="lightgray", linewidth=1, zorder=1)
    axes[0].get_legend().remove()

    # degree-of-relatedness labels on the right side of the last panel
    boundaries = [y_limits[1]] + cutoffs + [y_limits[0]]
    midpoints = [(boundaries[i] + boundaries[i + 1]) / 2 for i in range(len(boundaries) - 1)]
    ax2 = axes[-1].twinx()
    ax2.set_ylim(*y_limits)
    ax2.set_yticks(midpoints)
    ax2.set_yticklabels(["1st", "2nd", "3rd", "4th", "5th+"])
    ax2.tick_params(axis="y", length=0)
    ax2.grid(False)
    sns.despine(top=True, right=True, ax=ax2)
