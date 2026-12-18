import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.gridspec import GridSpec
from common import (FOCAL_SPECIES, GROUPS, add_freq_colorbar, add_panel_letters, chromosome_lengths, founder_ibd_per_bird, ibd_frequency_profiles,
                    italicize_species_legend, load_bim, load_chromosome_labels, load_master, order_groups, plot_ibd_over_time, plot_ibd_track,
                    save_figure, set_plot_theme, yearly_summary)

set_plot_theme()
# larger text than the shared theme, since this figure is shrunk more to fit the page (only affects this script)
plt.rcParams.update({"axes.labelsize": 22, "xtick.labelsize": 18, "ytick.labelsize": 18})
POINT_SCALE = 3  # larger points and thicker lines than the shared figures
LINE_SCALE = 2
YEARS = [2002, 2022]  # IBD tracks, top to bottom within each species
BIN_SIZE = 0.1


########################### LOAD DATA ###########################
master = load_master()

# (a-c) fraction of SNPs in IBD with the founder for every bird, and per year averages / carrier frequencies
birds = founder_ibd_per_bird(master)
summary = order_groups(yearly_summary(birds), FOCAL_SPECIES, by=["Year", "Species"])
# panel a's points are drawn with the fortis and scandens shuffled together (neither species always on top), both under the founder's
# lineages; the legend keeps GROUPS' order
birds = order_groups(birds, GROUPS)
focal = birds["Species"].isin(FOCAL_SPECIES)
birds = pd.concat([birds[focal].sample(frac=1, random_state=1), birds[~focal]])

# (d) IBD frequency along the genome in each year, on a color scale shared by both years and species
chr_dict = load_chromosome_labels()
chrom_lengths = chromosome_lengths(load_bim())
profiles = {year: ibd_frequency_profiles(master, year, chrom_lengths, BIN_SIZE) for year in YEARS}
vmax = max(fq.max() for p in profiles.values() for _, fq in p.values())


########################### CREATE PLOT ###########################
# ---------------- layout settings you may want to change (fractions of the figure, except the ratios) ----------------
LEFT, RIGHT, TOP, BOTTOM = 0.05, 0.98, 0.94, 0.07   # outer edges of the plot areas of panels a-c
COLUMN_GAP, ROW_GAP = 0.30, 0.30                    # blank space between panels, relative to the average panel width / height
ROW_HEIGHTS = [1, 0.03, 0.62]                       # panels a-c, the legend, panel d
D_RAISE = 0.03                                      # panel d moved up by this much, closer to the legend
COLORBAR_GAP, COLORBAR_WIDTH = 0.010, 0.008          # between panel d and its colorbar, and the colorbar's width
# ----------------------------------------------------------------------------------------------------------------------
# panels a-c in one row, then their legend in a row of its own, then the genome-wide IBD tracks (d) spanning the full width
fig = plt.figure(figsize=(28, 14))
gs = GridSpec(3, 3, figure=fig, height_ratios=ROW_HEIGHTS, left=LEFT, right=RIGHT, top=TOP, bottom=BOTTOM, wspace=COLUMN_GAP, hspace=ROW_GAP)
ax_a, ax_b, ax_c = [fig.add_subplot(gs[0, i]) for i in range(3)]
ax_d = fig.add_subplot(gs[2, :])
box_d = ax_d.get_position()
ax_d.set_position([box_d.x0, box_d.y0 + D_RAISE, box_d.width, box_d.height])  # its width is set below, once its labels can be measured

handles, labels = plot_ibd_over_time([ax_a, ax_b, ax_c], birds, summary, POINT_SCALE, LINE_SCALE, bird_point_size=25)  # points as in b, c

plot_ibd_track(fig, ax_d, profiles, YEARS, chr_dict, chrom_lengths, vmax, BIN_SIZE, fontsize=17)

# one legend for panels a-c in a row under them, so it covers no data (panel a has every group)
box_legend = gs[1, :].get_position(fig)
leg = fig.legend(handles, labels, loc="center", ncol=len(labels), bbox_to_anchor=(0.5, (box_legend.y0 + box_legend.y1) / 2), frameon=False, fontsize=22,
                 handletextpad=0.1)
italicize_species_legend(leg)

# panel d, with its labels on the left and its colorbar and the colorbar's label on the right, is made exactly as wide as panels a-c with
# theirs: its text starts where panel a's y axis label starts, and the colorbar's label ends where panel c's plot area ends. Everything is
# drawn once to measure how far the labels and the colorbar stick out of panel d, then panel d is narrowed by that much
def colorbar_box(box):
    return [box.x1 + COLORBAR_GAP, box.y0, COLORBAR_WIDTH, box.height]


def figure_box(artist):
    return artist.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())


bbox_d = ax_d.get_position()
colorbar = add_freq_colorbar(fig, colorbar_box(bbox_d), "Reds", vmax, fontsize=18)
fig.canvas.draw()
left_overhang = bbox_d.x0 - figure_box(ax_d).x0
right_overhang = figure_box(colorbar.ax).x1 - bbox_d.x1
left_edge, right_edge = figure_box(ax_a).x0, ax_c.get_position().x1
ax_d.set_position([left_edge + left_overhang, bbox_d.y0, right_edge - right_overhang - left_edge - left_overhang, bbox_d.height])
colorbar.ax.set_position(colorbar_box(ax_d.get_position()))

# the letters start over the panels' y axis labels, A and D lined up; larger, like the rest of this figure's text
add_panel_letters(fig, [ax_a, ax_b, ax_c, ax_d], fontsize=32, pad=16, align=[[0, 3]], anchor="label")
save_figure("main/figure2.png", fig, pdf=True)
