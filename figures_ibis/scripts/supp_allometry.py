import matplotlib.pyplot as plt
from common import add_panel_letters, load_allometry_birds, plot_allometry, save_figure, set_plot_theme, style_legend

set_plot_theme()

# allometric scaling of beak size with body size
birds = load_allometry_birds()
fig, axes = plt.subplots(1, 2, figsize=(14.5, 6))

# A: all birds (except unknowns), fit to only the ground finches
all_birds = birds[~birds["Species"].isin(["unknown", "Unknown"])]
ground = all_birds[all_birds["Species"].isin(["fuliginosa", "fortis", "magnirostris"])]
handles = plot_allometry(axes[0], all_birds, ground, r"fit to $\it{G.\,fuliginosa}$, $\it{G.\,fortis}$, and $\it{G.\,magnirostris}$")

# B: without magnirostris, fuliginosa, hybrids, or unknowns (fit to all birds shown)
no_ground = birds[~birds["Species"].isin(["magnirostris", "fuliginosa", "hybrid", "unknown", "Unknown"])]
plot_allometry(axes[1], no_ground, no_ground, r"excluding $\it{G.\,magnirostris}$, $\it{G.\,fuliginosa}$, and hybrids")

# one legend for both panels (panel A has every group of panel B)
style_legend(axes[1], handles=handles, bbox_to_anchor=(1, 1), loc="upper left")
plt.tight_layout()
add_panel_letters(fig, axes, anchor="label")
save_figure("supplement/allometry.png", fig)
