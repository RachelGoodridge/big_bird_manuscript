#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p figures

# needs the genotype calls from locus_genotyping/run_all.sh
python scripts/plot_genotype_by_ibd.py      # fortis_G29_x_G27_traits_mean_by_ibd.png and fortis_G03_x_G27_traits_mean_by_ibd.png (A: beak size, B: beak:body ratio),
                                            # Big_Birds_G29_x_G27_traits_mean_by_ibd.png (A-C: body size, beak size, beak:body ratio)
python scripts/plot_fortis_interaction.py   # fortis_G29_x_G27_beak_size_mean_and_interaction.png (A: mean heatmap, B: interaction plot)
