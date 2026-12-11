#!/usr/bin/env bash
# Step 4 of the inbreeding analyses: runs of homozygosity (ROH) with plink 1.9 --homozyg (sliding windows; no HMM), on the same birds and sites
# as bcftools roh (dataset/autosomes.bed from 01_build_dataset.sh; no LD pruning), as a check of a different method on the bcftools ROH
# (02_roh_bcftools.sh). Fixed settings (plink's defaults, except --homozyg-kb, lowered to 300 kb to match the shortest ROH class):
#   --homozyg-kb 300 --homozyg-snp 100 --homozyg-window-snp 100 --homozyg-gap 500 --homozyg-density 50 --homozyg-window-missing 5
#   --homozyg-window-threshold 0.05
# and a small grid of how many heterozygous calls are tolerated, as bcftools roh's --GTs-only 10 tolerates imputation's false heterozygous
# calls (03_sensitivity.sh):
#   --homozyg-window-het 1 / 3   heterozygous calls allowed in each 100-SNP window
#   --homozyg-het 0 / 3 / none   heterozygous calls allowed in the whole ROH. 0 and 3 (the first grid) split every long ROH: a 5 Mb ROH spans
#                                ~25,000 SNPs here, so a fixed cap on the whole ROH is far stricter for long ROH. "none" (plink's default, no
#                                cap; the windows alone tolerate the errors) was added after the first grid.
# plink names chromosomes 1-28 without "chr" (--autosome-num 95, so chr23-28 are not read as human X/Y/XY/MT); chr1A, chr4A and chrLGE22 keep
# their names (--allow-extra-chr).
# Outputs: roh_plink/het<H>_whet<W>/roh.hom (one ROH per line), .hom.indiv, .log. Run detached, e.g.
#   mkdir -p roh_plink && setsid nohup ./04_roh_plink.sh > roh_plink/roh_plink.log 2>&1 &
# Kept: roh_plink/summary_methods_*.tsv and roh_plink.log (scripts/summarize_roh_methods.py). The plink runs themselves were deleted on
# 2026-12-10 (bcftools --GTs-only 10 is the method used; thinned plink, window-het 2, agreed with it: r = 0.99 / 0.99 / 0.97 for FROH >= 0.3 / 1 /
# 5 Mb); rerun this script to rebuild them.
set -euo pipefail
cd "$(dirname "$0")"

PLINK=/programs/plink_linux_x86_64_20221210/plink  # PLINK v1.90b6.27
DATA=dataset/autosomes
OUT=roh_plink
log() { echo "[$(date '+%F %T')] $*"; }
mkdir -p $OUT

FIXED="--homozyg-kb 300 --homozyg-snp 100 --homozyg-window-snp 100 --homozyg-gap 500 --homozyg-density 50 --homozyg-window-missing 5 \
  --homozyg-window-threshold 0.05"
for het in 0 3 none; do
  for whet in 1 3; do
    run=$OUT/het${het}_whet${whet}
    if [ -e $run ]; then echo "$run already exists; skipping" >&2; continue; fi
    mkdir $run
    log "start het${het}_whet${whet}"
    het_flag=$([ $het = none ] && echo "" || echo "--homozyg-het $het")
    ( $PLINK --bfile $DATA --allow-extra-chr --autosome-num 95 --homozyg $FIXED --homozyg-window-het $whet $het_flag \
        --memory 50000 --out $run/roh > /dev/null
      log "  done het${het}_whet${whet}: $(($(wc -l < $run/roh.hom) - 1)) ROH" ) &
    pids+=($!)
  done
done

# thinned to array-like density (SNPs >= 10 kb apart, --bp-space), the usual way to run --homozyg on whole genomes: at full density a
# 100-SNP window is only ~20 kb, so imputation's scattered false heterozygous calls break nearly every long ROH in the imputed birds even
# without a cap on the whole ROH. A 300 kb ROH then has ~30 SNPs, so windows of 25 SNPs (~250 kb); no cap on heterozygous calls in the ROH.
THIN="--bp-space 10000 --homozyg-kb 300 --homozyg-snp 25 --homozyg-window-snp 25 --homozyg-gap 1000 --homozyg-density 50 \
  --homozyg-window-missing 5 --homozyg-window-threshold 0.05"
for whet in 1 2; do
  run=$OUT/thin10kb_whet${whet}
  if [ -e $run ]; then echo "$run already exists; skipping" >&2; continue; fi
  mkdir $run
  log "start thin10kb_whet${whet}"
  ( $PLINK --bfile $DATA --allow-extra-chr --autosome-num 95 --homozyg $THIN --homozyg-window-het $whet --memory 50000 --out $run/roh > /dev/null
    log "  done thin10kb_whet${whet}: $(($(wc -l < $run/roh.hom) - 1)) ROH" ) &
  pids+=($!)
done
for pid in "${pids[@]}"; do wait $pid; done  # fails if any run failed (see roh_plink/<run>/roh.log)
log "done"
