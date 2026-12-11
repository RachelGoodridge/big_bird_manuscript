#!/usr/bin/env bash
# Step 5 of the inbreeding analyses: inbreeding coefficients F (plink 1.9 --het: F = (observed - expected homozygous genotypes) / (number of
# sites - expected), with expected homozygosity from given allele frequencies), on dataset/autosomes.bed (01_build_dataset.sh).
#   allele frequencies (--read-freq) of the birds before the founder's descendants (year < 1987, scripts/select_samples.py):
#     combined   fortis + scandens (121 birds; the main F)
#     fortis     fortis only (88)
#     scandens   scandens only (33)
#   sites: thinned to SNPs >= 10 kb apart (--bp-space 10000, ~92k SNPs, as LD pruning), and all 5.1M SNPs with the combined frequencies (F does
#   not need independent sites for its point estimate; LD only makes its sampling error larger)
# Heterozygosity needs no run: it is each bird's heterozygous genotypes (PSC nHets in dataset/autosomes.stats) per site / per bp, in step 6.
# Outputs (het_F/): thinned.bed/.bim/.fam, freq_<baseline>.frq, F_<baseline>_thinned.het, F_combined_all.het, logs.
set -euo pipefail
cd "$(dirname "$0")"

PLINK=/programs/plink_linux_x86_64_20221210/plink  # PLINK v1.90b6.27
DATA=dataset/autosomes
OUT=het_F
CHR="--allow-extra-chr --autosome-num 95"
log() { echo "[$(date '+%F %T')] $*"; }

if [ -e $OUT ]; then echo "$OUT already exists; not overwriting" >&2; exit 1; fi
mkdir $OUT

log "thinning to SNPs >= 10 kb apart"
$PLINK --bfile $DATA $CHR --bp-space 10000 --make-bed --out $OUT/thinned > /dev/null
log "  $(wc -l < $OUT/thinned.bim) SNPs"

# baseline bird lists as plink --keep files (FID 0)
awk '{print 0, $1}' dataset/baseline_fortis.txt > $OUT/keep_fortis.txt
awk '{print 0, $1}' dataset/baseline_scandens.txt > $OUT/keep_scandens.txt
cat $OUT/keep_fortis.txt $OUT/keep_scandens.txt > $OUT/keep_combined.txt

for base in combined fortis scandens; do
  log "$base: $(wc -l < $OUT/keep_$base.txt) baseline birds"
  $PLINK --bfile $OUT/thinned $CHR --keep $OUT/keep_$base.txt --freq --out $OUT/freq_${base}_thinned > /dev/null
  $PLINK --bfile $OUT/thinned $CHR --read-freq $OUT/freq_${base}_thinned.frq --het --out $OUT/F_${base}_thinned > /dev/null
done

log "combined, all sites"
$PLINK --bfile $DATA $CHR --keep $OUT/keep_combined.txt --freq --out $OUT/freq_combined_all > /dev/null
$PLINK --bfile $DATA $CHR --read-freq $OUT/freq_combined_all.frq --het --out $OUT/F_combined_all > /dev/null
log "done"
