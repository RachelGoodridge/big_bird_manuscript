#!/usr/bin/env bash
# Step 3 of the inbreeding analyses: do the high coverage birds have more ROH than the imputed birds because of imputation errors (false
# heterozygous calls breaking ROH)? bcftools roh as in 02_roh_bcftools.sh (whose ROH are the baseline, "gt30"), changed one thing at a time,
# on four test chromosomes (chr1A, chr5, chr6, chr7: ~10% of the genome); scripts/summarize_sensitivity.py compares the tests.
#   gt20, gt15, gt10 --GTs-only 20 / 15 / 10 instead of 30: each genotype trusted less, so more false heterozygous calls are tolerated in a ROH
#                    (gt15 was added after the first run, to check that 10 is not a knife-edge choice)
#   info90           only sites imputed well (INFO/INFO >= 0.9)
#   info90_maf05     only sites imputed well and common (INFO >= 0.9, MAF >= 0.05)
#   gp90_2022        the 2022 birds (the only imputed birds with genotype probabilities in the full vcf), with their uncertain genotypes (no
#                    genotype with probability >= 0.9) set to missing
#   (ROH length cutoffs need no new run: they are applied in the summary)
#   chrZ             the same birds both ways: the 9 males with high coverage data and imputed chrZ (diploid in males), both versions of
#                    their chrZ on the sites of the imputed chrZ, with allele frequencies of the imputed chrZ
# Outputs: sensitivity/<test>/<chrom>.txt (bcftools roh RG lines), sensitivity/chrZ/, sensitivity/sensitivity.log. Run e.g.
#   ./03_sensitivity.sh > sensitivity/sensitivity.log 2>&1
# Kept: sensitivity/summary_*.tsv and sensitivity.log (scripts/summarize_sensitivity.py). The per-test ROH files and the genome-wide gt30 run
# (roh_bcftools/gt30) were deleted on 2026-12-10 after the choice of --GTs-only 10; rerun this script (and 02_roh_bcftools.sh 30) to rebuild them.
set -euo pipefail
cd "$(dirname "$0")"

BCFTOOLS=/programs/bcftools-1.20/bin/bcftools
export BCFTOOLS_PLUGINS=/programs/bcftools-1.20/libexec/bcftools
FULL_VCF=/local/storage/all_birds_highcov_lowcov/autosomes_chrZ_all_highcov_lowcov.vcf.gz
LOW_COV_Z=/local/storage/all_birds_highcov_lowcov/chrZ_dap_phased_filt.vcf.gz
GMAP_DIR=/local/storage/gmap_files
DATA=dataset/autosomes
AF=${DATA}_AF.tsv.gz
OUT=sensitivity
CHROMS="chr1A chr5 chr6 chr7"
JOBS=16
log() { echo "[$(date '+%F %T')] $*"; }

for t in gt20 gt15 gt10 info90 info90_maf05 gp90_2022 chrZ; do
  if [ -e $OUT/$t ]; then echo "$OUT/$t already exists; not overwriting" >&2; exit 1; fi
  mkdir -p $OUT/$t
done

log "bird lists"
python scripts/select_sensitivity_birds.py

# every autosomal test x chromosome as one command, run JOBS at a time
GP_MASK='FMT/GP[:0]<0.9 & FMT/GP[:1]<0.9 & FMT/GP[:2]<0.9'
for c in $CHROMS; do
  ROH="$BCFTOOLS roh --AF-file $AF -m roh_bcftools/gmap/$c.txt -O r"
  echo "$ROH --GTs-only 20 -r $c -o $OUT/gt20/$c.txt $DATA.bcf"
  echo "$ROH --GTs-only 15 -r $c -o $OUT/gt15/$c.txt $DATA.bcf"
  echo "$ROH --GTs-only 10 -r $c -o $OUT/gt10/$c.txt $DATA.bcf"
  echo "$BCFTOOLS view -r $c -i 'INFO/INFO>=0.9' -Ou $DATA.bcf | $ROH --GTs-only 30 -o $OUT/info90/$c.txt -"
  echo "$BCFTOOLS view -r $c -i 'INFO/INFO>=0.9 && INFO/MAF>=0.05' -Ou $DATA.bcf | $ROH --GTs-only 30 -o $OUT/info90_maf05/$c.txt -"
  # the 2022 birds' genotypes (with GP) from the full vcf at the analysis sites, uncertain genotypes masked (the count is in gp90_2022/<chrom>.log)
  echo "$BCFTOOLS query -r $c -f '%CHROM\t%POS\n' $DATA.bcf > $OUT/gp90_2022/$c.sites && $BCFTOOLS view -S $OUT/birds_2022.txt -r $c -T $OUT/gp90_2022/$c.sites -m2 -M2 -v snps -Ou $FULL_VCF | $BCFTOOLS +setGT -Ou -- -t q -n . -i '$GP_MASK' 2> $OUT/gp90_2022/$c.log | $ROH --GTs-only 30 -o $OUT/gp90_2022/$c.txt -"
done > $OUT/commands.txt
log "running $(wc -l < $OUT/commands.txt) autosomal tests, $JOBS at a time"
xargs -P $JOBS -d '\n' -n 1 bash -c 'set -euo pipefail; eval "$1"' _ < $OUT/commands.txt
for t in gt20 gt15 gt10 info90 info90_maf05 gp90_2022; do
  log "  $t: $(cat $OUT/$t/*.txt | grep -c '^RG') ROH"
done
grep -h Filled $OUT/gp90_2022/*.log | sed 's/^/  gp90_2022 masked: /'

# chrZ of the same males, high coverage (full vcf) and imputed (sample names + "_imputed"), on the imputed chrZ's sites, called in both
log "chrZ: high coverage vs imputed for $(wc -l < $OUT/chrZ_males.txt) males"
Z=$OUT/chrZ
$BCFTOOLS query -f '%CHROM\t%POS\n' $LOW_COV_Z > $Z/imputed_sites.tsv
$BCFTOOLS view -S $OUT/chrZ_males.txt -r chrZ -T $Z/imputed_sites.tsv -m2 -M2 -v snps -Ob -o $Z/high_coverage.bcf $FULL_VCF
$BCFTOOLS view -S $OUT/chrZ_males.txt -m2 -M2 -v snps -Ob -o $Z/imputed_tmp.bcf $LOW_COV_Z
$BCFTOOLS query -l $Z/imputed_tmp.bcf | sed 's/$/_imputed/' > $Z/imputed_names.txt
$BCFTOOLS reheader -s $Z/imputed_names.txt -o $Z/imputed.bcf $Z/imputed_tmp.bcf && rm $Z/imputed_tmp.bcf
$BCFTOOLS index $Z/high_coverage.bcf && $BCFTOOLS index $Z/imputed.bcf
$BCFTOOLS merge -m none $Z/high_coverage.bcf $Z/imputed.bcf -Ou | $BCFTOOLS +fill-tags -Ou -- -t F_MISSING \
  | $BCFTOOLS view -i 'INFO/F_MISSING==0' -Ob -o $Z/merged.bcf
$BCFTOOLS index $Z/merged.bcf
log "  $($BCFTOOLS index -n $Z/merged.bcf) chrZ sites called in both versions of every male"
$BCFTOOLS query -f '%CHROM\t%POS\t%REF,%ALT\t%INFO/AF\n' $LOW_COV_Z | bgzip > $Z/AF.tsv.gz && tabix -s1 -b2 -e2 $Z/AF.tsv.gz
tail -n +2 $GMAP_DIR/chrZ.gmap | sort -k1,1n | awk '{pos[NR] = $1; cm[NR] = $3}
  END {print "position COMBINED_rate(cM/Mb) Genetic_Map(cM)"
       for (i = 1; i <= NR; i++) {rate = (i < NR && pos[i + 1] > pos[i]) ? (cm[i + 1] - cm[i]) / (pos[i + 1] - pos[i]) * 1e6 : 0; print pos[i], rate, cm[i]}}' \
  > $Z/gmap.txt
$BCFTOOLS roh --GTs-only 30 --AF-file $Z/AF.tsv.gz -m $Z/gmap.txt -O r -o $Z/roh.txt $Z/merged.bcf
log "  chrZ: $(grep -c '^RG' $Z/roh.txt) ROH"
log "done"
