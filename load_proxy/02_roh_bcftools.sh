#!/usr/bin/env bash
# Step 2 of the inbreeding analyses: runs of homozygosity (ROH) of every bird with bcftools roh (HMM), on dataset/autosomes.bcf (01_build_dataset.sh)
#   --GTs-only GT   genotypes only (most birds are imputed, without genotype likelihoods); each genotype is treated as having a Phred-scaled
#                   error of GT. Main setting GT=10 (1 in 10): imputation's false heterozygous calls break long ROH in imputed birds at
#                   GT=30 (1 in 1000), and 10 closes that gap between high coverage and imputed birds of the same era (03_sensitivity.sh).
#                   (GT=30 was run as a sensitivity check and deleted; summaries in sensitivity/ and roh_plink/.)
#   --AF-file       allele frequencies of the 3,655 birds (dataset/autosomes_AF.tsv.gz): how likely each site is homozygous outside a ROH
#   -m              the genetic maps (/local/storage/gmap_files, converted to bcftools' "position rate cM" format), so the HMM's transition
#                   probabilities follow the recombination rate; other HMM settings are bcftools' defaults
# All ROH are written (no length / quality cutoff here); the cutoffs are applied when FROH is computed (scripts/build_table.py).
# Outputs (roh_bcftools/gt<GT>/): one file per chromosome (RG lines: sample, chromosome, start, end, length, number of markers, quality; deleted once merged),
# merged into roh_bcftools/gt<GT>/roh.tsv.gz. Run detached, e.g. (GT defaults to 10)
#   mkdir -p roh_bcftools/gt10 && setsid nohup ./02_roh_bcftools.sh 10 > roh_bcftools/gt10/roh.log 2>&1 &
set -euo pipefail
cd "$(dirname "$0")"
GT=${1:-10}
RUN=roh_bcftools/gt$GT
mkdir -p roh_bcftools/gmap $RUN/per_chrom

BCFTOOLS=/programs/bcftools-1.20/bin/bcftools
GMAP_DIR=/local/storage/gmap_files
DATA=dataset/autosomes
JOBS=16
log() { echo "[$(date '+%F %T')] $*"; }

if [ -e $RUN/roh.tsv.gz ]; then echo "$RUN/roh.tsv.gz already exists; not overwriting" >&2; exit 1; fi

# genetic maps in bcftools roh's format: position, rate (cM/Mb, to the next position), cM
$BCFTOOLS index -s $DATA.bcf | cut -f1 > roh_bcftools/chroms.txt
while read -r chrom; do
  tail -n +2 $GMAP_DIR/$chrom.gmap | sort -k1,1n | awk '{pos[NR] = $1; cm[NR] = $3}
    END {print "position COMBINED_rate(cM/Mb) Genetic_Map(cM)"
         for (i = 1; i <= NR; i++) {rate = (i < NR && pos[i + 1] > pos[i]) ? (cm[i + 1] - cm[i]) / (pos[i + 1] - pos[i]) * 1e6 : 0; print pos[i], rate, cm[i]}}' \
    > roh_bcftools/gmap/$chrom.txt
done < roh_bcftools/chroms.txt

log "bcftools roh --GTs-only $GT on $(wc -l < roh_bcftools/chroms.txt) chromosomes, $JOBS at a time"
export BCFTOOLS DATA GT RUN
xargs -P $JOBS -I{} bash -c '
  set -euo pipefail
  $BCFTOOLS roh --GTs-only $GT --AF-file $DATA"_AF.tsv.gz" -m roh_bcftools/gmap/{}.txt -r {} -O r -o $RUN/per_chrom/{}.txt $DATA.bcf
  echo "[$(date "+%F %T")]   done {}: $(grep -c "^RG" $RUN/per_chrom/{}.txt) ROH"
' < roh_bcftools/chroms.txt

log "merging"
{ echo -e "sample\tchrom\tstart\tend\tlength\tn_markers\tquality"
  while read -r chrom; do grep "^RG" $RUN/per_chrom/$chrom.txt | cut -f2-; done < roh_bcftools/chroms.txt
} | gzip > $RUN/roh.tsv.gz
log "$(zcat $RUN/roh.tsv.gz | tail -n +2 | wc -l) ROH in $RUN/roh.tsv.gz"
rm -r $RUN/per_chrom  # all merged into roh.tsv.gz
log "done"
