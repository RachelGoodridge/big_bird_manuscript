#!/usr/bin/env bash
# Step 1 of the inbreeding analyses: the autosomal SNPs of the Daphne birds (no G. magnirostris), lightly filtered, shared by bcftools roh,
# plink --homozyg, heterozygosity and F.
#   birds:  dataset/birds.txt (scripts/select_samples.py), plus the baseline fortis / scandens lists for F
#   sites:  every autosome (all contigs but chrZ); biallelic SNPs still polymorphic in these birds; <= 5% missing genotypes (as for IBIS)
#           no INFO, MAF or per-bird missingness filters (INFO/INFO is kept so imputation quality can be filtered on later if needed)
#   FORMAT: GT only; INFO: INFO plus AN, AC, AF, MAF, F_MISSING recomputed for these birds
# Outputs (dataset/): autosomes.bcf (+ .csi), autosomes.stats (bcftools stats per bird), autosomes_AF.tsv.gz (+ .tbi; allele frequencies for
# bcftools roh), autosomes.{bed,bim,fam} (plink), build.log. Run detached, e.g.
#   setsid nohup ./01_build_dataset.sh > dataset/build.log 2>&1 &
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p dataset

BCFTOOLS=/programs/bcftools-1.20/bin/bcftools
export BCFTOOLS_PLUGINS=/programs/bcftools-1.20/libexec/bcftools
PLINK2=/programs/plink2_linux_20230721/plink2
FULL_VCF=/local/storage/all_birds_highcov_lowcov/autosomes_chrZ_all_highcov_lowcov.vcf.gz
OUT=dataset/autosomes
JOBS=16       # chromosomes processed at once
MAX_MISSING=0.05
log() { echo "[$(date '+%F %T')] $*"; }

if [ -e $OUT.bcf ]; then echo "$OUT.bcf already exists; not overwriting" >&2; exit 1; fi
TMP=dataset/tmp_build
mkdir -p $TMP

log "selecting the birds"
python scripts/select_samples.py

# autosomes in the order of the vcf
$BCFTOOLS index -s $FULL_VCF | cut -f1 | grep -vx chrZ > $TMP/chroms.txt
log "processing $(wc -l < $TMP/chroms.txt) autosomes, $JOBS at a time"
export BCFTOOLS FULL_VCF TMP MAX_MISSING
xargs -P $JOBS -I{} bash -c '
  set -euo pipefail
  $BCFTOOLS view -S dataset/birds.txt -r {} -Ou $FULL_VCF \
    | $BCFTOOLS annotate -x ^INFO/INFO,FORMAT -Ou \
    | $BCFTOOLS +fill-tags -Ou -- -t AN,AC,AF,MAF,F_MISSING \
    | $BCFTOOLS view -m2 -M2 -v snps -c 1:minor -i "INFO/F_MISSING<=$MAX_MISSING" -Ob -o $TMP/{}.bcf
  $BCFTOOLS index $TMP/{}.bcf
  echo "[$(date "+%F %T")]   done {}: $($BCFTOOLS index -n $TMP/{}.bcf) SNPs"
' < $TMP/chroms.txt

log "concatenating"
$BCFTOOLS concat --threads 8 -Ob -o $OUT.bcf $(sed "s|.*|$TMP/&.bcf|" $TMP/chroms.txt)
$BCFTOOLS index --threads 8 $OUT.bcf
log "$($BCFTOOLS index -n $OUT.bcf) SNPs in $OUT.bcf"

log "per-bird counts (bcftools stats)"
$BCFTOOLS stats --threads 8 -s - $OUT.bcf > $OUT.stats

log "allele frequencies for bcftools roh"
$BCFTOOLS query -f '%CHROM\t%POS\t%REF,%ALT\t%INFO/AF\n' $OUT.bcf | bgzip > ${OUT}_AF.tsv.gz
tabix -s1 -b2 -e2 ${OUT}_AF.tsv.gz

log "plink files"
# --autosome-num 95: chr23-chr28 stay autosomes (not plink's human X / Y / XY / MT); chr1A, chr4A and chrLGE22 are kept as extra contigs
$PLINK2 --bcf $OUT.bcf --allow-extra-chr --autosome-num 95 --set-missing-var-ids @:# --threads 16 --make-bed --out $OUT

rm -r $TMP
log "done"
