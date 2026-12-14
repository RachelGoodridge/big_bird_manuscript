# Big Bird manuscript analyses

Code, small data tables and figures for the manuscript on the Big Bird lineage of Darwin's finches on Daphne Major. The lineage was founded by a
*G. conirostris* immigrant (the "founder"). The analyses trace the founder's identity-by-descent (IBD) segments through the *G. fortis* and
*G. scandens* populations and relate them to beak morphology.

Each analysis has its own directory. Most directories hold numbered shell steps (`01_*.sh`, `02_*.sh`, ...) or a `run_all.sh` that runs them in
order, with the Python or R code in `scripts/`. Large intermediate files (VCFs, plink files, IBIS output) are not tracked; see `.gitignore`.
The main figures are linked under [Figures](#figures), and input data that live outside this repository are listed under
[External data](#external-data).

The directories below follow the order of the Materials and Methods. "Requirements" lists the other directories that must be run first and
the external data each one reads. Shared code (bird metadata in `tune_trim_ibis/scripts/common.py`, plot settings and IBD loaders in
`figures_ibis/scripts/common.py`) is imported directly and needs nothing to be run. The shared metadata loader reads the master database, the
Big Bird list and the VCF sample list, so nearly every directory needs those three; they are not repeated in the tables.

## Analyses that do not use IBD

### 1. `genetic_sex_check/`

Genetic sex from read depth (chr4:chrZ depth ratio) compared with the sex recorded in the database.

**Main outputs:** `sex_check.png`

**Requirements:**
- reference panel VCF
- 2022 read depths
- genome index

### 2. `ancestry_estimates/`

ADMIXTURE and PCA ancestry estimates. `training_new/` runs ADMIXTURE (K = 2–12) on a balanced training set of 144 birds from nine species. `whole_data_new/` projects every bird onto the K = 9 allele frequencies. `whole_data_old/` is an earlier version of the analysis that is no longer used. `master.R` loads the same bird metadata as the Python code.

**Main outputs:** `whole_data_new/admixture/finches.9.Q` (not tracked)

**Requirements:**
- full VCF
- reference panel sample table
- Daphne ancestry table

### 3. `species_re-classification_ML/`

Verifies the field species assignments of the 2022 birds with a random forest classifier (beak PCs, body weight and ancestry), trained on birds sampled before 2022.

**Main outputs:** figures next to the script

**Requirements:** `ancestry_estimates/`

### 4. `locus_genotyping/`

Genotypes at the six large-effect beak loci of Enbody et al. (2023). Birds without published genotypes (the founder, Big Birds, the 2022 birds) are called from a per-locus PCA. Also allele frequencies over time and, using IBD, genotype vs IBD at each locus.

**Main outputs:** `output/genotypes_G*.csv`

**Requirements:**
- `tune_trim_ibis/` (for the genotype vs IBD figure only)
- full VCF
- `data/` (locus genotypes from Enbody et al. 2023)

### 5. `load_proxy/`

Inbreeding over time as a proxy for genetic load: runs of homozygosity (bcftools roh), heterozygosity and F, plotted for the B line, the Big Birds and the *G. scandens* descendants.

**Main outputs:** `inbreeding_per_bird.tsv`

**Requirements:**
- `tune_trim_ibis/` (its bird list only)
- full VCF
- phased chrZ VCF
- genetic maps
- genome index
- reference panel sample list
- 2022 sample list

## IBD detection

### 1. `tune_trim_ibis/`

The main IBD analysis, which every analysis of IBD depends on. Builds the SNP set and plink dataset, tunes the IBIS parameters on positive and negative controls, runs IBIS on all birds, removes likely false-positive regions (where negative controls share IBD with the founder) and repeats the filtering for each negative control.

**Main outputs:**
- `output/` (segments, kinship, trimmed founder segments; not tracked)
- `trimming/exclude.bed`
- `results.csv` (parameter tuning)

**Requirements:**
- full VCF
- genetic maps

### 2. `espanola_controls/`

Robustness check that the IBD with the founder is founder-specific, not background haplotype sharing that any *G. conirostris* would show. Reruns IBIS with the founder and 10 *G. conirostris* from Española (never recorded on Daphne) as focal birds, each compared with every Daphne bird under the same SNPs, parameters, threshold and excluded regions. Also tests a stricter filter (segments merged across ≤1 cM gaps, blocks <5.375 cM removed).

**Main outputs:**
- `output/` (not tracked)
- `min_length_merge1cM/` (not tracked)

**Requirements:**
- `tune_trim_ibis/`
- full VCF

### 3. `pedigree_check/`

Checks IBIS kinship and degree calls against the field pedigree: the union of all parentage sources (master database and pedigree files), and the kinship of each recorded parent–offspring pair.

**Main outputs:**
- `data/pedigree_union_all_sources.tsv`
- `data/pedigree_kinship.tsv`

**Requirements:**
- `tune_trim_ibis/`
- pedigree files

## Analyses of founder-derived IBD

### 1. `drought_survivorship/`

Survival through the 2004 drought in relation to beak size, IBD with the founder and beak-locus genotypes.

**Main outputs:** figures only

**Requirements:**
- `tune_trim_ibis/`
- `locus_genotyping/`
- `data/table_of_drought_fortis.csv` (survival from Enbody et al. 2023)

### 2. `ibd_phenotype_association/`

GWAS-style association between IBD with the founder and body and beak traits, in 100 kb windows along the genome, separately for *G. fortis* and *G. scandens*. Each window is tested with a linear mixed model (sex, genome-wide IBD and, for beak PCs, PC(Body Size) as covariates; leave-one-chromosome-out GRMs from GEMMA as a random effect), with Manhattan and diagnostic plots.

**Main outputs:** `output/ibd_phenotype_association.csv`

**Requirements:** `tune_trim_ibis/` (IBD segments and plink dataset for the GRMs)

### 3. `chr6_haplotypes/`

Tests whether *G. scandens* carrying IBD with the founder in the chromosome 6 region (10–30.5 Mb) carry founder-introduced haplotypes. PCA of the region; FST between a *G. conirostris*–*G. magnirostris* group (*G. conirostris* from Española, the founder, high-ancestry Daphne *G. magnirostris*) and *G. scandens* without IBD; and genotypes of all groups at the diagnostic SNPs in the FST peak.

**Main outputs:**
- `data/birds.tsv`
- `output/fst_*.tsv`

**Requirements:**
- `tune_trim_ibis/`
- `ancestry_estimates/`
- full VCF
- genetic maps (chr6)

### 4. `epistasis/`

Interactions between beak loci (e.g. G29 × G27) on beak and body traits, by IBD.

**Main outputs:** figures only

**Requirements:**
- `tune_trim_ibis/`
- `locus_genotyping/`

## Figures

The main figures are assembled last, from the output of the analyses above.

| Figure | File | Made in |
|---|---|---|
| 1 | [figure1.pdf](illustrations/figures/figure1.pdf) | `illustrations/` |
| 2 | [figure2.pdf](figures_ibis/main/figure2.pdf) | `figures_ibis/` |
| 3 | [figure3.pdf](figures_ibis/main/figure3.pdf) | `figures_ibis/` |
| 4 | [figure4.pdf](figures_ibis/main/figure4.pdf) | `figures_ibis/` |

`figures_ibis/` also makes most supplementary figures (in `figures_ibis/supplement/`). Its `run_all.sh` lists which script makes which
figure. Every other directory also saves its own figures, in its `figures/` folder or next to its scripts; some of these are supplementary
figures.

### 1. `illustrations/`

Hand-made panels: the Galápagos map, the founder timeline, a simplified founder pedigree and the population schematic for figure 3. Also assembles figure 1.

**Main outputs:** `figures/figure1.pdf`

**Requirements:**
- `ancestry_estimates/`
- `data/` (map outlines, bird drawing)

### 2. `figures_ibis/`

Assembles main figures 2–4 and most supplementary figures.

**Main outputs:**
- `main/`
- `supplement/`

**Requirements:**
- `tune_trim_ibis/`
- `ancestry_estimates/`
- `locus_genotyping/`
- `ibd_phenotype_association/`
- `chr6_haplotypes/`

## External data

Paths are relative to `/local/storage/` unless absolute. The names in bold are those used in the Requirements lists above.

**1. Sequence data**
- **full VCF**: `all_birds_highcov_lowcov/autosomes_chrZ_all_highcov_lowcov.vcf.gz`
- **phased chrZ VCF**: `all_birds_highcov_lowcov/chrZ_dap_phased_filt.vcf.gz`
- **reference panel VCF**: `unphased_reference_panel/finches_sentieon_concat_SNPs_fil_setGT_PASS_BIALLELIC_ACf.vcf.gz`
- **2022 read depths**: `/SSD/reg259/finch_genome_imputation/project/results` (samtools depth output of the imputation pipeline)

**2. Sample lists**
- **VCF sample list**: `all_birds_highcov_lowcov/samples.txt`
- **reference panel sample list**: `unphased_reference_panel/samples.txt`
- **2022 sample list**: `Daphne_2022/samples.txt`

**3. Bird records**
- **master database**: `all_birds_highcov_lowcov/Finch_Database_V2.csv`
- **Big Bird list**: `BigBirds/BigBirds.csv`
- **pedigree files**: `Daphne_traits/all_finch_fams_V2_trios.fam` and `Daphne_traits/seq_fams_pedigree_trios.csv`

**4. Reference genome and maps**
- **genetic maps**: `gmap_files/` (pedigree-based recombination maps of Enbody et al. 2023)
- **genome index**: `reference_small_tree_finch/small_tree_finch_genome.fna.fai`

**5. ADMIXTURE training-set selection**
- **reference panel sample table**: `unphased_reference_panel/finches_sentieon_concat_SNPs_fil_setGT_PASS_BIALLELIC_ACf.csv` (species and island of each panel bird)
- **Daphne ancestry table**: `Daphne_pruned/Daphne_neutral_aims_pruned_not2022.csv` (ancestry estimates of Enbody et al. 2023)

## Software

- Command-line tools: IBIS v1.20.9 (executable at `/SSD/reg259/ibis/ibis`), bcftools v1.21 (with bgzip and tabix), PLINK 1.9 and 2.0, ADMIXTURE v1.3.0, GEMMA v0.98.5,
  samtools v1.21
- Python: numpy, pandas, scipy, statsmodels, scikit-learn, matplotlib, seaborn, pandas_plink, geopandas, shapely, pyproj
- R: tidyverse (dplyr, tidyr), ggpubr, ggridges, ggnewscale, patchwork, gridExtra

## Data availability

Raw sequencing reads for the 2022 samples are in the NCBI Sequence Read Archive under BioProject PRJNA[XXXXXX]. Previously published data
are available as described in Enbody et al. (2023). The genotype imputation pipeline is at
https://github.com/RachelGoodridge/finch_genome_imputation.

## Citation

Manuscript in preparation.
