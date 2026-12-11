import os
import subprocess
import pandas as pd
from common import DATASET, LOAD_PROXY, load_master
from ibis_common import database_sex

# the birds for two of the sensitivity tests (03_sensitivity.sh):
#   birds_2022.txt   the analysis birds sequenced in 2022, the only imputed birds whose genotype probabilities (FORMAT/GP) are in the full vcf
#   chrZ_males.txt   the male analysis birds with both high coverage data (their chrZ in the full vcf) and low coverage, imputed chrZ
#                    (chrZ_dap_phased_filt.vcf.gz); males, as their chrZ is diploid
OUT = f"{LOAD_PROXY}/sensitivity"
BCFTOOLS = "/programs/bcftools-1.20/bin/bcftools"
HIGH_COV = "/local/storage/unphased_reference_panel/samples.txt"
LOW_COV_Z = "/local/storage/all_birds_highcov_lowcov/chrZ_dap_phased_filt.vcf.gz"
SAMPLES_2022 = "/local/storage/Daphne_2022/samples.txt"

birds = set(pd.read_csv(f"{DATASET}/birds.txt", header=None)[0])
read_list = lambda path: {line.strip() for line in open(path) if line.strip()}
low_cov_z = set(subprocess.run([BCFTOOLS, "query", "-l", LOW_COV_Z], check=True, capture_output=True, text=True).stdout.split())

master = load_master().set_index("meaningful.unique")
sex = database_sex(master.reset_index()).set_axis(master.index)  # 0 = male, 1 = female
both = birds & read_list(HIGH_COV) & low_cov_z
lists = {"birds_2022.txt": birds & read_list(SAMPLES_2022), "chrZ_males.txt": {b for b in both if sex.get(b) == 0}}
print(f"{len(both)} analysis birds with both high coverage and imputed chrZ, {len(lists['chrZ_males.txt'])} of them male")

os.makedirs(OUT, exist_ok=True)
for name, bird_set in lists.items():
    with open(f"{OUT}/{name}", "w") as f:
        f.writelines(f"{bird}\n" for bird in sorted(bird_set))
    print(f"wrote {len(bird_set)} birds to {OUT}/{name}")
