import os
import sys
from common import BASELINE_SPECIES, DATASET, EXCLUDED_SPECIES, REPO, load_master, negative_controls

# the birds for the inbreeding analyses: every Daphne bird of the IBIS dataset (all Daphne birds in the full vcf) except G. magnirostris,
# and, for F, each baseline species' birds alive before the founder's descendants (first year < 1987, the negative controls)
master = load_master()
with open(f"{REPO}/tune_trim_ibis/dataset/Daphne_birds_for_ibis.txt") as f:
    ibis_birds = {line.strip() for line in f if line.strip()}
master = master[master["meaningful.unique"].isin(ibis_birds)]
birds = set(master.loc[~master["Species"].isin(EXCLUDED_SPECIES), "meaningful.unique"])
print(f"{len(ibis_birds)} IBIS birds, {len(ibis_birds) - len(birds)} excluded ({', '.join(EXCLUDED_SPECIES)}), {len(birds)} kept")
print(master[master["meaningful.unique"].isin(birds)]["Species"].value_counts().to_string())

early = negative_controls(master)
lists = {"birds.txt": birds}
for spp in BASELINE_SPECIES:
    lists[f"baseline_{spp}.txt"] = set(early.loc[early["Species"] == spp, "meaningful.unique"])


def write_birds(path, birds):
    """Write a list of birds, but never replace an existing file with a different set."""
    if os.path.exists(path):
        with open(path) as f:
            existing = {line.strip() for line in f if line.strip()}
        if existing == birds:
            print(f"{path} already lists the same {len(birds)} birds, keeping it unchanged")
            return
        sys.exit(f"ERROR: {path} differs from the new selection ({len(existing - birds)} only in file, {len(birds - existing)} only in new); not overwriting")
    with open(path, "w") as f:
        f.writelines(f"{bird}\n" for bird in sorted(birds))
    print(f"wrote {len(birds)} birds to {path}")


os.makedirs(DATASET, exist_ok=True)
for name, bird_set in lists.items():
    write_birds(f"{DATASET}/{name}", bird_set)
