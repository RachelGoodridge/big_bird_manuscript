import importlib.util
import os
import sys

# shared paths and helpers for the inbreeding (FROH, heterozygosity, F) analyses: the master database, the founder's lineages, and the plotting
# helpers are imported from tune_trim_ibis/scripts/common.py and figures_ibis/scripts/common.py
LOAD_PROXY = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(LOAD_PROXY)
DATASET = f"{LOAD_PROXY}/dataset"

# both helper modules are named common.py, so they are loaded by path under their own names
for name, path in [("ibis_common", f"{REPO}/tune_trim_ibis/scripts/common.py"), ("figures_common", f"{REPO}/figures_ibis/scripts/common.py")]:
    if name not in sys.modules:
        sys.path.insert(0, os.path.dirname(path))  # figures_ibis/scripts/common.py itself imports ibis_common
        spec = importlib.util.spec_from_file_location(name, path)
        sys.modules[name] = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(sys.modules[name])

from ibis_common import FOUNDER, DESCENDANT_LINEAGES, UNSAMPLED_YEARS, load_master, negative_controls  # noqa: E402,F401

EXCLUDED_SPECIES = ["magnirostris"]  # a different species; would distort the allele frequencies bcftools roh uses
BASELINE_SPECIES = ["fortis", "scandens"]  # F is computed with each species' allele frequencies before the founder's descendants (1987)
