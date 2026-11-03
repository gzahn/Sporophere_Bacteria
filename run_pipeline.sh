#!/usr/bin/env bash
# Reproduce every analysis, statistic and figure in the paper. Run from the repository root:
#   bash run_pipeline.sh
# Every command is listed explicitly, in order; nothing is run that is not written here.
#
# Fixed inputs (not regenerated here; see README):
#   data/physeq_objects/16S_V3V4_physeq_object_species.RDS   product of R/00-04 (raw reads, cutadapt,
#                                                           DADA2, SILVA taxonomy; not re-runnable)
#   data/metadata/sporosphere_metadata.csv
#   data/phylogeny/bacterial_ASV_tree.{nwk,rds}              NJ tree of all ASVs (R/06, MAFFT web
#                                                           server; not re-runnable)
#   data/FinalTree_Oct2023.tre                               TraitAM AMF phylogeny
#   output/QC_Stats.RDS, output/lost_samples_metadata.RDS
#
# Seeds are fixed (set.seed(666)) in every script. Approximate run times on a 20-core workstation
# are noted; 08-12 are independent of one another and may be run in parallel after 07.
set -euo pipefail

# 1. PRIMARY ANALYSIS (paired soil rule; weighted UniFrac primary distance) ----------------------
Rscript R/05_Clean_Physeq.R                    # spore, bulk-soil and NEON objects -> data/physeq/
Rscript R/06b_AMF_Phylogeny.R                  # AMF tree pruned to the 17 study species
Rscript R/07_Define_Compartments.R             # endemic endosporic / episporic compartments
Rscript R/08_Host_and_Compartment_Structure.R  # descriptives, sterilized vs unsterilized, substrate
Rscript R/09_Assembly_Drivers.R                # partition and label-swap contrasts (~35 min)
Rscript R/10_Trait_Tests.R                     # trait tests, drop-one, sterilization efficacy (~45 min)
Rscript R/11_Endobacteria.R                    # CaGg and Mycoplasmatales
if [ ! -d data/raw/lastovetsky2024_sra ]; then
  bash R/11b_download_lastovetsky_sra.sh       # 144 MB of Lastovetsky et al. 2024 reads (gitignored)
fi
python3 -I R/11c_compare_cagg_v4.py output/stats/11_cagg_v4.tsv data/raw/lastovetsky2024_sra \
  > output/stats/11_lastovetsky2024_comparison.txt
Rscript R/12_Neutral_Model.R                   # neutral model (Supplement)
Rscript R/13_Figures.R                         # figures -> output/figs/

# 2. SUPPLEMENTARY SOIL-RULE SENSITIVITY ---------------------------------------------------------
# The same compartment, partition and trait scripts with taxa from ANY INVAM bulk soil removed
# (instead of the isolate's matched soil). Outputs go to data/physeq/compartments/supplement/any_soil/
# and output/stats/supplement/any_soil/; nothing from step 1 is overwritten.
Rscript R/07_Define_Compartments.R --soil_rule=any
Rscript R/09_Assembly_Drivers.R --soil_rule=any
Rscript R/10_Trait_Tests.R --soil_rule=any
Rscript R/14_Supplement_Soil_Rule.R            # paired vs any comparison; exploratory low-vs-smooth table
