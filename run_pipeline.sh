#!/usr/bin/env bash
# Reproduce every analysis, statistic and figure in the paper. Run from the repository root:
#   bash run_pipeline.sh
# Every command is listed explicitly, in order; nothing is run that is not written here.
#
# Fixed inputs (not regenerated here; see README):
#   data/physeq_objects/16S_V3V4_physeq_object_species.RDS   product of R/01-04 (raw reads, cutadapt,
#                                                           DADA2, SILVA taxonomy); rebuilt by FROM_RAW=1
#   data/metadata/sporosphere_metadata.csv
#   data/metadata/isolate_origins.csv                      isolate origins from INVAM accession records (R/18)
#   data/FinalTree_Oct2023.tre                              TraitAM AMF phylogeny
#   output/QC_Stats.RDS, output/lost_samples_metadata.RDS
#
# Seeds are fixed (set.seed(666)) in every script. Approximate run times on a 20-core workstation
# are noted; 08-12 (and 08b, 08c) are independent of one another and may be run in parallel after 07;
# 10b needs 09 and 10, 18 needs 07 and 08, and 13 needs everything before it (Figure S4 reads the R/18 tables).
set -euo pipefail

# 0. FROM RAW READS (optional; run with FROM_RAW=1 bash run_pipeline.sh) --------------------------
# Rebuilds the ASV table and phyloseq objects from the raw reads (SRA PRJNA1276452, linked into
# data/raw/ at the metadata fwd_fp_raw / rev_fp_raw paths). Added 2026-11-11 after three positional
# pairing bugs were fixed in R/01, R/02 and R/04 (sample labels had been scrambled at primer trimming).
# Starts clean: stale intermediate folders would be reused by the scripts, so they must not exist.
if [ "${FROM_RAW:-0}" = "1" ]; then
  for d in data/raw/filtN data/raw/cutadapt data/ASV_Tables data/clean; do
    [ ! -e "$d" ] || { echo "$d exists; move it aside before FROM_RAW=1"; exit 1; }
  done
  Rscript R/01_Trim_Adaptors.R                 # N filter, cutadapt primer removal (341F / 806R)
  Rscript R/02_Build_ASV_Table.R               # DADA2 (filter, errors, pseudo-pooled inference, merge, chimeras); decontam
  Rscript R/03_Assign_Taxonomy.R               # SILVA 138.2 to genus (data/taxonomy/), ASVs with >= 100 reads; no addSpecies
  Rscript R/04_Build_Physeq.R                  # phyloseq objects -> data/physeq_objects/
  # the ASV set changes, so the bacterial tree must be rebuilt: move the old one aside
  if [ -f data/phylogeny/bacterial_ASV_tree_ME.rds ]; then
    old=data/phylogeny/superseded_$(date +%Y%m%d_%H%M%S); mkdir -p "$old"
    mv data/phylogeny/bacterial_ASV_tree_ME* data/phylogeny/bacterial_ASV_alignment_RNA.rds "$old"/ 2>/dev/null || true
  fi
fi

# 1. PRIMARY ANALYSIS (paired soil rule; weighted UniFrac primary distance) ----------------------
Rscript R/05_Clean_Physeq.R                    # spore, bulk-soil and NEON objects -> data/physeq/
# ME tree of all spore-pool ASVs. Built only if missing; delete
# data/phylogeny/bacterial_ASV_tree_ME.rds to force a rebuild after R/05 changes the ASV set.
if [ ! -f data/phylogeny/bacterial_ASV_tree_ME.rds ]; then
  Rscript R/06_Add_Phylogeny.R                 # DECIPHER RNA alignment + Treeline ME (TN93+F, 10 rounds), midpoint root (~6 min for 3,261 ASVs)
fi
Rscript R/06b_AMF_Phylogeny.R                  # AMF tree pruned to the 17 study species
Rscript R/07_Define_Compartments.R             # endemic endosporic / episporic compartments
Rscript R/08_Host_and_Compartment_Structure.R  # descriptives, sterilized vs unsterilized, substrate
Rscript R/08b_Substrate_Control.R              # spore-vs-soil scale bar; substrate in the variance partition
Rscript R/08c_Alpha_Diversity.R                # richness and Shannon: contrasts, partition, trait tests
Rscript R/09_Assembly_Drivers.R                # partition and label-swap contrasts (~35 min)
Rscript R/10_Trait_Tests.R                     # trait tests, drop-one, sterilization efficacy (~45 min)
Rscript R/10b_Effect_Size_CIs.R                # jackknife 95% CIs for every effect size in 08-10
Rscript R/11_Endobacteria.R                    # CaGg and Mycoplasmatales
if [ ! -d data/raw/lastovetsky2024_sra ]; then
  bash R/11b_download_lastovetsky_sra.sh       # 144 MB of Lastovetsky et al. 2024 reads (gitignored)
fi
python3 -I R/11c_compare_cagg_v4.py output/stats/11_cagg_v4.tsv data/raw/lastovetsky2024_sra \
  > output/stats/11_lastovetsky2024_comparison.txt
Rscript R/12_Neutral_Model.R                   # neutral model (Supplement)
Rscript R/18_Origin_Signal.R                   # remnant field-origin signal: region, geography, pairs, habitat, pot generations (~13 min; needs 07, 08)
Rscript R/13_Figures.R                         # figures -> output/figs/ (needs 08c and 10b)

# 2. SUPPLEMENTARY SOIL-RULE SENSITIVITY ---------------------------------------------------------
# The same compartment, partition and trait scripts with taxa from ANY INVAM bulk soil removed
# (instead of the isolate's matched soil). Outputs go to data/physeq/compartments/supplement/any_soil/
# and output/stats/supplement/any_soil/; nothing from step 1 is overwritten.
Rscript R/07_Define_Compartments.R --soil_rule=any
Rscript R/09_Assembly_Drivers.R --soil_rule=any
Rscript R/10_Trait_Tests.R --soil_rule=any
Rscript R/14_Supplement_Soil_Rule.R            # paired vs any comparison; exploratory low-vs-smooth table

# 3. CO-AUTHOR RESOURCES (not paper figures) ---------------------------------------------------
# Tables and plots for exploring taxa; outputs under output/stats/coauthor/ and output/figs/coauthor/.
Rscript R/15_Genus_Tables.R                    # genus-level tables; top-50 genus heatmap and dot plot
Rscript R/16_Venn_Overlaps.R                   # sterilized / unsterilized / soil ASV overlaps, overall and by isolate
Rscript R/17_Genus_Contrasts.R                 # genus contrasts between factor levels (needs R/15); top-50 stacked bars by isolate
