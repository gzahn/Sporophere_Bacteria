# Sporophere_Bacteria

How host identity, host phylogeny and spore traits shape the bacteria living on and inside arbuscular mycorrhizal fungal (AMF) spores.

___

![](https://raw.githubusercontent.com/gzahn/Sporophere_Bacteria/refs/heads/main/output/figs/spore_and_bacteria.png)

## Study design

We sequenced the bacterial 16S rRNA gene (V3–V4) from spores of 28 AMF isolates cultured at INVAM, covering 17 species, 10 genera and 5 families. For each isolate, spores were split into six pools under a dissecting scope. Three pools were surface-sterilized (10% bleach, then 70% ethanol) and three were left untreated. After quality control the data set holds 149 spore pools (74 sterilized, 75 unsterilized) and 3,261 ASVs.

Each isolate's bulk culture substrate was sequenced as well, giving the background community the spores grew in (28 libraries; the WV222-21 library is shallow, 629 reads with one taxon above one read, so that isolate in effect has no soil exclusion). We also sequenced 44 NEON soils spanning a range of *Acaulospora* abundances. These are reserved for a follow-up comparison with particular spore isolates and play no part in the analyses here.

Spore traits (ornamentation height, volume, shape, wall investment) are species-level TraitAM values applied to each isolate.

## Communities analysed

For each isolate:

```
endosporic <- sterile_taxa minus matched_soil_taxa
episporic  <- (unsterile_taxa minus matched_soil_taxa) minus endosporic
```

- **Endemic endosporic community.** ASVs detected in at least one surface-sterilized pool, excluding any ASV with more than one read in the isolate's matched bulk soil. It includes bacteria embedded in the spore wall as well as cytoplasmic bacteria.
- **Endemic episporic community.** ASVs detected in unsterilized pools, excluding matched-soil ASVs and everything in the endosporic community. This is the conservative "only on the spore surface" fraction.
- **Whole-spore community.** The unsterilized pools as sequenced, with nothing removed (`raw_unsterilized` in the statistics tables). The sterilized pools without subtraction appear as `raw_sterilized`.

"Endemic" means not detected in the matched bulk soil. These are operational sequencing categories, and an ASV's compartment is not proof of where it lives. ASVs with fewer than 100 reads are dropped within each compartment after assignment. Matched-soil removal takes out about two-thirds of spore-pool reads, so the endemic compartments are the part of the spore community the substrate does not account for.

A supplementary analysis removes ASVs found in *any* of the 28 bulk soils instead of the matched one. That rule strips about four-fifths of all spore-pool reads, so it serves as a sensitivity check and the matched-soil rule is used everywhere else.

## Statistical framework

Analyses run at the spore-pool level. Isolate-level predictors (traits, AMF phylogeny axes, host labels) are tested by permuting their values among isolates, so all pools of an isolate move together. Each trait is tested given the other traits and AMF phylogeny (PCoA axes 1–3 of the TraitAM tree pruned to the 17 species), both unrestricted and within AMF family. Normalized weighted UniFrac is the primary distance, on a minimum-evolution tree of all spore-pool ASVs built in `R/06` (DECIPHER structure-aware RNA alignment, Treeline balanced minimum evolution on TN93+F-corrected distances, 10 search rounds, midpoint root). Bray-Curtis, Jaccard and unweighted UniFrac are reported in the Supplement. Differences between compartments are tested against a label-swap null in which sterilized and unsterilized labels are shuffled within isolate and the compartments rebuilt. Primary tests use 9,999 permutations, and every script sets `set.seed(666)`. Every effect size (adjusted and partial R², paired differences, standardized coefficients) is reported with a 95% confidence interval from a leave-one-isolate-out jackknife. Matched-soil composition enters the variance partition as its own component, so the host signal is measured beyond the substrate rather than argued around it.

## Repository layout

```
R/                      pipeline scripts, numbered in run order; shared code in R/functions.R
run_pipeline.sh         every command used for the paper, in order
data/
  physeq_objects/       phyloseq objects built from the raw reads by R/01-04
  physeq/               cleaned spore, bulk-soil and NEON objects; compartments/ (and supplement/any_soil/)
  phylogeny/            AMF study-species tree; bacterial ASV tree
  metadata/             sample metadata, TraitAM trait records, isolate origins (INVAM accession records)
output/
  stats/                statistics, NN_*.csv named by producing script; supplement/ for R/14 and the any-soil runs
  figs/                 figures; Figures 1-3 as _wunifrac (main text) and _bray versions
```

## Reproducing the analysis

Everything in the paper, from the raw reads to the last supplementary table, comes from one script run at the repository root:

```bash
FROM_RAW=1 bash run_pipeline.sh   # from raw reads
bash run_pipeline.sh              # from the phyloseq objects in data/physeq_objects/
```

`run_pipeline.sh` lists every command in the order used for the paper, with its arguments. Nothing runs that is not written there.

0. **From raw reads** (optional, `FROM_RAW=1`). `R/01` to `R/04`: N filtering and cutadapt primer removal, DADA2 (pseudo-pooled inference, merging, chimera removal), decontam (prevalence method, threshold 0.1, against two spore-extraction controls and two DNA-extraction blanks), SILVA 138.2 taxonomy to genus for ASVs with at least 100 reads, and phyloseq objects. The raw reads (SRA PRJNA1276452) must be linked into `data/raw/` at the metadata `fwd_fp_raw` / `rev_fp_raw` paths and the SILVA 138.2 DADA2 files (Zenodo 14169026) placed in `data/taxonomy/`. The step refuses to start if intermediate folders from an earlier run exist, and it moves the old bacterial tree aside so `R/06` rebuilds it. It takes about seven hours with 8 worker threads (`SPORO_THREADS`, default 8).

1. **Primary analysis** (`R/05` to `R/13`, including `06`, `08b`, `08c` and `10b`, plus `R/18`, which runs before `R/13`). `R/18` asks whether anything of an isolate's field origin survives 4 to 29 pot-culture cycles at INVAM. It tests region of origin within species, geographic distance and habitat given AMF phylogeny and traits, same-site isolate pairs against matched reference pairs, and the number of pot-culture cycles, using the origins in `data/metadata/isolate_origins.csv`. The number after the dash in an INVAM isolate code counts pot-culture cycles. `R/06` builds the bacterial tree only if `data/phylogeny/bacterial_ASV_tree_ME.rds` is missing; delete that file to rebuild it after a change to the ASV set (minutes for the current 3,261 ASVs; hours for larger sets, mostly on one core). Weighted UniFrac is the primary distance; Bray-Curtis, Jaccard and unweighted UniFrac are computed alongside it for the Supplement. Statistics go to `output/stats/` and figures to `output/figs/`.
2. **Supplementary soil-rule sensitivity.** `R/07`, `R/09` and `R/10` run a second time with `--soil_rule=any`. `R/14` then compares the two soil rules and collects the exploratory low-vs-smooth ornamentation results. Outputs go to `data/physeq/compartments/supplement/any_soil/` and `output/stats/supplement/`; nothing from part 1 is overwritten.

A third part runs `R/15`, `R/16` and `R/17`, which build genus-level tables, Venn diagrams, genus contrasts between factor levels (compartment, treatment, ornamentation, wall investment) and top-50 stacked bar charts by isolate for co-authors exploring the taxa. Their outputs (`output/stats/coauthor/`, `output/figs/coauthor/`) are not part of the paper and are not tracked.

`--soil_rule` is the only command-line argument in the pipeline:

| Script | Argument | Default | Effect |
|---|---|---|---|
| `R/07_Define_Compartments.R` | `--soil_rule=paired\|any` | `paired` | which soil taxa are removed before compartment assignment |
| `R/09_Assembly_Drivers.R` | `--soil_rule=paired\|any` | `paired` | reads the matching compartments; the label-swap null rebuilds compartments with the same rule |
| `R/10_Trait_Tests.R` | `--soil_rule=paired\|any` | `paired` | reads the matching compartments |

From the phyloseq objects, a full run takes about an hour and three-quarters on 16 cores of a 20-core workstation, tree included. `R/08` to `R/12` are independent of one another and can run in parallel once `R/07` has finished.

**Fixed inputs.** `data/metadata/sporosphere_metadata.csv`, `data/metadata/isolate_origins.csv` (origin, habitat, climate, accession year and pot-culture cycles from each INVAM accession record; coordinates are approximate, with their precision recorded) and `data/FinalTree_Oct2023.tre` (TraitAM AMF phylogeny). Without `FROM_RAW=1`, `data/physeq_objects/16S_V3V4_physeq_object_species.RDS` is the input.

`R/11b` downloads 144 MB of reads from Lastovetsky et al. (2024) into `data/raw/` (gitignored). `run_pipeline.sh` calls it only when that folder is missing.

**Sample-label fix (2026-11-11).** Until 2026-11-11, `R/01` paired primer-trimmed files with sample names by position after an alphabetical file listing, so nearly every library carried another sample's name; `R/02` and `R/04` had similar positional pairings. All three now pair by sample name and stop on any mismatch. The metadata and the SRA submission were correct throughout. Results computed before the fix remain in the git history for transparency and must not be used.

**Software.** cutadapt 4.4; R with dada2, ShortRead, decontam, tidyverse, phyloseq, vegan, permute, ape, patchwork, withr, microbiome, Fidelity, rbiom (2.2.1; UniFrac) and DECIPHER (3.4.0; alignment and tree). `R/11c` needs Python 3 (standard library only).

## Project records

`AGENTS.md` records the analysis decisions and the conventions followed by the AI coding assistant (Claude) used in this project. `PROMPT_ACTION_LOG_PUBLIC.md` records which models were used, what the assistant did, and the corrections made along the way. Earlier states of the analysis (pre-rebuild scripts, exploratory sandboxes, outputs from before the 2026-11-04 taxonomy-filter fix in `R/05` and from before the sample-label fix) are in the git history only. They are superseded and are not part of the current pipeline.

## Taxonomic database

Silva nr99 database v [138.2](https://zenodo.org/records/14169026)

Quast C, Pruesse E, Yilmaz P, Gerken J, Schweer T, Yarza P, Peplies J, Glöckner FO (2013) The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. Nucl. Acids Res. 41 (D1): D590-D596.

## License

MIT (see `LICENSE`).
