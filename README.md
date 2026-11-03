# Sporophere_Bacteria

Influence of AMF spore traits on associated bacteria

___

![](https://raw.githubusercontent.com/gzahn/Sporophere_Bacteria/refs/heads/main/output/figs/spore_and_bacteria.png)

## Experimental overview

There are 6 replicate samples of spores isolated from 28 INVAM cultured AMF isolates.

Each pool of spores was divided into 6 piles in a watch glass under a dissecting scope.

For a given isolate (_e.g._, MG101B-12), there are two treatment conditions:

        1. sterile (surface sterilized with 10% bleach and 70% ethanol)
        2. unsterile (not surface sterilized)

3 of the piles were surface sterilized, and 3 were not.

The *total* sporosphere bacterial community can be derived from the *unsterile* replicates of a given isolate. However, this may include 
bacteria present *inside* of spores. The surface sterilized replicates should have bacteria that was *only* inside of spores.
Therefore, the surface bacterial community might be inferred as:

		surface_community = total_community - internal_community
				(unsterilized)  -  (sterlized)

Additionally, bulk soil from the INVAM cultures was sequenced and are identified as treatment == "invam bulk soil".

These can provide the background bacterial community present in the soil.
Therefore the bacterial community that is especially associated with spore surfaces can be inferred as:

                surface_community = total_community - internal_community - invam_soil

Finally, we sequenced 54 soil samples from NEON sites with a range of *Acaulospora* abundances. The idea is that if we see any bacterial community signatures in spores with high surface ornamentation, we might be able to look back at the NEON soil samples and look for that same community signature across a gradient of "ornamentation abundance."

___


## Reproducing the analysis

Everything in the paper, from the cleaned phyloseq object to the last supplementary table, comes from one script run at the repository root:

```bash
bash run_pipeline.sh
```

`run_pipeline.sh` lists every command in the order used for the paper, with its arguments. Nothing runs that is not written there. It has two parts.

1. **Primary analysis** (`R/05` to `R/13`). The endosporic and episporic communities exclude ASVs detected (> 1 read) in the isolate's matched bulk soil. Weighted UniFrac is the primary distance; Bray-Curtis, Jaccard and unweighted UniFrac are computed alongside it for the Supplement. Statistics go to `output/stats/`, figures to `output/figs/` (Figures 1 to 3 in a weighted UniFrac and a Bray-Curtis version, file suffixes `_wunifrac` and `_bray`).
2. **Supplementary soil-rule sensitivity.** `R/07`, `R/09` and `R/10` run a second time with `--soil_rule=any`, which removes ASVs detected in *any* of the 26 bulk soils instead of the matched one. `R/14` then compares the two rules and collects the exploratory low-vs-smooth ornamentation results. Outputs go to `data/physeq/compartments/supplement/any_soil/` and `output/stats/supplement/`; nothing from part 1 is overwritten.

`--soil_rule` is the only command-line argument in the pipeline:

| Script | Argument | Default | Effect |
|---|---|---|---|
| `R/07_Define_Compartments.R` | `--soil_rule=paired\|any` | `paired` | which soil taxa are removed before compartment assignment |
| `R/09_Assembly_Drivers.R` | `--soil_rule=paired\|any` | `paired` | reads the matching compartments; the label-swap null rebuilds compartments with the same rule |
| `R/10_Trait_Tests.R` | `--soil_rule=paired\|any` | `paired` | reads the matching compartments |

Every script sets `set.seed(666)`. A full run takes about three hours on a 20-core workstation; `R/08` to `R/12` are independent and can run in parallel once `R/07` has finished.

**Fixed inputs.** `R/00` to `R/04` (read download, primer trimming, DADA2, SILVA taxonomy) and `R/06` (bacterial ASV tree, built on the MAFFT web server) cannot be rerun from this repository. Their products are inputs:

- `data/physeq_objects/16S_V3V4_physeq_object_species.RDS`
- `data/phylogeny/bacterial_ASV_tree.nwk` (identical `.rds` copy alongside; to be deposited on Zenodo)
- `data/metadata/sporosphere_metadata.csv`, `data/FinalTree_Oct2023.tre` (TraitAM AMF phylogeny), `output/QC_Stats.RDS`, `output/lost_samples_metadata.RDS`

**Software.** R with tidyverse, phyloseq, vegan, permute, ape, patchwork, withr, microbiome, Fidelity and rbiom (2.2.1; UniFrac). `R/11c` needs Python 3 (standard library only).

### Taxonomic database

Silva nr99 database v [138.2](https://zenodo.org/records/14169026)

Quast C, Pruesse E, Yilmaz P, Gerken J, Schweer T, Yarza P, Peplies J, Glöckner FO (2013) The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. Nucl. Acids Res. 41 (D1): D590-D596.

___





- Run all samples through dada2 pipeline (use silva taxonomy?)
- Remove contaminants (identified using negative controls)
- Null: background soil *should* resemble the spore surface bacteria for each AMF taxon


___


