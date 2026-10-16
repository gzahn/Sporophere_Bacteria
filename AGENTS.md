# Sporophere_Bacteria agent notes

## Project

This repository contains a 16S V3–V4 survey of bacteria associated with AMF spores. The study includes 28 INVAM isolates, 17 AMF species, 10 genera, and 5 families. Each isolate was sampled using surface-sterilized and unsterilized spore pools. Trait variables are derived from TraitAM and are species-level summary values applied to isolates.

## Trait/community inference framework

The bacterial community was measured independently for each spore pool. Pool-level analyses therefore use independently processed community profiles. Trait values, however, come from TraitAM species-level summaries and are constant across replicate pools from the same AMF isolate.

The shared interpretation is:

> We analyzed bacterial communities at the individual spore-pool level because each pool was processed independently and generated an independent bacterial community profile. Trait values were assigned from TraitAM species-level summaries and therefore were constant across replicate pools from the same AMF isolate. Consequently, pool-level trait tests evaluate associations between community variation among pools and the trait value of the source isolate.

For manuscript reporting, retain the isolate-level analysis as the primary inferential result. Pool-level trait analyses may be reported as permissive, complementary, or hypothesis-generating analyses, with the repeated species-level trait assignment stated explicitly. Do not describe pool-level results as 75 independent measurements of ornamentation or other traits.

## Locked compartment definitions

These definitions are the current project standard and must not be changed without explicit discussion.

For each isolate:

```r
endosporic <- sterile_taxa minus matched_soil_taxa
episporic  <- (unsterile_taxa minus matched_soil_taxa) minus endosporic
```

In prose:

- **Endosporic community:** all bacterial ASVs detected in at least one surface-sterilized spore pool for an isolate, excluding ASVs detected in that isolate’s matched background soil.
- **Episporic community:** all bacterial ASVs detected in unsterilized spore pools for an isolate, excluding ASVs detected in that isolate’s matched background soil or in the isolate’s endosporic community.

ASVs detected in both sterile and unsterile pools are retained in the endosporic community and excluded from the episporic community. The terms are operational sequencing categories, not definitive proof of intracellular versus external localization.

Background-soil taxa are defined using the matched isolate’s bulk-soil sample and the existing project threshold of more than one read. Soil filtering must be applied symmetrically before the episporic subtraction.

## Isolate-name matching

The metadata corrections below are required for soil/spore matching:

- `WV220-22` is corrected to `WV270-22`.
- `HA150-15` is corrected to `HA150A-15`.

These corrections are in `data/metadata/sporosphere_metadata.csv`. Saved phyloseq objects created before the correction may need to be rebuilt.

## Important data locations

- Raw cleaned spore object: `data/physeq_objects/clean_physeq_object.RDS`
- Matched bulk-soil object: `data/physeq_objects/clean_invam_bulk_soil_physeq_object.RDS`
- Source metadata: `data/metadata/sporosphere_metadata.csv`
- Compartment construction script: `R/07_Core_Sporosphere_Microbiome.R`
- Beta-diversity and PERMANOVA script: `R/08_Beta_Diversity.R`

When testing community composition, report the distance metric explicitly. Current sensitivity analyses include binary Sørensen, binary Jaccard, Bray–Curtis on relative abundances, and robust Aitchison distance.

Do not overwrite saved phyloseq objects or manuscript outputs during exploratory work without explicit authorization. Use clearly named sandbox or `output/` files and document the compartment definition used.
