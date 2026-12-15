# AI-assisted work log

This file records how an AI coding assistant was used in this project. It is a condensed public version of the working log kept during the project. Interim results that were later superseded are left out; current results are in `output/stats/` and `output/figs/`, produced by `run_pipeline.sh`.

## Scope of assistance

The project began as a hand-written code base. Everything up to commit `5232c20` (2026-09-01) was written by Geoff Zahn without AI assistance. That covered the sequence processing pipeline (primer removal, DADA2, taxonomy, phyloseq objects), the original compartment definitions, beta diversity, trait and phylogenetic analyses, and the first report.

From 2026-10-15, Claude Code was used to review that code base, rebuild the analysis pipeline, run analyses and draft documentation. Geoff made every analytical decision: the inference framework, distance metrics, compartment rules, soil-removal rule, which tests are reported and how results are framed. Co-authors requested specific additions, noted below. AI-written code and results were checked against the data and against independent implementations before being accepted, and the checks are described where they mattered.

## Tools and models

| Tool | Model | Dates |
|---|---|---|
| Claude Code (Anthropic) | Claude Fable 5 | 2026-10-15 to 2026-11-11 |
| Claude Code (Anthropic), v2.1.322 and v2.1.328 | Claude Opus 5.5 (`claude-opus-5-5`) | 2026-11-12 to 2026-12-15 |

## Timeline

### 2026-10-15 to 2026-10-16: review and clean rebuild
- Reviewed the hand-written pipeline and the draft manuscript. Found that `envfit()` was fit to PCoA eigenvalues rather than sample scores (fixed by Geoff) and that trait tests used free permutation of spore pools, which overstates evidence for isolate-level predictors.
- Geoff chose pool-level analysis with **isolate-block permutation** (predictor values shuffled among isolates so all pools of an isolate move together). Implemented as `isolate_block_permanova()` in `R/functions.R`.
- Found that the original compartment derivation let matched-soil taxa leak into the episporic set, and that some soil samples did not match their isolates because of sample-name mismatches. Compartments were re-implemented once (`derive_compartments()`) under the locked definitions in `AGENTS.md`.
- Added a label-swap null for compartment contrasts, sterilization-efficacy tests and a literature and SRA check of *Ca.* Glomeribacter records (Lastovetsky et al. 2018, 2024).
- Rebuilt the analysis scripts (`R/05` to `R/13`) on a clean branch and regenerated every object, statistic and figure (commits `543dcf9`, `a20ec38`).

### 2026-10-20: scope decisions
- Fidelity host specificity kept in `R/08` for the record but not reported. Genus-level differential abundance (corncob) removed. Trait-phylogeny correlations added to `R/09`. The neutral model moved to the Supplement (commits `cd3e079`, `60bf864`).

### 2026-11-02 to 2026-11-03: distances, soil rule, effect sizes
- At a co-author's request, normalized weighted UniFrac became the primary distance, with Bray-Curtis, Jaccard and unweighted UniFrac as supplementary. rbiom UniFrac was checked against `phyloseq::UniFrac()` (agreement to about 1e-15).
- Matched-soil removal was fixed as the main rule. Removal of taxa found in any INVAM bulk soil became a supplementary sensitivity analysis (`--soil_rule=any`, `R/14`).
- Every effect size gained a 95% leave-one-isolate-out jackknife CI. A cluster bootstrap was tried first and rejected because duplicated isolates biased the nested variance fractions.
- New scripts: substrate as a variance-partition component (`R/08b`), alpha diversity (`R/08c`), effect-size CIs (`R/10b`), plus genus tables, Venn overlaps and genus contrasts for co-authors (`R/15` to `R/17`). Added `run_pipeline.sh` and validated the rerun against the previous outputs table by table.
- A full code and statistics review of every script, with numerical checks against vegan and independent implementations, found the taxonomy-filter bug below.

### 2026-11-04 to 2026-11-09: taxonomy filter and bacterial tree
- **Taxonomy filter fix.** The chloroplast and mitochondria filters in `R/05` used `subset_taxa()`, which also dropped every ASV with an unclassified rank. That removed about 23% of spore-pool reads unintentionally. The fix keeps unclassified ASVs.
- **Bacterial ASV tree rebuilt in R** (`R/06`): DECIPHER structure-aware RNA alignment and a Treeline minimum-evolution tree on TN93+F distances, replacing an earlier neighbour-joining tree built outside the pipeline. Maximum likelihood was abandoned as too slow. The ME search was capped at 10 rounds after an uncapped run converged at round 172 and round 7 was already within 0.2% of its final length.

### 2026-11-11 to 2026-11-13: sample-label bug and rebuild from raw reads
- **Sample-label bug.** `remove_primers()` paired files by position after an alphabetical file listing, so nearly every library carried another sample's name. `R/02` and `R/04` had similar positional pairings. Found by matching raw SRA reads to sample profiles. The SRA submission and metadata were correct throughout.
- **decontam row misalignment.** A positional index in `build_asv_table()` shifted negative-control flags after the first empty library, so decontam scored some real samples as controls. decontam now matches controls by sample name and records its scores.
- All three pairings now match by sample name and stop on any mismatch. The pipeline was rerun from raw reads (`FROM_RAW=1 bash run_pipeline.sh`, `R/01` to `R/04`, SILVA 138.2), and every downstream object, statistic and figure was regenerated (commit `3e2a2b2`). Results computed before this fix remain in the git history and must not be used.
- `addSpecies()` was dropped from `R/03` because bacterial species-level assignments from V3–V4 reads are not reliable.

### 2026-12-15: origin test and public repository
- At a co-author's request, added `R/18_Origin_Signal.R`, which tests whether any signal of an isolate's field origin survives 4 to 29 pot-culture cycles at INVAM. It covers region within species, geographic distance, same-site pairs, habitat and climate, and pot-culture cycles. Origins are in `data/metadata/isolate_origins.csv`, transcribed from INVAM accession records. Figure S4 shows the pair comparisons.
- Prepared the repository for review. Exploratory sandboxes, co-author working files and figures made before the label fix were removed from tracking (commit `e06a7d0`).

## Corrections made during the project

| Problem | Effect | Fix |
|---|---|---|
| `envfit()` fit to eigenvalues | Invalid trait vectors on ordinations | Fit to sample scores (Geoff, 2026-10-15) |
| Free permutation of pools for isolate-level predictors | Overstated trait evidence | Isolate-block permutation |
| Soil taxa leaking into the episporic compartment; soil sample-name mismatches | Episporic set and soil exclusion partly wrong | `derive_compartments()`; metadata re-attached in `R/05` |
| `subset_taxa()` dropping unclassified ASVs | About 23% of spore-pool reads removed | Filters keep unclassified ranks |
| Positional file and row pairing in `R/01`, `R/02`, `R/04` | Sample labels scrambled | Pairing by sample name, with checks |
| decontam control flags misaligned | Wrong samples treated as controls | Controls matched by name |
