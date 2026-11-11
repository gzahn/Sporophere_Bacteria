#!/usr/bin/env bash
# Dry run for the 2026-11 rebuild from raw reads (sandbox; writes nothing in the repository).
#   Part 1: static checks for the full run (links, databases, tools, scripts, files a real run overwrites).
#   Part 2: functional mini-run of R/01-R/04 on a 14-sample subset in a scratch copy of the repository
#           layout, then check that every sample kept its own reads (R/sandbox_2026-11-11/rebuild/check_mini.R).
# Usage (from the repository root): bash R/sandbox_2026-11-11/rebuild/dry_run.sh [scratch_dir]
set -uo pipefail
REPO=$(pwd)
SCR=${1:-/tmp/claude-1000/-home-geoff-Desktop-GIT-REPOSITORIES-Sporophere-Bacteria/9bb57194-aab2-40f8-a05c-b8ec3621dd10/scratchpad/dryrun}
fail=0; ok() { echo "  OK   $*"; }; bad() { echo "  FAIL $*"; fail=1; }

echo "== PART 1: static checks"
[ -f R/01_Trim_Adaptors.R ] || { echo "run from the repository root"; exit 1; }
n=$(Rscript -e 'm<-read.csv("data/metadata/sporosphere_metadata.csv"); cat(sum(!is.na(m$fwd_fp_raw) & file.exists(m$fwd_fp_raw) & file.exists(m$rev_fp_raw)))')
[ "$n" = "255" ] && ok "255 samples have both raw files (symlinks resolve)" || bad "only $n samples have both raw files"
Rscript -e 'm<-read.csv("data/metadata/sporosphere_metadata.csv"); r<-read.csv("data/raw/sra_PRJNA1276452/PRJNA1276452_runinfo.csv"); l<-read.csv("data/raw/sra_PRJNA1276452/sample_to_run_links.csv"); stopifnot(all(sapply(seq_len(nrow(l)), function(i) basename(Sys.readlink(l$fwd_fp_raw[i])) == paste0(l$Run[i], "_1.fastq.gz"))), all(l$Run == r$Run[match(l$sample_id, r$SampleName)]))' \
  && ok "every raw link points to the SRA run with that sample name" || bad "raw links do not follow SRA sample names"
(cd data/taxonomy && md5sum -c --quiet <<'EOF'
1764e2a36b4500ccb1c7d5261948a414  silva_nr99_v138.2_toGenus_trainset.fa.gz
e0455a1a7de820039d684aad2053e937  silva_nr99_v138.2_toSpecies_trainset.fa.gz
62fd939bd1aa9832d2089847f9f0b87d  silva_v138.2_assignSpecies.fa.gz
EOF
) && ok "SILVA 138.2 files match Zenodo md5" || bad "SILVA checksum mismatch"
command -v cutadapt >/dev/null && ok "cutadapt $(cutadapt --version)" || bad "cutadapt not on PATH"
Rscript -e 'for (p in c("dada2","decontam","phyloseq","ShortRead","Biostrings","DECIPHER","rbiom","vegan")) stopifnot(requireNamespace(p, quietly=TRUE))' && ok "R packages present" || bad "missing R package"
for f in R/0*.R R/1*.R R/functions.R; do Rscript -e "invisible(parse('$f'))" 2>/dev/null || bad "parse error in $f"; done; ok "all R scripts parse"
bash -n run_pipeline.sh && ok "run_pipeline.sh syntax" || bad "run_pipeline.sh syntax"
grep -q 'list.files(unique(filtN_paths)' R/functions.R && bad "remove_primers still pairs by list.files order" || ok "remove_primers pairs by sample name"
grep -q 'metadata <- meta\[which' R/functions.R && bad "build_asv_table line-407 bug still present" || ok "build_asv_table keeps metadata by name"
grep -q 'readRDS("./output/QC_Stats.RDS")' R/functions.R && bad "build_asv_table still reads stale QC stats" || ok "filterAndTrim re-enabled"
echo "  disk free: $(df -h . | awk 'NR==2{print $4}')"
echo "  a real run would overwrite (existing now):"
for p in output/QC_Stats.RDS output/lost_samples_metadata.RDS data/physeq_objects/16S_V3V4_physeq_object_genus.RDS data/physeq_objects/16S_V3V4_physeq_object_species.RDS data/phylogeny/bacterial_ASV_tree_ME.rds; do [ -e "$p" ] && echo "    $p"; done
echo "  and create: data/raw/filtN, data/raw/cutadapt, data/ASV_Tables, data/clean, data/physeq_objects/*_assigned_species.RDS"
for p in data/raw/filtN data/raw/cutadapt data/ASV_Tables data/clean; do [ -e "$p" ] && bad "$p already exists (stale files would be reused)"; done

echo "== PART 2: mini-run of R/01-R/04 on a subset in $SCR"
SUB="SB1 SB2 SB10 SB100 SB5 SB6 SB88 SB89 SB146 SB147 SB137 SB208 SB251 SB199 SB223"
rm -rf "$SCR"; mkdir -p "$SCR"/data/raw "$SCR"/data/metadata "$SCR"/output
ln -s "$REPO/R" "$SCR/R"; ln -s "$REPO/data/taxonomy" "$SCR/data/taxonomy"
cp data/metadata/sporosphere_metadata.csv "$SCR/data/metadata/"
for s in $SUB; do
  Rscript -e "m<-read.csv('data/metadata/sporosphere_metadata.csv'); r<-m[m\$sample_id=='$s',]; cat(r\$fwd_fp_raw, r\$rev_fp_raw, \"\\n\")" | while read f r; do
    [ -n "$f" ] && ln -s "$(readlink -f "$f")" "$SCR/$f" && ln -s "$(readlink -f "$r")" "$SCR/$r"; done
done
echo "  linked $(ls "$SCR"/data/raw | wc -l) raw files"
cd "$SCR"
for s in R/01_Trim_Adaptors.R R/02_Build_ASV_Table.R R/03_Assign_Taxonomy.R R/04_Build_Physeq.R; do
  echo "  running $s"; taskset -c 0-7 Rscript "$s" > "output/$(basename "$s" .R).log" 2>&1 || { bad "$s failed (see $SCR/output/$(basename "$s" .R).log)"; break; }
done
cd "$REPO"
Rscript R/sandbox_2026-11-11/rebuild/check_mini.R "$SCR" || fail=1
echo "== DRY RUN $( [ $fail -eq 0 ] && echo PASSED || echo FAILED )"
exit $fail
