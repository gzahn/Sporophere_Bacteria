# SRA run -> true sample mapping for PRJNA1276452 (2026-11-11 sandbox).
# Rule found from 95 high-confidence content + read-count matches: the run SRA labels with the i-th
# sample name in ALPHABETICAL order of the 255 submitted names holds the i-th sample in NUMERIC order
# (the two lists were paired after sorting them differently). This script applies the rule to every run
# and checks each assignment independently:
#   - read count: local cutadapt input (output/QC_Stats.RDS) / SRA spots, expected ~0.93
#   - content: cosine similarity of the run's 100-bp ASV-prefix profile with the assigned sample's
#     profile in the current species-level object, against the best alternative sample
# Writes output/sandbox_2026-11-11/sra_match/sra_run_to_sample.csv. Read-only otherwise.
suppressMessages({library(dplyr); library(tidyr)})
d <- "./output/sandbox_2026-11-11/sra_match"
ri <- read.csv("./data/raw/sra_PRJNA1276452/PRJNA1276452_runinfo.csv")
ids <- ri$SampleName
lex <- sort(ids); num <- ids[order(as.integer(sub("SB", "", ids)))]
rule <- setNames(num, lex)                                     # SRA label -> true sample
map <- ri %>% transmute(run = Run, sra_label = SampleName, sra_biosample = BioSample, spots, true_sample = unname(rule[SampleName]))
stopifnot(!anyDuplicated(map$true_sample), setequal(map$true_sample, ids))

qc <- readRDS("./output/QC_Stats.RDS")
q <- data.frame(sample_id = sub("_cutadapt_fwd.fastq.gz", "", rownames(qc)), cutadapt_reads_in = qc[, 1])
map <- map %>% left_join(q, by = c("true_sample" = "sample_id")) %>% mutate(read_ratio = cutadapt_reads_in / spots)

ref <- read.delim(file.path(d, "reference_prefix_profiles.tsv")) %>% group_by(sample_id) %>% mutate(p = count / sum(count)) %>% ungroup()
rc <- read.delim(file.path(d, "run_prefix_counts.tsv")) %>% group_by(run) %>% mutate(p = count / sum(count), n = sum(count)) %>% ungroup()
R <- xtabs(p ~ sample_id + prefix, ref, sparse = TRUE); Q <- xtabs(p ~ run + prefix, rc, sparse = TRUE)
pf <- union(colnames(R), colnames(Q))
pad <- function(X) { Y <- Matrix::Matrix(0, nrow(X), length(pf), sparse = TRUE, dimnames = list(rownames(X), pf)); Y[, colnames(X)] <- X; Y }
R <- pad(R); Q <- pad(Q)
cosm <- as.matrix(Q %*% Matrix::t(R)) / outer(sqrt(Matrix::rowSums(Q^2)), sqrt(Matrix::rowSums(R^2)))
map <- map %>% mutate(
  prefix_reads = rc %>% distinct(run, n) %>% { setNames(.$n, .$run) } %>% .[run] %>% unname(),
  cos_assigned = mapply(function(r, s) if (r %in% rownames(cosm) && s %in% colnames(cosm)) cosm[r, s] else NA, run, true_sample),
  best_other = mapply(function(r, s) if (r %in% rownames(cosm)) { v <- cosm[r, setdiff(colnames(cosm), s)]; names(v)[which.max(v)] } else NA, run, true_sample),
  cos_best_other = mapply(function(r, s) if (r %in% rownames(cosm)) max(cosm[r, setdiff(colnames(cosm), s)]) else NA, run, true_sample),
  in_current_object = true_sample %in% colnames(cosm),
  count_check = case_when(is.na(read_ratio) ~ "no local QC record", read_ratio > 0.90 & read_ratio < 0.96 ~ "ok (0.90-0.96)",
                          TRUE ~ "outside 0.90-0.96"),
  content_check = case_when(!in_current_object ~ "sample not in current object",
                            is.na(cos_assigned) ~ "no prefix reads",
                            cos_assigned >= cos_best_other - 1e-9 ~ "assigned is best",
                            TRUE ~ "another sample scores higher"))
write.csv(map, file.path(d, "sra_run_to_sample.csv"), row.names = FALSE)
print(table(count = map$count_check, content = map$content_check))
print(summary(map$read_ratio))
print(map %>% filter(count_check != "ok (0.90-0.96)" | !content_check %in% c("assigned is best", "sample not in current object")) %>%
        select(run, sra_label, true_sample, spots, cutadapt_reads_in, read_ratio, prefix_reads, cos_assigned, best_other, cos_best_other) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 4))), row.names = FALSE)
