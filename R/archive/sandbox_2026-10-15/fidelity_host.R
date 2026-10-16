suppressMessages({library(phyloseq); library(dplyr); library(Fidelity)})
# Host specificity (Fidelity, groups = HOST) compared between compartments.
# Primary: one Fidelity run on all derived pools with host as grouping, so every taxon gets one
# host-specificity score; then compare per-pool community index between compartments, paired by isolate.
full <- readRDS("data/physeq_objects/endo_ecto_microbiomes_ps.RDS")
endo <- readRDS("data/physeq_objects/endo_microbiome_ps.RDS"); ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS")
md <- data.frame(full@sam_data); md$isolate <- as.character(md$isolate); md$g_spp <- as.character(md$g_spp)
compare <- function(ci, lab) {
  d <- md %>% select(sample_id, isolate, g_spp, location) %>% inner_join(ci %>% select(sample_id, community_index), by = "sample_id") %>% filter(is.finite(community_index))
  iso <- d %>% group_by(isolate, location) %>% summarise(ci = mean(community_index), .groups = "drop") %>% tidyr::pivot_wider(names_from = location, values_from = ci) %>% filter(!is.na(Ectosporic), !is.na(Endosporic))
  w <- wilcox.test(iso$Endosporic, iso$Ectosporic, paired = TRUE)
  cat(sprintf("%-38s pools: endo mean=%.3f (n=%d) ecto mean=%.3f (n=%d) | isolates paired n=%d: median diff (endo-ecto)=%.3f, %d/%d isolates endo>ecto, Wilcoxon V=%.0f P=%.4f\n",
    lab, mean(d$community_index[d$location=="Endosporic"]), sum(d$location=="Endosporic"), mean(d$community_index[d$location=="Ectosporic"]), sum(d$location=="Ectosporic"),
    nrow(iso), median(iso$Endosporic - iso$Ectosporic), sum(iso$Endosporic > iso$Ectosporic), nrow(iso), w$statistic, w$p.value))
  invisible(iso) }
for (g in c("g_spp","isolate")) {
  f <- suppressWarnings(suppressMessages(Fidelity_physeq(full, groups = g, n.perm = 999)))
  cat(sprintf("[combined, groups=%s] taxa start/end=%d/%d, occurrence cutoff=%d\n", g, f$process_summary$n_taxa_start, f$process_summary$n_taxa_end, f$process_summary$occurrence_cutoff))
  compare(f$community_index, paste0("Combined run, host=", g))
  ti <- f$taxon_index
  # taxon-level: where do host-specific taxa (taxon_index >= 0.95) occur?
  M <- as(otu_table(full), "matrix"); if (taxa_are_rows(full)) M <- t(M)
  occ_endo <- colSums(M[md$location == "Endosporic", ] > 0); occ_ecto <- colSums(M[md$location == "Ectosporic", ] > 0)
  ti$pref <- ifelse(occ_endo[ti$comm_name] > occ_ecto[ti$comm_name], "mostly endo", ifelse(occ_endo[ti$comm_name] < occ_ecto[ti$comm_name], "mostly ecto", "equal"))
  print(table(host_specific = ti$taxon_index >= 0.95, ti$pref))
}
for (g in c("g_spp")) for (p in list(list(endo, "Endosporic"), list(ecto, "Ectosporic"))) {
  f <- suppressWarnings(suppressMessages(Fidelity_physeq(p[[1]], groups = g, n.perm = 999)))
  ci <- f$community_index; cat(sprintf("[separate %s, host=%s] mean community index=%.3f (n=%d pools; taxa kept %d)\n", p[[2]], g, mean(ci$community_index, na.rm=TRUE), sum(is.finite(ci$community_index)), f$process_summary$n_taxa_end))
  assign(paste0("sep_", p[[2]]), ci) }
sep <- bind_rows(sep_Endosporic, sep_Ectosporic) %>% select(sample_id, community_index)
compare(sep, "Separate runs, host=g_spp")
