# Taxon-level follow-up to fidelity_host.R: share of host-specific taxa (taxon_index >= 0.95, host = AMF species)
# among endosporic- vs episporic-dominant ASVs. Counts copied from fidelity_host.R output (2026-10-15).
# NOTE: confounded by the R/07 derivation rule (ASVs shared across treatments are assigned to endosporic).
m <- matrix(c(176, 4855, 50, 2101), 2, dimnames = list(c("host_specific", "not"), c("endo", "ecto")))
print(prop.table(m, 2)); print(fisher.test(m))
