# ============================================================
# gene_sets.R -- Curated gene sets for the mitoxyperilysis ICH study
# Standalone copy so the signature can be reused without the full config.
# ============================================================

# 12-gene mitoxyperilysis signature (Wang et al., Cell 2025; DOI 10.1016/j.cell.2025.11.002)
# Wang Y, Lu J, Carisey AF, ... Kanneganti TD. Innate immune and metabolic
# signals induce mitochondria-dependent membrane lysis via mitoxyperiosis.
# Cell 2025;188(25):7155-7174.e25.
MOXY_GENES <- c("BAK1", "BAX", "BID", "MYD88", "RHOA", "RICTOR",
                "TLR2", "TLR4", "TLR7", "TLR8", "TNFRSF1A", "TNFRSF1B")

# Marker panels used for cell annotation and immune-signature correlations
M1_MARKERS     <- c("NOS2", "TNF", "IL1B", "CXCL9", "CXCL10")
M2_MARKERS     <- c("CD163", "MRC1", "ARG1", "IL10", "MS4A7")
OXID_STRESS    <- c("GPX1", "SOD1", "SOD2", "CAT", "NQO1", "HMOX1")
MEMBRANE_LYSIS <- c("HMGB1", "LDHA", "GSDMD", "NINJ1", "CAPN1")
MICROGLIA      <- c("P2RY12", "CX3CR1", "TMEM119", "AIF1", "CSF1R")
MACROPHAGE     <- c("CD14", "LYZ", "FCGR3A", "S100A8", "S100A9")

SIGNATURE_PANELS <- list(
  M1 = M1_MARKERS, M2 = M2_MARKERS,
  OXID = OXID_STRESS, LYSIS = MEMBRANE_LYSIS,
  MICROGLIA = MICROGLIA, MACROPHAGE = MACROPHAGE
)
