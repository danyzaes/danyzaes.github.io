# =====================================================================
# 03_diversidad_beta.R — Nexo Bioinformática, Proyecto 01
# Objetivo: calcular distancias Bray-Curtis, ordenación (PCoA y NMDS),
#           evaluar diferencias entre hábitats (PERMANOVA y betadisper)
#           y comprobar sensibilidad frente a datos rarefaccionados
# Entradas: data/gp_ambiental_filtrado.rds, data/gp_rarefaccionado_58688.rds
# Salidas : results/permanova_*.csv, results/betadisper_*.csv,
#           figures/04_ordenacion_*.png
# =====================================================================

# 0. Configuración ------------------------------------------------------
library(phyloseq)
library(ggplot2)
library(dplyr)
library(vegan)

set.seed(123)

# 1. Cargar datos y preparar matrices -----------------------------------
gp_filt <- readRDS("data/gp_ambiental_filtrado.rds")      # 23 muestras, 15058 taxa
gp_rar  <- readRDS("data/gp_rarefaccionado_58688.rds")   # 23 muestras, 12650 taxa
stopifnot(nsamples(gp_filt) == 23, nsamples(gp_rar) == 23)

# Transformar gp_filt a abundancias relativas (TSS: Total Sum Scaling)
gp_rel <- transform_sample_counts(gp_filt, function(x) x / sum(x))
stopifnot(all.equal(unname(sample_sums(gp_rel)), rep(1, nsamples(gp_rel))))

# Extraer matrices de comunidad (muestras en filas para vegan) y metadatos
a_matriz_vegan <- function(ps) {
  m <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) m <- t(m)
  m
}

mat_rel <- a_matriz_vegan(gp_rel)
mat_rar <- a_matriz_vegan(gp_rar)
meta    <- data.frame(sample_data(gp_rel)) |>
  mutate(Muestra    = sample_names(gp_rel),
         SampleType = factor(SampleType))

stopifnot(identical(rownames(mat_rel), meta$Muestra),
          identical(rownames(mat_rar), meta$Muestra))

# 2. Distancias de Bray-Curtis ------------------------------------------
dist_rel <- vegdist(mat_rel, method = "bray")
dist_rar <- vegdist(mat_rar, method = "bray")

# 3. Ordenación: PCoA (MDS métrico) y NMDS ------------------------------
# 3.1 PCoA
pcoa <- ordinate(gp_rel, method = "PCoA", distance = "bray")
var_exp <- round(100 * pcoa$values$Relative_eig[1:2], 1)

df_pcoa <- data.frame(pcoa$vectors[, 1:2], meta)
p_pcoa <- ggplot(df_pcoa, aes(x = Axis.1, y = Axis.2, color = SampleType)) +
  geom_point(size = 3.5, alpha = 0.9) +
  stat_ellipse(level = 0.80, linetype = 2, linewidth = 0.5) +
  labs(x = paste0("PCoA 1 (", var_exp[1], "%)"),
       y = paste0("PCoA 2 (", var_exp[2], "%)"),
       color = "Hábitat",
       title = "Ordenación PCoA — Distancia de Bray-Curtis (abundancia relativa)") +
  theme_minimal()
print(p_pcoa)
ggsave("figures/04a_ordenacion_pcoa.png", p_pcoa, width = 8.5, height = 6, dpi = 300)

# 3.2 NMDS
nmds <- metaMDS(mat_rel, distance = "bray", k = 2, trymax = 500, trace = FALSE)

# Si tras 500 arranques no converge en k = 2, probar con k = 3
if (!nmds$converged) {
  message("NMDS en k = 2 no convergió; probando con k = 3 dimensiones...")
  nmds <- metaMDS(mat_rel, distance = "bray", k = 3, trymax = 500, trace = FALSE)
}

cat("Estrés NMDS:", round(nmds$stress, 4),
    "| Dimensiones (k):", nmds$ndim,
    "| Convergió:", nmds$converged, "\n")

if (!nmds$converged) {
  warning("NMDS no alcanzó convergencia estricta; interpretar junto con PCoA.")
}

df_nmds <- data.frame(NMDS1 = nmds$points[, 1],
                      NMDS2 = nmds$points[, 2],
                      meta)
p_nmds <- ggplot(df_nmds, aes(x = NMDS1, y = NMDS2, color = SampleType)) +
  geom_point(size = 3.5, alpha = 0.9) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.8,
           label = paste("Stress =", round(nmds$stress, 3)), size = 3.5) +
  labs(x = "NMDS 1", y = "NMDS 2", color = "Hábitat",
       title = "Ordenación NMDS — Distancia de Bray-Curtis (abundancia relativa)") +
  theme_minimal()
print(p_nmds)
ggsave("figures/04b_ordenacion_nmds.png", p_nmds, width = 8.5, height = 6, dpi = 300)

# 4. Pruebas estadísticas multivariadas ---------------------------------
# 4.1 PERMANOVA (diferencias en centroides entre hábitats)
perm <- adonis2(dist_rel ~ SampleType, data = meta, permutations = 999)
print(perm)
write.csv(as.data.frame(perm), "results/permanova_bray_curtis.csv", row.names = TRUE)

# 4.2 Homogeneidad de dispersiones multivariadas (supuesto de PERMANOVA)
disp <- betadisper(dist_rel, group = meta$SampleType)
perm_disp <- permutest(disp, permutations = 999)
print(perm_disp)

res_disp <- data.frame(
  Muestra    = meta$Muestra,
  SampleType = meta$SampleType,
  Distancia_Centroide = disp$distances
)
write.csv(res_disp, "results/betadisper_distancias.csv", row.names = FALSE)

# 5. Sensibilidad: Abundancia relativa vs. Rarefacción (58.688) ---------
mantel_res <- mantel(dist_rel, dist_rar, method = "spearman", permutations = 999)
print(mantel_res)

perm_rar <- adonis2(dist_rar ~ SampleType, data = meta, permutations = 999)
print(perm_rar)