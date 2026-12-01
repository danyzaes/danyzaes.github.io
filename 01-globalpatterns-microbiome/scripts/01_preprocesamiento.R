# =====================================================================
# 01_preprocesamiento.R — Nexo Bioinformática, Proyecto 01
# Dataset : GlobalPatterns (incluido en phyloseq)
# Objetivo: cargar datos, separar mocks, explorar profundidad,
#           filtrar taxa y rarefaccionar
# Salidas : data/*.rds, results/*.csv, figures/*.png
# Ejecutar con el proyecto abierto (working dir = raíz del proyecto)
# =====================================================================

# 0. Configuración ------------------------------------------------------
library(phyloseq)
library(ggplot2)
library(dplyr)
library(vegan)

set.seed(123)
for (d in c("data", "scripts", "results", "figures")) {
  dir.create(d, showWarnings = FALSE)
}

PREVALENCIA_MIN   <- 2        # taxa presentes en >= 2 muestras (criterio arbitrario)
PROF_SENSIBILIDAD <- 100000   # profundidad alternativa para análisis de sensibilidad

# 1. Carga y separación de muestras mock --------------------------------
data("GlobalPatterns")
gp <- GlobalPatterns
gp                                         # 19216 taxa, 26 muestras
table(sample_data(gp)$SampleType)

gp_env <- subset_samples(gp, SampleType != "Mock")
stopifnot(nsamples(gp_env) == 23)          # 23 ambientales (+ 3 mock = 26)

# 2. Eliminar taxa ausentes en las muestras ambientales -----------------
ntaxa(gp_env)                              # 19216
gp_env <- prune_taxa(taxa_sums(gp_env) > 0, gp_env)
ntaxa(gp_env)                              # 18773 (443 eran exclusivos de las mock)

# Matriz de conteos con muestras en filas (para vegan) y tipo de muestra
mat  <- as(otu_table(gp_env), "matrix")
if (taxa_are_rows(gp_env)) mat <- t(mat)
tipo <- factor(sample_data(gp_env)$SampleType)
stopifnot(identical(rownames(mat), sample_names(gp_env)))

# 3. Profundidad de secuenciación ---------------------------------------
prof <- data.frame(sample_data(gp_env)) |>
  mutate(Muestra = sample_names(gp_env),
         Lecturas = sample_sums(gp_env)) |>
  arrange(Lecturas)

summary(prof$Lecturas)
head(prof[, c("Muestra", "SampleType", "Lecturas")], 6)   # las más pobres
sapply(c(58688, 100000, 250000, 500000),                  # muestras perdidas por umbral
       function(u) sum(prof$Lecturas < u))

p_prof <- ggplot(prof, aes(x = Lecturas, y = reorder(Muestra, Lecturas),
                           color = SampleType)) +
  geom_point(size = 3) +
  scale_x_log10(labels = scales::comma) +
  labs(x = "Lecturas por muestra (escala log)", y = NULL,
       color = "Tipo de muestra", title = "Profundidad de secuenciación") +
  theme_minimal()
print(p_prof)
ggsave("figures/01_profundidad.png", p_prof, width = 8, height = 6, dpi = 300)
write.csv(prof, "results/profundidad_por_muestra.csv", row.names = FALSE)

# 4. Filtro por prevalencia ---------------------------------------------
# gp_env  : sin filtrar (para diversidad alfa)
# gp_filt : sin taxa raros (para beta diversidad / ordenación)
prev    <- colSums(mat > 0)
gp_filt <- prune_taxa(prev >= PREVALENCIA_MIN, gp_env)
ntaxa(gp_filt)                             # 15058

# 5. Curvas de rarefacción ----------------------------------------------
png("figures/02_rarefaccion.png", width = 1800, height = 1200, res = 200)
rarecurve(mat, step = 100000, col = as.integer(tipo), label = FALSE,
          xlab = "Lecturas", ylab = "Taxa observados")
abline(v = min(rowSums(mat)), lty = 2)
legend("bottomright", legend = levels(tipo),
       col = seq_along(levels(tipo)), lty = 1, cex = 0.7)
dev.off()

# Zoom hasta 100.000 lecturas (puede tardar un poco)
png("figures/02b_rarefaccion_zoom.png", width = 1800, height = 1200, res = 200)
rarecurve(mat, step = 2000, col = as.integer(tipo), label = FALSE,
          xlim = c(0, 100000), xlab = "Lecturas", ylab = "Taxa observados")
abline(v = min(rowSums(mat)), lty = 2)
legend("topright", legend = levels(tipo),
       col = seq_along(levels(tipo)), lty = 1, cex = 0.7)
dev.off()

# 6. Rarefacción ----------------------------------------------------------
profundidad <- min(rowSums(mat))           # 58688

# 6.1 Riqueza esperada a esa profundidad vs. riqueza observada
check <- data.frame(
  Muestra       = rownames(mat),
  Tipo          = tipo,
  Lecturas      = rowSums(mat),
  S_total       = rowSums(mat > 0),
  S_rarefaccion = as.numeric(rarefy(mat, sample = profundidad))
) |>
  mutate(Retenido = round(100 * S_rarefaccion / S_total, 1)) |>
  arrange(Retenido)
print(check)
write.csv(check, "results/verificacion_rarefaccion.csv", row.names = FALSE)

# 6.2 Rarefacción principal (todas las muestras ambientales)
gp_rar <- rarefy_even_depth(gp_env, sample.size = profundidad,
                            rngseed = 123, replace = FALSE,
                            trimOTUs = TRUE, verbose = TRUE)
stopifnot(nsamples(gp_rar) == 23, all(sample_sums(gp_rar) == profundidad))
ntaxa(gp_rar)                              # 12650

# 6.3 Sensibilidad: 100.000 lecturas, sin las muestras por debajo
gp_100k <- prune_samples(sample_sums(gp_env) >= PROF_SENSIBILIDAD, gp_env)
gp_100k <- rarefy_even_depth(gp_100k, sample.size = PROF_SENSIBILIDAD,
                             rngseed = 123, replace = FALSE,
                             trimOTUs = TRUE, verbose = TRUE)
nsamples(gp_100k)                          # 22

# 7. Guardar objetos y registro de sesión ---------------------------------
saveRDS(gp,      "data/gp_completo.rds")
saveRDS(gp_env,  "data/gp_ambiental_sin_ceros.rds")
saveRDS(gp_filt, "data/gp_ambiental_filtrado.rds")
saveRDS(gp_rar,  "data/gp_rarefaccionado_58688.rds")
saveRDS(gp_100k, "data/gp_rarefaccionado_100k.rds")
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")