# =====================================================================
# 02_diversidad_alfa.R — Nexo Bioinformática, Proyecto 01
# Objetivo: calcular diversidad alfa por muestra, resumirla por hábitat,
#           compararla entre hábitats y comprobar su robustez
# Entradas: data/gp_rarefaccionado_58688.rds, data/gp_rarefaccionado_100k.rds
# Salidas : results/diversidad_alfa_*.csv, figures/03_diversidad_alfa.png
# =====================================================================

# 0. Configuración ------------------------------------------------------
library(phyloseq)
library(ggplot2)
library(dplyr)

set.seed(123)

# 1. Cargar datos rarefaccionados ----------------------------------------
gp_rar  <- readRDS("data/gp_rarefaccionado_58688.rds")   # 23 muestras
gp_100k <- readRDS("data/gp_rarefaccionado_100k.rds")    # 22 muestras
stopifnot(nsamples(gp_rar) == 23, nsamples(gp_100k) == 22)

# 2. Función para calcular diversidad alfa -------------------------------
# Nota: en phyloseq, "Simpson" es el índice de Gini-Simpson (1 - D)
calc_alfa <- function(ps) {
  a <- estimate_richness(ps, measures = c("Observed", "Shannon", "Simpson"))
  a$Muestra    <- sample_names(ps)
  a$SampleType <- as.character(sample_data(ps)$SampleType)
  a$Pielou     <- a$Shannon / log(a$Observed)   # equitatividad (0 a 1)
  a
}

alfa    <- calc_alfa(gp_rar)
alfa100 <- calc_alfa(gp_100k)
stopifnot(identical(sort(alfa$Muestra), sort(sample_names(gp_rar))))

write.csv(alfa,    "results/diversidad_alfa_58688.csv", row.names = FALSE)
write.csv(alfa100, "results/diversidad_alfa_100k.csv",  row.names = FALSE)

# 3. Resumen descriptivo por hábitat -------------------------------------
resumen <- alfa |>
  group_by(SampleType) |>
  summarise(n            = n(),
            Observed_med = median(Observed),
            Shannon_med  = round(median(Shannon), 2),
            Simpson_med  = round(median(Simpson), 3),
            Pielou_med   = round(median(Pielou), 2)) |>
  arrange(desc(Shannon_med))
print(resumen)
write.csv(resumen, "results/resumen_alfa_por_habitat.csv", row.names = FALSE)

# 4. Figura ---------------------------------------------------------------
orden <- resumen$SampleType                     # hábitats de mayor a menor Shannon
alfa_larga <- alfa |>
  tidyr::pivot_longer(c(Observed, Shannon, Simpson),
                      names_to = "Indice", values_to = "Valor") |>
  mutate(SampleType = factor(SampleType, levels = orden),
         Indice = factor(Indice, levels = c("Observed", "Shannon", "Simpson")))

p_alfa <- ggplot(alfa_larga, aes(x = SampleType, y = Valor, color = SampleType)) +
  geom_boxplot(alpha = 0.2, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2) +
  facet_wrap(~ Indice, scales = "free_y") +
  labs(x = NULL, y = NULL,
       title = "Diversidad alfa a 58.688 lecturas por muestra") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")
print(p_alfa)
ggsave("figures/03_diversidad_alfa.png", p_alfa, width = 11, height = 5, dpi = 300)

# 5. Pruebas globales (exploratorias) -------------------------------------
kw_shannon  <- kruskal.test(Shannon  ~ SampleType, data = alfa)
kw_observed <- kruskal.test(Observed ~ SampleType, data = alfa)
kw_shannon
kw_observed

# 6. Robustez: ¿cambia el patrón con 100.000 lecturas? ---------------------
comp <- inner_join(alfa, alfa100, by = c("Muestra", "SampleType"),
                   suffix = c("_58k", "_100k"))
nrow(comp)                                       # 22 muestras en común
cor(comp$Shannon_58k,  comp$Shannon_100k,  method = "spearman")
cor(comp$Observed_58k, comp$Observed_100k, method = "spearman")