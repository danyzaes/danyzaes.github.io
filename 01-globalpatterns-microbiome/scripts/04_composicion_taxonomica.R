# =====================================================================
# 04_composicion_taxonomica.R — Nexo Bioinformática, Proyecto 01
# Objetivo: analizar y graficar la composición taxonómica relativa
#           a nivel de Phylum (Top 10) y Genus (Top 15) por muestra
#           y por hábitat
# Entradas: data/gp_ambiental_filtrado.rds
# Salidas : results/composicion_*.csv, figures/05_*.png
# =====================================================================

# 0. Configuración ------------------------------------------------------
library(phyloseq)
library(ggplot2)
library(dplyr)
library(tidyr)

set.seed(123)

TOP_PHYLA  <- 10
TOP_GENERA <- 15

# 1. Cargar datos y transformar a abundancia relativa -------------------
gp_filt <- readRDS("data/gp_ambiental_filtrado.rds")   # 23 muestras, 15058 taxa
stopifnot(nsamples(gp_filt) == 23)

gp_rel <- transform_sample_counts(gp_filt, function(x) x / sum(x))
stopifnot(all.equal(unname(sample_sums(gp_rel)), rep(1, nsamples(gp_rel))))

# 2. Función auxiliar para aglomerar y resumir Top N taxones ------------
resumir_taxon <- function(ps_rel, rango, top_n) {
  # Aglomerar al nivel taxonómico deseado (incluyendo sin clasificar como NA)
  ps_glom <- tax_glom(ps_rel, taxrank = rango, NArm = FALSE)
  df      <- psmelt(ps_glom)
  
  # Limpiar etiquetas vacías o NA
  df[[rango]] <- as.character(df[[rango]])
  df[[rango]][is.na(df[[rango]]) | df[[rango]] == ""] <- "Sin clasificar"
  
  # Identificar los top_n taxones según abundancia relativa media global
  top_taxa <- df |>
    filter(.data[[rango]] != "Sin clasificar") |>
    group_by(Taxon = .data[[rango]]) |>
    summarise(Abund_media = mean(Abundance), .groups = "drop") |>
    arrange(desc(Abund_media)) |>
    slice_head(n = top_n) |>
    pull(Taxon)
  
  # Reclasificar taxones minoritarios en "Otros"
  df <- df |>
    mutate(Taxon_plot = ifelse(.data[[rango]] %in% c(top_taxa, "Sin clasificar"),
                               .data[[rango]],
                               "Otros"))
  
  # Sumar abundancias por muestra y categoría agrupada
  df_muestra <- df |>
    group_by(Sample, SampleType, Taxon_plot) |>
    summarise(Abundancia = sum(Abundance), .groups = "drop")
  
  # Ordenar niveles: Top N de mayor a menor, luego "Sin clasificar" y "Otros"
  niveles <- c(top_taxa,
               intersect("Sin clasificar", unique(df_muestra$Taxon_plot)),
               intersect("Otros", unique(df_muestra$Taxon_plot)))
  df_muestra$Taxon_plot <- factor(df_muestra$Taxon_plot, levels = niveles)
  
  # Resumen promedio por hábitat
  df_habitat <- df_muestra |>
    group_by(SampleType, Taxon_plot) |>
    summarise(Abundancia_media = round(100 * mean(Abundancia), 2),
              Abundancia_sd    = round(100 * sd(Abundancia), 2),
              .groups = "drop")
  
  list(por_muestra = df_muestra, por_habitat = df_habitat)
}

# 3. Nivel Phylum (Top 10) ----------------------------------------------
res_phylum <- resumir_taxon(gp_rel, rango = "Phylum", top_n = TOP_PHYLA)

# Verificar que cada muestra sume 1 (100%)
check_phy <- res_phylum$por_muestra |>
  group_by(Sample) |>
  summarise(total = sum(Abundancia))
stopifnot(all.equal(check_phy$total, rep(1, nrow(check_phy))))

write.csv(res_phylum$por_habitat,
          "results/composicion_phylum_por_habitat.csv", row.names = FALSE)

# Paleta cromática diferenciada (evitando tonos monocromáticos confusos)
paleta_phylum <- c(
  "#1b9e77", "#d95f02", "#7570b3", "#66a61e", "#e6ab02",
  "#a6761d", "#1f78b4", "#b2df8a", "#fb9a99", "#fdbf6f",
  "#8da0cb", "#bdbdbd"
)[seq_along(levels(res_phylum$por_muestra$Taxon_plot))]

# 3.1 Gráfico por muestra (facetado por hábitat)
p_phy_muestra <- ggplot(res_phylum$por_muestra,
                        aes(x = Sample, y = Abundancia * 100, fill = Taxon_plot)) +
  geom_col(width = 0.85) +
  facet_grid(~ SampleType, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = paleta_phylum) +
  labs(x = NULL, y = "Abundancia relativa (%)", fill = "Phylum",
       title = "Composición bacteriana por muestra (Top 10 Phyla)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        strip.text  = element_text(face = "bold", size = 8.5),
        panel.grid.major.x = element_blank())
print(p_phy_muestra)
ggsave("figures/05a_composicion_phylum_muestras.png", p_phy_muestra,
       width = 12, height = 6, dpi = 300)

# 3.2 Gráfico promediado por hábitat
p_phy_hab <- ggplot(res_phylum$por_habitat,
                    aes(x = SampleType, y = Abundancia_media, fill = Taxon_plot)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = paleta_phylum) +
  labs(x = NULL, y = "Abundancia relativa media (%)", fill = "Phylum",
       title = "Perfil taxonómico promedio por hábitat (Top 10 Phyla)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_blank())
print(p_phy_hab)
ggsave("figures/05b_composicion_phylum_habitat.png", p_phy_hab,
       width = 9, height = 5.5, dpi = 300)

# 4. Nivel Genus (Top 15) -----------------------------------------------
res_genus <- resumir_taxon(gp_rel, rango = "Genus", top_n = TOP_GENERA)

write.csv(res_genus$por_habitat,
          "results/composicion_genus_por_habitat.csv", row.names = FALSE)

paleta_genus <- c(
  "#1f78b4", "#33a02c", "#e31a1c", "#ff7f00", "#6a3d9a",
  "#b15928", "#a6cee3", "#b2df8a", "#fb9a99", "#fdbf6f",
  "#cab2d6", "#ffff99", "#1b9e77", "#d95f02", "#7570b3",
  "#636363", "#bdbdbd"
)[seq_along(levels(res_genus$por_muestra$Taxon_plot))]

p_gen_hab <- ggplot(res_genus$por_habitat,
                    aes(x = SampleType, y = Abundancia_media, fill = Taxon_plot)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = paleta_genus) +
  labs(x = NULL, y = "Abundancia relativa media (%)", fill = "Genus",
       title = "Perfil taxonómico promedio por hábitat (Top 15 Géneros)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_blank(),
        legend.text = element_text(face = "italic"))
print(p_gen_hab)
ggsave("figures/05c_composicion_genus_habitat.png", p_gen_hab,
       width = 10, height = 6, dpi = 300)