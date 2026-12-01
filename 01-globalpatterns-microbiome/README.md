# Análisis de Diversidad y Estructura Microbiana en Múltiples Hábitats (`GlobalPatterns`)

**Nexo Bioinformática — Proyecto 01**  
*Pipeline reproducible en R para ecología microbiana y análisis de amplicones 16S rRNA*

---

## Descripción General

Este proyecto implementa un flujo de trabajo bioinformático y estadístico completo para caracterizar comunidades bacterianas a través de distintos ambientes naturales y asociados al huésped utilizando el conjunto de datos de referencia **GlobalPatterns** (Caporaso et al., 2011). 

El análisis evalúa la profundidad de secuenciación, la diversidad intra-muestra ($\alpha$), la diferenciación comunitaria entre hábitats ($\beta$) y la composición taxonómica relativa, incorporando pruebas de sensibilidad para verificar que las conclusiones biológicas sean robustas frente al método de normalización empleado.

---

## Estructura del Repositorio

```text
├── data/                         # Objetos phyloseq procesados (.rds)
│   ├── gp_completo.rds
│   ├── gp_ambiental_sin_ceros.rds
│   ├── gp_ambiental_filtrado.rds
│   ├── gp_rarefaccionado_58688.rds
│   └── gp_rarefaccionado_100k.rds
├── scripts/                      # Código modular y reproducible
│   ├── 01_preprocesamiento.R
│   ├── 02_diversidad_alfa.R
│   ├── 03_diversidad_beta.R
│   └── 04_composicion_taxonomica.R
├── results/                      # Tablas estadísticas y métricas exportadas (.csv)
├── figures/                      # Visualizaciones de alta resolución (300 dpi, .png)
└── README.md
