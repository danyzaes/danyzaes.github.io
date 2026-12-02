# Dinámica Longitudinal y Descubrimiento de Biomarcadores Clínicos del Microbioma Intestinal (QIIME 2)

**Autora:** Ledy Daniela Zamora Esquivel  
**Herramientas:** QIIME 2 (2024.10 Amplicon: DADA2, MAFFT, FastTree, q2-feature-classifier, q2-longitudinal, ANCOM-BC), Python (pandas, numpy, scipy, matplotlib, seaborn), Bash / Micromamba  
**Área:** Bioinformática / Ecología Microbiana y Ciencia de Datos  

---

## Descripción del Proyecto

Este trabajo procesa lecturas crudas de secuenciación pareada de amplicones **16S rRNA (región hipervariable V4)** correspondientes a una cohorte longitudinal (n = 12 muestras recolectadas durante 150 días de seguimiento). Los archivos `FASTQ` (`R1`/`R2`) se importaron mediante un archivo manifiesto (`PairedEndFastqManifestPhred33V2`) para ejecutar el filtrado de calidad, ensamblaje de pares y remoción de quimeras con **DADA2**, obteniendo Variantes de Secuencia de Amplicón (**ASVs**). Sobre estas secuencias representativas se construyó una filogenia enraizada de *novo* (`MAFFT` + `FastTree`) y se asignó taxonomía utilizando un clasificador **Naive Bayes** entrenado específicamente para los cebadores `515F`/`806R`. Finalmente, se evaluó la trayectoria temporal de la comunidad (`q2-longitudinal`) y se identificaron taxones diferencialmente abundantes mediante **ANCOM-BC**.

---

## Resultados Clave

### 1. Control de Calidad, Denoising y Retención de Secuencias (DADA2)
- **Depuración y ensamblaje pareado:** El truncamiento en `240 pb` (*forward*) y `160 pb` (*reverse*) permitió ensamblar entre el **75.45 % y el 85.60 %** de los pares de lectura iniciales.
- **Resolución de ASVs:** Tras descartar secuencias quiméricas, se conservó una mediana del **79.20 %** de las lecturas de entrada (entre `2,517` y `12,872` lecturas por muestra). Este piso permitió rarefactar la tabla a `2,500` lecturas por muestra sin excluir ninguna observación de la serie temporal.

![Control de Calidad DADA2](figures/01_control_calidad_dada2.png)

*Figura 1. Retención de lecturas a lo largo del flujo DADA2 (`denoise-paired`) para las 12 muestras longitudinales (`F3D0` a `F3D150`). Se comparan las lecturas crudas iniciales (gris), los pares fusionados `R1+R2` (azul) y las lecturas finales libres de quimeras asignadas a ASVs (verde azulado; mediana de retención = 79.20 %).*

---

### 2. Dinámica Longitudinal y Ordenación Filogenética (Unweighted UniFrac)
- **Trayectoria de diversidad filogenética:** El índice de Faith (**Faith's PD**) promedió **6.83** durante la ventana temprana post-perturbación (`Early_Dysbiosis`, días ≤ 10) frente a **5.88** en la etapa estabilizada (`Late_Recovery`, días > 10). El cálculo de distancias intra-sujeto respecto al día 0 (`first-distances`) muestra un desplazamiento composicional sostenido conforme avanza el seguimiento.
- **Separación filogenética (PCoA):** Los dos primeros ejes del Análisis de Coordenadas Principales sobre **Unweighted UniFrac** explican el **55.17 %** de la variación filogenética acumulada (`PC1: 35.26 %`, `PC2: 19.91 %`), separando las muestras tempranas de disbiosis respecto al grupo de recuperación tardía.

![Trayectoria Longitudinal](figures/02_trayectoria_longitudinal_lme.png)

*Figura 2. Evolución temporal del microbioma intestinal a lo largo de 150 días. Izquierda (Panel A): trayectoria del índice `Faith's PD` diferenciando la fase temprana post-perturbación (`Early_Dysbiosis` en ámbar, días ≤ 10) de la etapa estabilizada (`Late_Recovery` en verde azulado, días > 10). Derecha (Panel B): distancia composicional intra-sujeto (`First-Distances` sobre Unweighted UniFrac) calculada respecto al día 0.*

![PCoA Unweighted UniFrac](figures/03_pcoa_unifrac_clinico.png)

*Figura 3. Ordenación PCoA sobre distancias filogenéticas Unweighted UniFrac a partir de la tabla rarefactada (`2,500` lecturas/muestra). Las muestras se agrupan por fase clínica (`Early_Dysbiosis` en ámbar frente a `Late_Recovery` en verde azulado) y se etiquetan según el día de muestreo (`D0`–`D150`) sobre PC1 (35.26 %) y PC2 (19.91 %).*

---

### 3. Biomarcadores de Abundancia Diferencial (ANCOM-BC)
- **Taxones asociados a la fase temprana (Early_Dysbiosis, LFC < 0):** Al corregir el sesgo de fracción de muestreo a nivel de género (`Level 6`), se observó una caída marcada tras los primeros días en *Anaeroplasma* (LFC = −4.11, q = 7.70 × 10⁻⁴¹), *Pseudomonas* (LFC = −2.26, q = 2.90 × 10⁻²⁷) y *Ruminococcus* (LFC = −2.24, q = 1.66 × 10⁻⁴²).
- **Taxones enriquecidos en recuperación tardía (Late_Recovery, LFC > 0):** La estabilización de la comunidad coincidió con el incremento significativo de miembros de la familia *Ruminococcaceae* (LFC = +2.02, q = 1.28 × 10⁻¹⁴), grupo asociado a la fermentación de fibra dietética y síntesis de butirato.

![Biomarcadores ANCOM-BC](figures/04_biomarcadores_ancombc.png)

*Figura 4. Tamaño de efecto (`Log-Fold Change`, LFC) estimado con ANCOM-BC a nivel de género (`Level 6`), tomando `Early_Dysbiosis` como categoría de referencia frente a

## Archivos del Repositorio

- `notebooks/03_qiime2_microbioma_longitudinal.ipynb`: Notebook reproducible con la instalación automatizada de QIIME 2 mediante `micromamba` y el flujo completo desde lecturas `FASTQ` pareadas hasta el análisis diferencial.
- `data/manifest.tsv` y `data/sample-metadata.tsv`: Archivo manifiesto de rutas de secuenciación (`PairedEndFastqManifestPhred33V2`) y metadatos longitudinales de las 12 muestras analizadas.
- `results/dada2_retencion_resumen.csv`: Tabla detallada de conteo y porcentaje de retención de secuencias por muestra en cada etapa de filtrado de DADA2.
- `results/trayectoria_longitudinal_diversidad.csv`: Métricas integradas por punto temporal (`Faith's PD`, `Shannon` y distancia `Unweighted UniFrac` respecto al día 0).
- `results/ancombc_biomarcadores.csv`: Resultados estadísticos completos de abundancia diferencial (`Log-Fold Change` y valores q ajustados por FDR) a nivel de género.
- `visualizations/`: Artefactos interactivos nativos de QIIME 2 (`.qzv`: `01_demux_calidad.qzv`, `02_taxa_barplots.qzv`, `03_permanova_unifrac.qzv`, `04_longitudinal_volatility.qzv`, `05_ancombc_biomarcadores.qzv`) compatibles con QIIME 2 View.
- `figures/`: Gráficos de alta resolución (`300 DPI`) generados en Python a partir de los artefactos exportados.
