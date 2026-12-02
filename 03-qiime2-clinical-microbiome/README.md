# Dinámica Longitudinal y Descubrimiento de Biomarcadores Clínicos del Microbioma Intestinal (QIIME 2)

Pipeline bioinformático reproducible de extremo a extremo (*end-to-end*) para el procesamiento de lecturas crudas de secuenciación pareada de amplicones **16S rRNA (región V4)**, reconstrucción filogenética, modelado longitudinal de estabilidad microbiana y detección de biomarcadores composicionales mediante **QIIME 2** y **Python**.

---

## 1. Control de Calidad y Generación de ASVs (`DADA2`)

Las lecturas pareadas crudas (`R1` y `R2`, formato Illumina MiSeq Phred+33) se importaron mediante un archivo manifiesto (`PairedEndFastqManifestPhred33V2`). Tras evaluar los perfiles de calidad por posición, se ejecutó **DADA2** truncando las lecturas en `240 pb` (*forward*) y `160 pb` (*reverse*), logrando ensamblar entre el **75.5 % y 85.6 %** de los pares y reteniendo una mediana del **79.20 %** de secuencias libres de quimeras.

![Control de Calidad DADA2](figures/01_control_calidad_dada2.png)

---

## 2. Trayectoria Longitudinal y Resiliencia Microbiana (`q2-longitudinal`)

Se evaluó la evolución temporal del microbioma a lo largo de 150 días de seguimiento comparando la ventana temprana post-perturbación (`Early_Dysbiosis`, días $\le 10$) frente a la fase de estabilización (`Late_Recovery`, días $> 10$). El análisis de distancias intra-sujeto respecto al día 0 (`first-distances` sobre *Unweighted UniFrac*) cuantifica el desplazamiento composicional continuo durante la recuperación ecológica.

![Trayectoria Longitudinal](figures/02_trayectoria_longitudinal_lme.png)

---

## 3. Ordenación Multivariada Filogenética (`Unweighted UniFrac`)

Mediante el alineamiento múltiple de las secuencias representativas de ASVs (`MAFFT`) y la construcción de un árbol filogenético enraizado (`FastTree`), se calculó la matriz de distancias evolutivas **Unweighted UniFrac**. El Análisis de Coordenadas Principales (**PCoA**) explica el **55.17 %** de la variación total en sus dos primeros componentes (`PC1: 35.26 %`, `PC2: 19.91 %`), evidenciando la estructuración temporal de las muestras.

![PCoA Unweighted UniFrac](figures/03_pcoa_unifrac_clinico.png)

---

## 4. Descubrimiento de Biomarcadores con `ANCOM-BC`

Para superar el sesgo de fracción de muestreo inherente a los datos composicionales de secuenciación, se aplicó **ANCOM-BC** (*Analysis of Compositions of Microbiomes with Bias Correction*) a nivel taxonómico de género (`Level 6`), contrastando `Late_Recovery` frente a `Early_Dysbiosis` como referencia:

| Taxón (Género / Familia) | Log-Fold Change (LFC) | Valor $q$ ajustado (FDR) | Fase Enriquecida |
| :--- | :---: | :---: | :--- |
| ***Anaeroplasma*** | `-4.11` | `7.70e-41` | `Early_Dysbiosis` |
| ***Pseudomonas*** | `-2.26` | `2.90e-27` | `Early_Dysbiosis` |
| ***Ruminococcus*** | `-2.24` | `1.66e-42` | `Early_Dysbiosis` |
| **Fam. *Ruminococcaceae*** | `+2.02` | `1.28e-14` | `Late_Recovery` |

![Biomarcadores ANCOM-BC](figures/04_biomarcadores_ancombc.png)

---

## Estructura del Repositorio y Reproducibilidad

* `notebooks/03_qiime2_microbioma_longitudinal.ipynb`: Notebook reproducible con instalación automatizada de QIIME 2 mediante `micromamba` y flujo completo en Bash + Python.
* `results/`: Tablas exportadas en formato `.csv` (`dada2_retencion_resumen.csv`, `trayectoria_longitudinal_diversidad.csv`, `ancombc_biomarcadores.csv`).
* `visualizations/`: Artefactos interactivos de QIIME 2 (`.qzv`) compatibles con [QIIME 2 View](https://view.qiime2.org/).
* `figures/`: Visualizaciones de alta resolución (300 DPI) generadas en Python (`matplotlib` / `seaborn`).
