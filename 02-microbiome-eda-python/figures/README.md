# Análisis Composicional y Modelado Predictivo de la Microbiota Intestinal Humana (HITChip Atlas)

Estudio bioinformático y de ciencia de datos aplicado a perfiles de microbiota intestinal humana provenientes del conjunto de datos **HITChip Atlas** (`scikit-bio`), comparando cohortes basales de **Europa Central (`CE`, $n = 120$)** y **Europa del Norte (`NE`, $n = 90$)**.

El flujo de trabajo aborda la naturaleza composicional de los datos microbianos mediante transformación **Centered Log-Ratio (CLR)** y geometría de **Aitchison**, combinando agrupamiento jerárquico, ordenación multivariada (PCA), pruebas no paramétricas con control de tasa de falsos descubrimientos (FDR) y clasificación supervisada mediante **Random Forest**.

---

## Estructura del Repositorio

```text
02-microbiome-eda-python/
├── README.md
├── notebooks/
│   └── 02_analisis_exploratorio_microbioma.ipynb
├── data/
│   ├── metadatos_muestras.csv
│   ├── microbiota_abundancia_relativa.csv
│   └── microbiota_clr.csv
├── figures/
│   ├── 01_abundancia_relativa_heatmap.png
│   ├── 02_pca_composicional.png
│   ├── 03_abundancia_diferencial.png
│   └── 04_random_forest_roc_importancia.png
└── results/
    ├── abundancia_diferencial_fdr.csv
    ├── pca_coordenadas_muestras.csv
    ├── pca_loadings_taxones.csv
    └── rf_importancia_taxones.csv
