# Análisis Composicional y Modelado Predictivo de la Microbiota Intestinal Humana (HITChip Atlas)

**Autora:** Ledy Daniela Zamora Esquivel  
**Herramientas:** Python (`scikit-bio`, `scikit-learn`, `scipy`, `pandas`, `numpy`, `matplotlib`)  
**Área:** Bioinformática / Ecología Microbiana y Ciencia de Datos  

## 🔬 Descripción del Proyecto
Este caso de estudio evalúa la estructura composicional y la capacidad predictiva de los perfiles de microbiota intestinal humana provenientes del conjunto de datos **HITChip Atlas**, comparando cohortes basales de **Europa Central (`CE`, n = 120)** y **Europa del Norte (`NE`, n = 90)**. Se aplicó transformación **Centered Log-Ratio (CLR)** y distancia de **Aitchison** para eliminar el sesgo de cierre composicional, integrando agrupamiento jerárquico de Ward, ordenación multivariada (PCA), pruebas no paramétricas con corrección Benjamini-Hochberg (FDR) y clasificación supervisada mediante **Random Forest**.

## 📈 Resultados Clave

### 1. Estructura Comunitaria y Ordenación Multivariada (PCA sobre CLR)
- **Núcleo Dominante:** El análisis de abundancia relativa y clustering jerárquico identifica un núcleo central conformado por *Clostridium cluster IV* (~38.7 %), *Clostridium cluster XIVa* y *Bacteroidetes*, con segregación parcial asociada al origen geográfico.
- **Separación Regional (PCA):** Los dos primeros componentes explican el **36.96 %** de la varianza composicional total (**PC1: 21.28 %**, **PC2: 15.68 %**), mostrando diferencias estadísticamente significativas entre `CE` y `NE` en ambos ejes (**PC1:** $p = 3.24 \times 10^{-2}$; **PC2:** $p = 3.07 \times 10^{-6}$), impulsadas por el gradiente opuesto entre *Bacteroidetes* y *Actinobacteria*.

![Heatmap de Abundancia Relativa](figures/01_abundancia_relativa_heatmap.png)
![Biplot PCA Composicional](figures/02_pca_composicional.png)

### 2. Biomarcadores de Abundancia Diferencial (FDR < 0.05)
- **Enriquecidos en Europa Central (`CE`):** *Bacteroidetes* ($\Delta\text{CLR} = +0.753$, $q = 9.83 \times 10^{-5}$; 25.59 % vs 14.67 %), *Clostridium cluster IV* ($q = 7.20 \times 10^{-3}$), *Proteobacteria* ($q = 4.54 \times 10^{-3}$) y *Clostridium cluster XIII* ($q = 3.21 \times 10^{-2}$).
- **Enriquecidos en Europa del Norte (`NE`):** *Actinobacteria* ($\Delta\text{CLR} = -0.730$, $q = 5.13 \times 10^{-6}$; 3.05 % vs 1.88 %), *Clostridium cluster III* ($q = 4.54 \times 10^{-3}$), *Bacilli* ($q = 4.54 \times 10^{-3}$) y *Clostridium cluster XVIII* ($q = 4.54 \times 10^{-3}$).

![Abundancia Diferencial FDR](figures/03_abundancia_diferencial.png)

### 3. Clasificación Supervisada (Random Forest 5-Fold CV)
- **Desempeño Predictivo:** El clasificador alcanza un **AUC-ROC promedio de $0.764 \pm 0.058$** en validación cruzada estratificada (AUC global Out-Of-Fold de **0.769**) y una exactitud global del **73 %**.
- **Consistencia de Biomarcadores:** Los taxones con mayor importancia Gini (*Actinobacteria*, *Bacteroidetes*, *Clostridium cluster XVIII*, *Proteobacteria* y *Clostridium cluster III*) coinciden directamente con los taxones significativos del análisis diferencial.

![Curva ROC e Importancia de Taxones](figures/04_random_forest_roc_importancia.png)

## 📁 Archivos del Repositorio
- `notebooks/02_analisis_exploratorio_microbioma.ipynb`: Notebook reproducible con el flujo completo en Python (normalización CLR, clustering, PCA, pruebas FDR y Random Forest).
- `data/microbiota_abundancia_relativa.csv`: Matriz limpia de abundancia relativa (%) tras filtrado de prevalencia ($\ge 15\%$).
- `data/microbiota_clr.csv`: Matriz transformada en espacio composicional Centered Log-Ratio (CLR).
- `data/metadatos_muestras.csv`: Metadatos clínicos y regionales de las 210 muestras basales analizadas.
- `results/abundancia_diferencial_fdr.csv`: Resultados estadísticos completos de Mann-Whitney U y valores $q$ ajustados por Benjamini-Hochberg.
- `results/pca_coordenadas_muestras.csv` y `results/pca_loadings_taxones.csv`: Coordenadas muestrales y contribuciones vectoriales (*loadings*) del PCA.
- `results/rf_importancia_taxones.csv`: Ranking de importancia predictiva (Gini) promediada en los 5 pliegues.
- `figures/`: Gráficos de alta resolución (300 DPI) generados por el pipeline.
