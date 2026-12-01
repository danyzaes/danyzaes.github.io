# Análisis Composicional y Modelado Predictivo de la Microbiota Intestinal Humana (HITChip Atlas)

**Autora:** Ledy Daniela Zamora Esquivel  
**Herramientas:** Python (`scikit-bio`, `scikit-learn`, `scipy`, `pandas`, `numpy`, `matplotlib`)  
**Área:** Bioinformática / Ecología Microbiana y Ciencia de Datos  

## 🔬 Descripción del Proyecto
Este caso de estudio evalúa la estructura composicional y la capacidad predictiva de los perfiles de microbiota intestinal humana provenientes del conjunto de datos **HITChip Atlas**, comparando cohortes basales de **Europa Central (`CE`, n = 120)** y **Europa del Norte (`NE`, n = 90)**. Se aplicó transformación **Centered Log-Ratio (CLR)** y distancia de **Aitchison** para eliminar el sesgo de cierre composicional, integrando agrupamiento jerárquico de Ward, ordenación multivariada (PCA), pruebas no paramétricas con corrección Benjamini-Hochberg (FDR) y clasificación supervisada mediante **Random Forest**.

## 📈 Resultados Clave

### 1. Estructura Comunitaria y Ordenación Multivariada (PCA sobre CLR)
- **Núcleo Dominante:** El análisis de abundancia relativa y clustering jerárquico identifica un núcleo central conformado por *Clostridium cluster IV* (~38.7 %), *Clostridium cluster XIVa* y *Bacteroidetes*, con segregación parcial asociada al origen geográfico.
- **Separación Regional (PCA):** Los dos primeros componentes explican el **36.96 %** de la varianza composicional total (**PC1: 21.28 %**, **PC2: 15.68 %**), mostrando diferencias estadísticamente significativas entre `CE` y `NE` en ambos ejes (**PC1:** p = 3.24 × 10⁻²; **PC2:** p = 3.07 × 10⁻⁶), impulsadas por el gradiente opuesto entre *Bacteroidetes* y *Actinobacteria*.

![Heatmap de Abundancia Relativa](figures/01_abundancia_relativa_heatmap.png)  
*Figura 1. Mapa de calor de abundancia relativa (log10[Abundancia Relativa % + 0.1]) de los 20 taxones principales en muestras basales (n = 210). Las filas y columnas fueron ordenadas mediante agrupamiento jerárquico de Ward sobre distancia de Aitchison (CLR). La barra lateral izquierda indica la cohorte geográfica de procedencia (`region: CE` en verde, n = 120; `region: NE` en naranja, n = 90).*

![Biplot PCA Composicional](figures/02_pca_composicional.png)  
*Figura 2. Biplot de Análisis de Componentes Principales (PCA) sobre matriz transformada por Centered Log-Ratio (CLR). Los marcadores en forma de cruz (`X`) representan los centroides de cada región (`CE` vs `NE`), y los vectores negros proyectan las contribuciones principales (loadings) de los 6 taxones con mayor magnitud sobre PC1 (21.28 %) y PC2 (15.68 %). Valores p derivados de pruebas U de Mann-Whitney.*

### 2. Biomarcadores de Abundancia Diferencial (FDR < 0.05)
- **Enriquecidos en Europa Central (`CE`):** *Bacteroidetes* (ΔCLR = +0.753, q = 9.83 × 10⁻⁵; 25.59 % vs 14.67 %), *Clostridium cluster IV* (q = 7.20 × 10⁻³), *Proteobacteria* (q = 4.54 × 10⁻³) y *Clostridium cluster XIII* (q = 3.21 × 10⁻²).
- **Enriquecidos en Europa del Norte (`NE`):** *Actinobacteria* (ΔCLR = −0.730, q = 5.13 × 10⁻⁶; 3.05 % vs 1.88 %), *Clostridium cluster III* (q = 4.54 × 10⁻³), *Bacilli* (q = 4.54 × 10⁻³) y *Clostridium cluster XVIII* (q = 4.54 × 10⁻³).

![Abundancia Diferencial FDR](figures/03_abundancia_diferencial.png)  
*Figura 3. Tamaño de efecto composicional (ΔCLR = Media CLR CE − Media CLR NE) y significancia estadística para los 20 taxones evaluados. Las barras coloreadas señalan diferencias significativas tras corrección por tasa de falsos descubrimientos de Benjamini-Hochberg (FDR < 0.05; * q < 0.05, ** q < 0.01, *** q < 0.001).*

### 3. Clasificación Supervisada (Random Forest 5-Fold CV)
- **Desempeño Predictivo:** El clasificador alcanza un **AUC-ROC promedio de 0.764 ± 0.058** en validación cruzada estratificada (AUC global Out-Of-Fold de **0.769**) y una exactitud global del **73 %**.
- **Consistencia de Biomarcadores:** Los taxones con mayor importancia Gini (*Actinobacteria*, *Bacteroidetes*, *Clostridium cluster XVIII*, *Proteobacteria* y *Clostridium cluster III*) coinciden directamente con los taxones significativos del análisis diferencial.

![Curva ROC e Importancia de Taxones](figures/04_random_forest_roc_importancia.png)  
*Figura 4. Evaluación del modelo predictivo Random Forest mediante validación cruzada estratificada de 5 pliegues. Izquierda: curvas ROC individuales por pliegue, curva ROC media e intervalo de ± 1 desviación estándar (AUC = 0.764 ± 0.058; AUC global OOF = 0.769). Derecha: los 12 taxones más discriminativos ordenados por disminución media de impureza Gini (± 1 DE).*

## 📁 Archivos del Repositorio
- `notebooks/02_analisis_exploratorio_microbioma.ipynb`: Notebook reproducible con el flujo completo en Python (normalización CLR, clustering, PCA, pruebas FDR y Random Forest).
- `data/microbiota_abundancia_relativa.csv`: Matriz limpia de abundancia relativa (%) tras filtrado de prevalencia (≥ 15 %).
- `data/microbiota_clr.csv`: Matriz transformada en espacio composicional Centered Log-Ratio (CLR).
- `data/metadatos_muestras.csv`: Metadatos clínicos y regionales de las 210 muestras basales analizadas.
- `results/abundancia_diferencial_fdr.csv`: Resultados estadísticos completos de Mann-Whitney U y valores q ajustados por Benjamini-Hochberg.
- `results/pca_coordenadas_muestras.csv` y `results/pca_loadings_taxones.csv`: Coordenadas muestrales y contribuciones vectoriales (loadings) del PCA.
- `results/rf_importancia_taxones.csv`: Ranking de importancia predictiva (Gini) promediada en los 5 pliegues.
- `figures/`: Gráficos de alta resolución (300 DPI) generados por el pipeline.
- `data/metadatos_muestras.csv`: Metadatos clínicos y regionales de las 210 muestras basales analizadas.
- `results/abundancia_diferencial_fdr.csv`: Resultados estadísticos completos de Mann-Whitney U y valores $q$ ajustados por Benjamini-Hochberg.
- `results/pca_coordenadas_muestras.csv` y `results/pca_loadings_taxones.csv`: Coordenadas muestrales y contribuciones vectoriales (*loadings*) del PCA.
- `results/rf_importancia_taxones.csv`: Ranking de importancia predictiva (Gini) promediada en los 5 pliegues.
- `figures/`: Gráficos de alta resolución (300 DPI) generados por el pipeline.
