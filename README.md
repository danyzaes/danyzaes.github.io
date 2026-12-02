¡Hola! Soy Daniela Zamora Esquivel, Bachiller en Biología con énfasis en Biotecnología por la Universidad Nacional de Costa Rica (UNA).

Me especializo en el procesamiento de datos biológicos, bioinformática de microbiomas, modelado estadístico multivariado y visualización científica de datos utilizando RStudio y Python. Mi enfoque combina el rigor científico de laboratorio y campo con herramientas avanzadas de ciencia de datos para transformar conjuntos de datos complejos en decisiones informadas.

## Stack Tecnológico & Herramientas
- **Lenguajes de Programación:** R, Python.
- **Bioinformática & Ecología Microbiana:** `phyloseq`, `vegan`, `QIIME 2`, `scikit-bio`, análisis de amplicones 16S rRNA y datos composicionales (CLR/Aitchison).
- **Análisis Estadístico & ML:** `tidyverse`, `ggplot2`, `factoextra`, `car`, `rstatix`, `pandas`, `scipy`, `scikit-learn`.
- **Desarrollo & Despliegue:** Streamlit, RStudio, Jupyter Notebooks, VS Code, Git / GitHub Pages.
- **Áreas de Dominio:** Bioinformática y ecología microbiana, biotecnología agrícola y ambiental, calidad de agua y biofiltros (RAS), cinética de fermentación/compostaje, y biotecnología aplicada a la salud.

## Casos de Estudio y Proyectos

### 1. Diversidad y Estructura Microbiana en Múltiples Hábitats - 16S rRNA (GlobalPatterns)
- **Descripción:** Pipeline reproducible de ecología microbiana para evaluar profundidad de secuenciación, diversidad α y β, ordenación multivariada (PCoA/NMDS) y composición taxonómica a través de 8 hábitats ambientales y asociados al huésped.
- **Stack:** RStudio (`phyloseq`, `vegan`, `dplyr`, `tidyr`, `ggplot2`), GitHub Pages.
- **Resultados:** Diferenciación significativa de comunidades por hábitat (PERMANOVA R² = 0.695, p = 0.001; Kruskal-Wallis Shannon p = 0.0073), con alta estabilidad frente al método de normalización (Spearman ρ = 1.000; Mantel r = 0.999).
- **Repositorio:** [Ver proyecto (`01-globalpatterns-microbiome`)](./01-globalpatterns-microbiome/)

### 2. Análisis Composicional y Modelado Predictivo de la Microbiota Intestinal Humana (HITChip Atlas)
- **Descripción:** Evaluación composicional (transformación CLR y distancia de Aitchison) de perfiles de microbiota intestinal en cohortes europeas (CE vs NE), integrando agrupamiento jerárquico de Ward, PCA, abundancia diferencial con corrección Benjamini-Hochberg (FDR) y clasificación supervisada mediante Random Forest.
- **Stack:** Python (`scikit-bio`, `scikit-learn`, `scipy`, `pandas`, `numpy`, `matplotlib`), Jupyter Notebook, GitHub Pages.
- **Resultados:** Separación regional significativa en PCA composicional (PC2 p = 3.07 × 10⁻⁶), identificación de 8 taxones diferenciales (FDR < 0.05; encabezados por *Actinobacteria* y *Bacteroidetes*) y capacidad predictiva consistente (AUC-ROC promedio = 0.764 ± 0.058 en 5-Fold CV).
- **Repositorio:** [Ver proyecto (`02-microbiome-eda-python`)](./02-microbiome-eda-python/)

### 3. Dinámica Longitudinal y Descubrimiento de Biomarcadores Clínicos del Microbioma Intestinal (QIIME 2)
- **Descripción:** Procesamiento de lecturas crudas pareadas 16S rRNA (región V4) en una cohorte longitudinal de 150 días, integrando depuración de secuencias con DADA2, reconstrucción filogenética (MAFFT/FastTree), clasificación Naive Bayes (515F/806R), trayectorias longitudinales y análisis diferencial con ANCOM-BC.
- **Stack:** QIIME 2 (`DADA2`, `q2-longitudinal`, `ANCOM-BC`), Python (`pandas`, `scipy`, `matplotlib`, `seaborn`), Bash / Micromamba, GitHub Pages.
- **Resultados:** Retención mediana del 79.20 % de lecturas limpias en DADA2, separación filogenética en PCoA Unweighted UniFrac (55.17 % de varianza acumulada en PC1 y PC2) y detección de biomarcadores asociados a recuperación tardía como la familia *Ruminococcaceae* (LFC = +2.02, q = 1.28 × 10⁻¹⁴) frente a *Anaeroplasma* (LFC = −4.11) en fase temprana.
- **Repositorio:** [Ver proyecto (`03-qiime2-clinical-microbiome`)](./03-qiime2-clinical-microbiome/)

### 4. Monitoreo Fisicoquímico y Eficiencia de Biofiltros en Sistemas RAS (40 Días)
- **Descripción:** Análisis de la cinética de nitrificación (AOB y NOB) y eficiencia de remoción de amonio (TAN) durante la maduración microbiológica de un biofiltro acuícola.
- **Stack:** RStudio (`tidyverse`, `ggplot2`), GitHub Pages.
- **Resultados:** Curva cinético-sigmoidal con estabilización del >95 % de remoción de TAN a partir del día 28.

### 5. Cinética de Maduración y Perfil Térmico en Compostaje de Residuos (50 Días)
- **Descripción:** Monitoreo fisicoquímico de las fases mesofílica, termofílica e higienización en la transformación de residuos orgánicos.
- **Stack:** RStudio (`tidyverse`, `ggplot2`), GitHub Pages.
- **Resultados:** Control del pico higienizante (>55 °C) y estabilización de la relación C/N a <12 a temperatura de maduración (25 °C).

### 6. Evaluación Factorial de Bioinsumos y Fitohormonas bajo Estrés Salino (8 Semanas)
- **Descripción:** Análisis factorial (3×3×4) de la respuesta fitohormonal (IAA/GA3) y mitigación del estrés osmótico por salinidad con bioinsumos microbianos.
- **Stack:** RStudio (`tidyverse`, `ggplot2`), GitHub Pages.
- **Resultados:** Rescate del crecimiento vegetal y sostenimiento de síntesis de IAA (>6 ppm) bajo condiciones de salinidad severa (100 mM NaCl).

## Contacto & Colaboraciones
Estoy abierta a colaboraciones académicas, proyectos de consultoría en datos biológicos e investigación aplicada.
- **Ubicación:** Escazú, San José, Costa Rica. Posibilidad de movilización a nivel internacional.
- **LinkedIn:** [linkedin.com/in/ledy-daniela-zamora-esquivel](https://www.linkedin.com/in/ledy-daniela-zamora-esquivel)
- **Correo Personal:** danyzaes96@gmail.com
- **Consultoría & Tutorías Científicas (Nexo Ciencia):** nexociencia45@gmail.com
