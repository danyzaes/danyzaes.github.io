# Diversidad y Estructura Microbiana en Múltiples Hábitats — 16S rRNA (`GlobalPatterns`)

**Autora:** Ledy Daniela Zamora Esquivel  
**Herramientas:** RStudio (`phyloseq`, `vegan`, `dplyr`, `tidyr`, `ggplot2`)  
**Área:** Bioinformática / Ecología Microbiana  

## 🔬 Descripción del Proyecto
Este caso de estudio implementa un pipeline bioinformático y estadístico reproducible para caracterizar comunidades bacterianas a través de 8 hábitats ambientales y asociados al huésped (`Soil`, `Feces`, `Skin`, `Tongue`, `Freshwater`, `Freshwater (creek)`, `Ocean` y `Sediment (estuary)`) utilizando el dataset de referencia **GlobalPatterns**. Se evaluaron el esfuerzo de secuenciación, la diversidad alfa ($\alpha$) y beta ($\beta$), la ordenación multivariada y la composición taxonómica relativa, incorporando análisis de sensibilidad para comprobar la estabilidad de los resultados frente al método de normalización.

## 📈 Resultados Clave

### 1. Control de Calidad y Normalización Dual
- Se excluyeron las 3 muestras control (`Mock`) y 443 taxones exclusivos de ellas, conservando **23 muestras ambientales** (`18.773` OTUs).
- **Rarefacción (`58.688` lecturas/muestra):** Retuvo el 100 % de las muestras (`12.650` OTUs) para estimaciones insesgadas de diversidad alfa, con un control paralelo a `100.000` lecturas.
- **Filtrado por prevalencia ($\ge 2$ muestras) y escalado relativo (TSS):** Conservó `15.058` OTUs para evitar pérdida de información en diversidad beta y taxonomía.

### 2. Diversidad Alfa y Estabilidad
- **Diferencias entre hábitats:** La prueba de Kruskal-Wallis confirmó variaciones significativas en la diversidad de Shannon ($\chi^2 = 19.31$, $p = 0.00728$), destacando suelos y sedimentos con la mayor riqueza y equitatividad.
- **Robustez frente a profundidad:** La correlación de Spearman entre las profundidades de `58.688` y `100.000` lecturas fue de $\rho = 1.000$, demostrando que el ordenamiento de diversidad es invariante al esfuerzo de muestreo.

### 3. Estructura Comunitaria (Diversidad Beta) y Taxonomía
- **PERMANOVA (`adonis2`):** El tipo de hábitat explica el **69.5 %** de la variación total en la composición bacteriana ($R^2 = 0.695$, $F = 4.89$, $p = 0.001$), acompañado de heterogeneidad en las dispersiones internas (`betadisper`: $F = 3.03$, $p = 0.035$).
- **Ordenación y Sensibilidad:** El análisis NMDS alcanzó convergencia con un estrés adecuado ($\text{Stress} = 0.1725$), y el test de Mantel confirmó concordancia casi perfecta entre normalización por proporción y rarefacción ($r = 0.999$, $p = 0.001$).

## 📊 Visualizaciones Principales

![Diversidad Alfa por Hábitat](figures/03_diversidad_alfa.png)  
*Figura 1. Comparación de riqueza observada, índice de Shannon y Gini-Simpson a 58.688 lecturas por muestra.*

![Ordenación NMDS Bray-Curtis](figures/04b_ordenacion_nmds.png)  
*Figura 2. Ordenación NMDS basada en distancias de Bray-Curtis (Stress = 0.1725; PERMANOVA R² = 0.695, p = 0.001).*

![Composición Taxonómica por Hábitat](figures/05b_composicion_phylum_habitat.png)  
*Figura 3. Perfil taxonómico relativo promedio por hábitat (Top 10 Phyla).*

## 📁 Archivos del Repositorio
- `scripts/01_preprocesamiento.R`: Filtrado de muestras *Mock*, diagnóstico de profundidad, curvas de rarefacción y normalización.
- `scripts/02_diversidad_alfa.R`: Cálculo de riqueza observada, Shannon, Simpson, Pielou, Kruskal-Wallis y prueba de sensibilidad.
- `scripts/03_diversidad_beta.R`: Distancias Bray-Curtis, ordenación PCoA/NMDS, PERMANOVA (`adonis2`), `betadisper` y test de Mantel.
- `scripts/04_composicion_taxonomica.R`: Aglomeración taxonómica y perfiles relativos por Phylum (Top 10) y Genus (Top 15).
- `results/`: Tablas estadísticas exportadas en formato `.csv` y registro de sesión (`sessionInfo.txt`).
- `figures/`: Gráficos científicos exportados a 300 dpi (`.png`).
