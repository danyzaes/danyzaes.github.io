
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org", quiet=TRUE)
if (!requireNamespace("microbiome", quietly = TRUE)) BiocManager::install("microbiome", update=FALSE, ask=FALSE, quiet=TRUE)
library(microbiome)
data(dietswap)
write.csv(as.data.frame(t(abundances(dietswap))), "data/dietswap_otu_raw.csv")
write.csv(meta(dietswap), "data/dietswap_meta_raw.csv")
