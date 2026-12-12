# Actividad 2 grupal, grupo 5: RNA-seq Obeso 1 frente a Normopeso
# Expresión diferencial con DESeq2 siguiendo el script de clase "Tema6. RNA-seq.R"
# Adaptado a las carpetas de Raquel:
#   datos/TallerGrupal_Ficheros/  -> Design.csv y Transcrito_a_Gen.tsv
#   results/fastp/                -> JSON de fastp (<muestra>_fastp.json)
#   results/salmon/<muestra>/     -> quant.sf de Salmon
# Ejecutar desde la carpeta ~/Actividad-Grupal-Simpson:
#   Rscript 03_DESeq2_Raquel_VSCode.R

# ------------------------------------------------------------------------------
# 0. Rutas
# ------------------------------------------------------------------------------
DATOS <- "datos/TallerGrupal_Ficheros/TallerGrupal_Ficheros"
QUANT <- "results/salmon"
FASTP <- "results/fastp"

# ------------------------------------------------------------------------------
# 1. Configuración inicial (igual que en el Tema 6)
# ------------------------------------------------------------------------------
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in c("DESeq2", "tximport", "EnhancedVolcano")) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)
}
for (p in c("ggplot2", "pheatmap", "jsonlite")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(DESeq2); library(tximport); library(EnhancedVolcano)
library(ggplot2); library(pheatmap); library(jsonlite)

options(bitmapType = "cairo")  # para que las tildes salgan bien en los PNG
dir.create("Resultados", showWarnings = FALSE)
dir.create("Figuras", showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 2. Metadatos: nos quedamos solo con nuestra comparación
# ------------------------------------------------------------------------------
metadata <- read.csv(file.path(DATOS, "Design.csv"))
metadata <- metadata[metadata$Condition %in% c("Sobrepeso/Obeso1", "Normopeso"), ]
rownames(metadata) <- metadata$Sample
metadata$grupo <- ifelse(metadata$Condition == "Sobrepeso/Obeso1", "Obeso1", "Normopeso")
metadata$grupo <- factor(metadata$grupo, levels = c("Normopeso", "Obeso1"))  # Normopeso = referencia
print(metadata)

# ------------------------------------------------------------------------------
# 3. Unificar transcritos en genes con tximport
# ------------------------------------------------------------------------------
tx2gene <- read.delim(file.path(DATOS, "Transcrito_a_Gen.tsv"), header = FALSE,
                      col.names = c("TXNAME", "GENEID"))
print(head(tx2gene))
cat("Transcritos:", nrow(tx2gene), "| Genes:", length(unique(tx2gene$GENEID)), "\n")

files <- file.path(QUANT, metadata$Sample, "quant.sf")
names(files) <- metadata$Sample
print(files)
stopifnot(all(file.exists(files)))  # si falla, revisa las rutas de arriba

txi <- tximport(files, type = "salmon", tx2gene = tx2gene)
counts <- round(txi$counts)
print(head(counts))
write.csv(counts, "Resultados/matriz_conteos_por_gen.csv")

cat("Genes en la matriz:", nrow(counts), "\n")
cat("Muestras en la matriz:", ncol(counts), "\n")
print(table(metadata$grupo))
lib <- data.frame(muestra = colnames(counts), conteos = colSums(counts), grupo = metadata$grupo)
print(lib)

# ------------------------------------------------------------------------------
# 4. Análisis diferencial con DESeq2
# ------------------------------------------------------------------------------
dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~grupo)

n_antes <- nrow(dds)
dds <- dds[rowSums(counts(dds)) >= 10, ]
cat("Genes antes del filtro:", n_antes, "| después:", nrow(dds), "\n")

# vst() necesita más de 1000 genes, así que usamos varianceStabilizingTransformation()
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

dds <- DESeq(dds)

sf <- estimateSizeFactorsForMatrix(counts)
print(sf)
write.csv(data.frame(size_factor = round(sf, 3)), "Resultados/factores_de_tamano.csv")

res <- results(dds, contrast = c("grupo", "Obeso1", "Normopeso"), alpha = 0.05)
summary(res)

res_df <- as.data.frame(res)
res_df$Gene.Name <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]
write.csv(res_df, "Resultados/resultados_DESeq2.csv", row.names = FALSE)

norm_counts <- counts(dds, normalized = TRUE)
write.csv(round(norm_counts, 1), "Resultados/conteos_normalizados.csv")

# DEGs (padj < 0,05 y |log2FC| > 1, como en clase)
deg <- res_df[which(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1), ]
cat("DEGs totales:", nrow(deg), "| sobreexpresados:", sum(deg$log2FoldChange > 0),
    "| infraexpresados:", sum(deg$log2FoldChange < 0), "\n")
print(deg[, c("Gene.Name", "baseMean", "log2FoldChange", "padj")])

# Histograma de p-valores (control del Tema 6)
png("Figuras/figS_hist_pvalores.png", width = 1600, height = 1200, res = 200)
hist(res$pvalue, breaks = 20, main = "Distribución de p-valores", xlab = "p-valor")
dev.off()

