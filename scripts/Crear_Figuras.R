#!/usr/bin/env Rscript
# ==============================================================================
# Actividad 2 (Grupo 5) · RNA-seq Obeso 1 frente a Normopeso
# Figuras en calidad de póster: PNG 300 ppp + PDF vectorial
#
# Lee los resultados de DESeq2, fastp y Salmon y genera figuras que se
# entienden por sí solas: título, subtítulo con el diseño y una nota al pie
# con el método y los umbrales usados.
#
# Uso (desde la carpeta del proyecto):  Rscript scripts/figuras_final.R
# ==============================================================================

options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(jsonlite)
  library(grid)
})

dir.create("Figuras", showWarnings = FALSE, recursive = TRUE)
dir.create("Resultados", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 0. Configuración global y estilo de póster
# ------------------------------------------------------------------------------
UMBRAL_P  <- 0.05
UMBRAL_FC <- log2(1.5)  # Cambiar a 1 para exigir un cambio de al menos 2 veces

GRUPO_OBESO  <- "Obeso 1"
GRUPO_NORMO  <- "Normopeso"
OBESOS       <- c("AbrahamSimpson", "HomerSimpson")
MUESTRAS_ORDEN <- c("AbrahamSimpson", "HomerSimpson",
                    "BartSimpson", "LisaSimpson", "MaggieSimpson")

COLORES_GRUPO <- setNames(c("#D55E00", "#0072B2"), c(GRUPO_OBESO, GRUPO_NORMO))

# Paleta Okabe-Ito (apta para daltonismo) en todo el póster
COL_SUBE  <- "#D55E00"
COL_BAJA  <- "#0072B2"
COL_NS    <- "#C8C8C8"

# Texto común de las notas al pie
NOTA_DISENO <- "n = 2 Obeso 1 (Abraham, Homer) frente a n = 3 Normopeso (Bart, Lisa, Maggie)."

# Tipografía sin serifa del sistema (Arial en Windows, Helvetica en Mac, DejaVu en Linux)
FUENTE <- "sans"

theme_poster <- function(base_size = 14) {
  theme_minimal(base_size = base_size, base_family = FUENTE) +
    theme(
      plot.title.position   = "plot",   # alinea título y subtítulo con el borde: nunca se cortan por la izquierda
      plot.caption.position = "plot",
      plot.title    = element_text(face = "bold", size = rel(1.2), color = "grey5",
                                   margin = margin(b = 4)),
      plot.subtitle = element_text(color = "grey30", size = rel(0.85), lineheight = 1.1,
                                   margin = margin(b = 10)),
      plot.caption  = element_text(color = "grey40", size = rel(0.68), hjust = 0,
                                   lineheight = 1.1, margin = margin(t = 10)),
      axis.title    = element_text(face = "bold", size = rel(0.92), color = "grey15"),
      axis.title.x  = element_text(margin = margin(t = 8)),
      axis.title.y  = element_text(margin = margin(r = 8)),
      axis.text     = element_text(color = "grey20", size = rel(0.85)),
      axis.ticks    = element_line(color = "grey60", linewidth = 0.4),
      axis.ticks.length = unit(3, "pt"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
      panel.border     = element_rect(color = "grey70", fill = NA, linewidth = 0.6),
      panel.spacing    = unit(14, "pt"),
      strip.background = element_rect(fill = "grey96", color = "grey70", linewidth = 0.6),
      strip.text       = element_text(face = "bold", color = "grey10", size = rel(0.8),
                                      margin = margin(5, 4, 5, 4)),
      legend.position  = "bottom",
      legend.title     = element_text(face = "bold", size = rel(0.85)),
      legend.text      = element_text(size = rel(0.85)),
      legend.key.spacing.x = unit(10, "pt"),
      legend.margin    = margin(t = 0),
      plot.background  = element_rect(fill = "white", color = NA),
      plot.margin      = margin(14, 18, 12, 14)   # margen generoso: evita recortes en PNG y PDF
    )
}

guardar_ggplot <- function(plot_obj, nombre_base, w, h) {
  ggsave(file.path("Figuras", paste0(nombre_base, ".png")),
         plot = plot_obj, width = w, height = h, units = "in", dpi = 300, bg = "white")
  ggsave(file.path("Figuras", paste0(nombre_base, ".pdf")),
         plot = plot_obj, width = w, height = h, units = "in", device = cairo_pdf, bg = "white")
}

# Parte un texto largo en varias líneas para que nunca se salga de la figura
envolver <- function(x, ancho = 70) paste(strwrap(x, width = ancho), collapse = "\n")

# Formatea p-valores al estilo de artículo: 6,7 × 10⁻⁹ -> "6.7e-09" legible
formato_p <- function(p) {
  ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p))
}

# ------------------------------------------------------------------------------
# 1. Carga y ordenación de resultados
# ------------------------------------------------------------------------------
res  <- read.csv("Resultados/resultados_DESeq2.csv", stringsAsFactors = FALSE)
norm <- as.matrix(read.csv("Resultados/conteos_normalizados.csv",
                           row.names = 1, check.names = FALSE))

if (!"Gene.Name" %in% colnames(res)) res$Gene.Name <- rownames(res)

muestras_full  <- intersect(MUESTRAS_ORDEN, colnames(norm))
norm           <- norm[, muestras_full, drop = FALSE]
nombres_cortos <- sub("Simpson", "", muestras_full)
grupo <- factor(ifelse(muestras_full %in% OBESOS, GRUPO_OBESO, GRUPO_NORMO),
                levels = c(GRUPO_OBESO, GRUPO_NORMO))
colnames(norm) <- nombres_cortos
n_genes <- nrow(norm)

ETQ_SUBE <- paste("Mayor expresión en", GRUPO_OBESO)
ETQ_BAJA <- paste("Menor expresión en", GRUPO_OBESO)
ETQ_NS   <- "No significativo"

res$Estado <- ETQ_NS
sig_idx <- !is.na(res$padj) & res$padj < UMBRAL_P
res$Estado[sig_idx & res$log2FoldChange >  UMBRAL_FC] <- ETQ_SUBE
res$Estado[sig_idx & res$log2FoldChange < -UMBRAL_FC] <- ETQ_BAJA
res$Estado <- factor(res$Estado, levels = c(ETQ_SUBE, ETQ_BAJA, ETQ_NS))

sig <- res[res$Estado != ETQ_NS, ]
sig <- sig[order(sig$log2FoldChange, decreasing = TRUE), ]

TXT_UMBRALES <- sprintf("padj < %s (Benjamini-Hochberg) y |log2FC| > %.2f (cambio ≥ %.1f veces)",
                        UMBRAL_P, UMBRAL_FC, 2^UMBRAL_FC)

cat("=== RESUMEN DE GENES DIFERENCIALES ===\n")
if (nrow(sig) > 0) {
  print(sig[, c("Gene.Name", "baseMean", "log2FoldChange", "padj", "Estado")], row.names = FALSE)
}
cat("Total DEGs significativos:", nrow(sig), "\n\n")

# ------------------------------------------------------------------------------
# Figura 1. Control de calidad (fastp) y cuantificación (Salmon)
# ------------------------------------------------------------------------------
qc <- do.call(rbind, lapply(seq_along(muestras_full), function(i) {
  s <- muestras_full[i]
  f_json <- file.path("results/fastp", paste0(s, "_fastp.json"))
  s_json <- file.path("results/salmon", s, "aux_info", "meta_info.json")
  if (!file.exists(f_json) || !file.exists(s_json)) return(NULL)
  j <- fromJSON(f_json)$summary
  m <- fromJSON(s_json)
  data.frame(
    muestra = nombres_cortos[i],
    grupo   = as.character(grupo[i]),
    etapa   = c("Lecturas crudas", "Tras filtrado (fastp)"),
    pares   = c(j$before_filtering$total_reads, j$after_filtering$total_reads) / 2,
    q30     = 100 * c(j$before_filtering$q30_rate, j$after_filtering$q30_rate),
    mapeo   = m$percent_mapped
  )
}))

if (!is.null(qc)) {
  write.csv(qc, "Resultados/tabla_calidad.csv", row.names = FALSE)

  qc$muestra_x <- factor(qc$muestra, levels = nombres_cortos)

  M1 <- "A. Pares de lecturas"
  M2 <- "B. Bases ≥ Q30 (%)"
  M3 <- "C. Asignación Salmon (%)"
  qc_long <- unique(rbind(
    data.frame(muestra_x = qc$muestra_x, etapa = qc$etapa, medida = M1, valor = qc$pares),
    data.frame(muestra_x = qc$muestra_x, etapa = qc$etapa, medida = M2, valor = qc$q30),
    data.frame(muestra_x = qc$muestra_x, etapa = "Asignación (Salmon)", medida = M3, valor = qc$mapeo)
  ))
  qc_long$etapa  <- factor(qc_long$etapa,
                           levels = c("Lecturas crudas", "Tras filtrado (fastp)", "Asignación (Salmon)"))
  qc_long$medida <- factor(qc_long$medida, levels = c(M1, M2, M3))
  qc_long$etq    <- ifelse(qc_long$medida == M1,
                           format(round(qc_long$valor), big.mark = " ", trim = TRUE),
                           format(round(qc_long$valor, 1), nsmall = 1, trim = TRUE))

  ancho_dodge <- position_dodge(width = 0.8)
  p_qc <- ggplot(qc_long, aes(x = muestra_x, y = valor, fill = etapa)) +
    geom_col(position = ancho_dodge, width = 0.75, color = "white", linewidth = 0.3) +
    geom_text(aes(label = etq), position = ancho_dodge, angle = 90, hjust = -0.12,
              size = 2.9, color = "grey20") +
    facet_wrap(~medida, scales = "free_y", labeller = label_wrap_gen(width = 20)) +
    scale_fill_manual(values = c("Lecturas crudas" = "#9AA3AA",
                                 "Tras filtrado (fastp)" = "#009E73",
                                 "Asignación (Salmon)" = "#CC79A7"),
                      name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.28)),
                       labels = function(x) format(x, big.mark = " ", scientific = FALSE, trim = TRUE)) +
    labs(
      title    = "Control de calidad y cuantificación",
      subtitle = envolver("Profundidad y calidad de las lecturas antes y después del filtrado, y tasa de asignación al transcriptoma", 80),
      x = NULL, y = NULL,
      caption  = paste(NOTA_DISENO,
                       "fastp: recorte por ventana deslizante (Q20), longitud mínima 35 pb.",
                       "Salmon: pseudoalineamiento de las lecturas filtradas.", sep = "\n")
    ) +
    theme_poster(13) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1))

  guardar_ggplot(p_qc, "fig1_calidad_QC", w = 12, h = 6.2)
} else {
  cat("Aviso: no se encuentran los JSON de fastp/Salmon en results/; se omite la Fig. 1.\n")
}

# ------------------------------------------------------------------------------
# Figura 2. Análisis de Componentes Principales (PCA)
# ------------------------------------------------------------------------------
mat_log <- log2(norm + 1)
mat_var <- mat_log[apply(mat_log, 1, var) > 0, , drop = FALSE]
pca_res <- prcomp(t(mat_var), scale. = FALSE)
pct_var <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)

pca_df <- data.frame(PC1 = pca_res$x[, 1], PC2 = pca_res$x[, 2],
                     nombre = nombres_cortos, Grupo = grupo)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, fill = Grupo, label = nombre)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey75", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey75", linewidth = 0.45) +
  geom_point(shape = 21, size = 6.5, color = "white", stroke = 1.2) +
  geom_text_repel(size = 4.6, fontface = "bold", color = "grey15", seed = 1,
                  box.padding = 0.7, point.padding = 0.5, min.segment.length = 0,
                  segment.color = "grey60", show.legend = FALSE) +
  scale_fill_manual(values = COLORES_GRUPO, name = "Grupo") +
  scale_x_continuous(expand = expansion(mult = 0.30)) +
  scale_y_continuous(expand = expansion(mult = 0.30)) +
  guides(fill = guide_legend(override.aes = list(size = 5))) +
  labs(
    title    = "Análisis de componentes principales",
    subtitle = paste0("Las muestras se agrupan según su fenotipo\n(", n_genes,
                      " genes, log2 de los conteos normalizados + 1)"),
    x = paste0("PC1: ", pct_var[1], " % de la varianza"),
    y = paste0("PC2: ", pct_var[2], " % de la varianza"),
    caption = NOTA_DISENO
  ) +
  theme_poster(14)

guardar_ggplot(p_pca, "fig2_PCA", w = 7, h = 6.2)

# ------------------------------------------------------------------------------
# Figura 3. Volcano plot
# ------------------------------------------------------------------------------
res_plot <- res[!is.na(res$padj) & !is.na(res$log2FoldChange), ]
min_pos  <- min(res_plot$padj[res_plot$padj > 0], na.rm = TRUE)
res_plot$padj_safe   <- ifelse(res_plot$padj == 0, min_pos / 10, res_plot$padj)
res_plot$neg_log10_p <- -log10(res_plot$padj_safe)

max_x <- max(2.5, ceiling(max(abs(res_plot$log2FoldChange)) * 1.15))
max_y <- max(3.5, ceiling(max(res_plot$neg_log10_p) * 1.12))

n_sube <- sum(res_plot$Estado == ETQ_SUBE)
n_baja <- sum(res_plot$Estado == ETQ_BAJA)
n_ns   <- sum(res_plot$Estado == ETQ_NS)
etq_leyenda <- setNames(
  c(paste0("Mayor expresión\nen ", GRUPO_OBESO, " (n = ", n_sube, ")"),
    paste0("Menor expresión\nen ", GRUPO_OBESO, " (n = ", n_baja, ")"),
    paste0("No significativo\n(n = ", n_ns, ")")),
  c(ETQ_SUBE, ETQ_BAJA, ETQ_NS)
)
colores_volcano <- setNames(c(COL_SUBE, COL_BAJA, COL_NS), c(ETQ_SUBE, ETQ_BAJA, ETQ_NS))

# Los no significativos debajo para que no tapen a los DEGs
res_plot <- res_plot[order(res_plot$Estado != ETQ_NS), ]

p_vol <- ggplot(res_plot, aes(x = log2FoldChange, y = neg_log10_p, color = Estado)) +
  annotate("rect", xmin = UMBRAL_FC, xmax = Inf, ymin = -log10(UMBRAL_P), ymax = Inf,
           fill = COL_SUBE, alpha = 0.05) +
  annotate("rect", xmin = -Inf, xmax = -UMBRAL_FC, ymin = -log10(UMBRAL_P), ymax = Inf,
           fill = COL_BAJA, alpha = 0.05) +
  geom_hline(yintercept = -log10(UMBRAL_P), linetype = "dashed", color = "grey45", linewidth = 0.5) +
  geom_vline(xintercept = c(-UMBRAL_FC, UMBRAL_FC), linetype = "dashed", color = "grey45", linewidth = 0.5) +
  geom_point(aes(size = Estado != ETQ_NS), alpha = 0.9) +
  scale_size_manual(values = c("FALSE" = 2.4, "TRUE" = 4.2), guide = "none") +
  scale_color_manual(values = colores_volcano, labels = etq_leyenda, name = NULL, drop = FALSE) +
  geom_text_repel(
    data = subset(res_plot, Estado != ETQ_NS), aes(label = Gene.Name),
    fontface = "bold.italic", size = 4.6, seed = 1,
    box.padding = 0.6, point.padding = 0.35, min.segment.length = 0,
    segment.color = "grey40", segment.size = 0.4, max.overlaps = Inf, show.legend = FALSE
  ) +
  annotate("text", x = max_x * 0.98, y = 0.15, hjust = 1, vjust = 0, size = 3.4,
           color = COL_SUBE, fontface = "italic", label = paste0("Mayor expresión en ", GRUPO_OBESO)) +
  annotate("text", x = -max_x * 0.98, y = 0.15, hjust = 0, vjust = 0, size = 3.4,
           color = COL_BAJA, fontface = "italic", label = paste0("Mayor expresión en ", GRUPO_NORMO)) +
  scale_x_continuous(limits = c(-max_x, max_x), breaks = seq(-max_x, max_x, by = 1)) +
  scale_y_continuous(limits = c(0, max_y), expand = expansion(mult = c(0, 0.02))) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 4))) +
  labs(
    title    = "Expresión diferencial",
    subtitle = paste0(GRUPO_OBESO, " frente a ", GRUPO_NORMO, "\nDESeq2 (prueba de Wald), ",
                      nrow(res_plot), " genes analizados"),
    x = expression(bold(log[2] ~ "(fold change)")),
    y = expression(bold(-log[10] ~ "(p-valor ajustado)")),
    caption = paste0(envolver(paste0("Líneas discontinuas: ", TXT_UMBRALES, "."), 75),
                     "\n", NOTA_DISENO)
  ) +
  theme_poster(14) +
  theme(legend.position = "right", legend.justification = "top",
        legend.text = element_text(size = rel(0.85), lineheight = 1.05),
        legend.key.spacing.y = unit(8, "pt"))

guardar_ggplot(p_vol, "fig3_volcano", w = 10, h = 7)

# ------------------------------------------------------------------------------
# Figura 4. Heatmap de los DEGs (Z-score por gen)
# ------------------------------------------------------------------------------
if (nrow(sig) >= 2) {
  mat_deg <- log2(norm[sig$Gene.Name, , drop = FALSE] + 1)
  mat_z   <- t(scale(t(mat_deg)))
  lim_z   <- ceiling(max(abs(mat_z), na.rm = TRUE) * 10) / 10
  breaks_z <- seq(-lim_z, lim_z, length.out = 101)

  anotacion <- data.frame(Grupo = grupo, row.names = nombres_cortos)
  etiquetas_filas <- as.expression(lapply(rownames(mat_z), function(x) bquote(italic(.(x)))))

  hm <- pheatmap(
    mat_z,
    scale             = "none",
    breaks            = breaks_z,
    color             = colorRampPalette(c(COL_BAJA, "white", COL_SUBE))(100),
    legend_breaks     = c(-floor(lim_z), 0, floor(lim_z)),
    legend_labels     = c(-floor(lim_z), 0, floor(lim_z)),
    annotation_col    = anotacion,
    annotation_colors = list(Grupo = COLORES_GRUPO),
    annotation_names_col = FALSE,
    labels_row        = etiquetas_filas,
    border_color      = "white",
    cluster_cols      = TRUE,
    cluster_rows      = nrow(sig) > 2,
    treeheight_col    = 30,
    treeheight_row    = 25,
    fontsize          = 12,
    fontsize_row      = 13,
    fontsize_col      = 12,
    angle_col         = 0,
    cellwidth         = 52,
    cellheight        = 32,
    silent            = TRUE
  )

  # Título, subtítulo y nota al pie al estilo de las demás figuras. El tamaño del
  # lienzo se calcula a partir de la propia figura: PNG y PDF nunca salen recortados.
  cuerpo <- hm$gtable
  pdf(NULL)
  ancho_cuerpo <- convertWidth(sum(cuerpo$widths), "in", valueOnly = TRUE)
  alto_cuerpo  <- convertHeight(sum(cuerpo$heights), "in", valueOnly = TRUE)
  invisible(dev.off())

  margen   <- 0.3
  ancho_hm <- max(ancho_cuerpo + 2 * margen, 7.5)
  altos    <- c(0.45, 0.55, alto_cuerpo + 0.1, 0.85)   # título, subtítulo, heatmap, nota
  alto_hm  <- sum(altos) + 0.2

  texto_izq <- function(txt, tam, col = "grey5", cara = "plain") {
    textGrob(txt, x = unit(margen, "in"), y = unit(0.5, "npc"), hjust = 0,
             gp = gpar(fontsize = tam, col = col, fontface = cara, lineheight = 1.1))
  }
  titulo <- texto_izq("Expresión de los genes diferenciales", 18, cara = "bold")
  subt   <- texto_izq(paste0(nrow(sig), " DEGs · Z-score por gen de log2(conteos normalizados + 1)\n",
                             "Rojo: por encima de la media del gen; azul: por debajo"),
                      11.5, col = "grey30")
  nota   <- texto_izq(paste0("DEGs: ", TXT_UMBRALES, ".\n",
                             "Agrupamiento jerárquico: distancia euclídea, enlace completo.\n", NOTA_DISENO),
                      9, col = "grey40")

  dibujar_heatmap <- function() {
    grid.newpage()
    grid.rect(gp = gpar(fill = "white", col = NA))
    pushViewport(viewport(y = unit(0.1, "in"), height = unit(sum(altos), "in"), just = "bottom",
                          layout = grid.layout(4, 1, heights = unit(altos, "in"))))
    pushViewport(viewport(layout.pos.row = 1)); grid.draw(titulo); popViewport()
    pushViewport(viewport(layout.pos.row = 2)); grid.draw(subt);   popViewport()
    pushViewport(viewport(layout.pos.row = 3))
    pushViewport(viewport(x = unit(margen, "in"), width = unit(ancho_cuerpo, "in"), just = "left"))
    grid.draw(cuerpo); popViewport(2)
    pushViewport(viewport(layout.pos.row = 4)); grid.draw(nota);   popViewport()
    popViewport()
  }

  png("Figuras/fig4_heatmap.png", width = ancho_hm, height = alto_hm, units = "in", res = 300)
  dibujar_heatmap(); invisible(dev.off())
  cairo_pdf("Figuras/fig4_heatmap.pdf", width = ancho_hm, height = alto_hm)
  dibujar_heatmap(); invisible(dev.off())
} else {
  cat("Aviso: menos de 2 DEGs; se omite el heatmap.\n")
}

# ------------------------------------------------------------------------------
# Figura 5. Expresión por individuo en cada DEG + tabla para el póster
# ------------------------------------------------------------------------------
if (nrow(sig) >= 1) {
  etiqueta_gen <- setNames(
    paste0(sig$Gene.Name, "\nlog2FC = ", sprintf("%+.2f", sig$log2FoldChange),
           " · padj = ", formato_p(sig$padj)),
    sig$Gene.Name
  )

  datos_barras <- data.frame(
    gen_label = factor(rep(etiqueta_gen[sig$Gene.Name], times = ncol(norm)), levels = etiqueta_gen),
    persona   = factor(rep(nombres_cortos, each = nrow(sig)), levels = nombres_cortos),
    grupo     = rep(grupo, each = nrow(sig)),
    conteos   = as.vector(norm[sig$Gene.Name, , drop = FALSE])
  )

  n_cols  <- min(3, nrow(sig))
  n_rows  <- ceiling(nrow(sig) / n_cols)
  ancho_bar <- max(7.5, n_cols * 3.8)
  alto_bar  <- 2.2 + n_rows * 3.1

  p_bar <- ggplot(datos_barras, aes(x = persona, y = conteos, fill = grupo)) +
    geom_col(width = 0.7, color = "white", linewidth = 0.3) +
    geom_text(aes(label = round(conteos, 0)), vjust = -0.45, size = 3.5,
              fontface = "bold", color = "grey20") +
    facet_wrap(~gen_label, ncol = n_cols, scales = "free_y") +
    scale_fill_manual(values = COLORES_GRUPO, name = "Grupo") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(
      title    = "Expresión de los DEGs por individuo",
      subtitle = "Conteos normalizados por DESeq2 (factores de tamaño)",
      x = NULL, y = "Conteos normalizados",
      caption  = paste0("log2FC > 0: mayor expresión en ", GRUPO_OBESO,
                        "; padj: p-valor ajustado por Benjamini-Hochberg.\n", NOTA_DISENO)
    ) +
    theme_poster(13) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
          strip.text  = element_text(face = "bold", size = 10, lineheight = 1.05))

  guardar_ggplot(p_bar, "fig5_expresion_por_persona", w = ancho_bar, h = alto_bar)

  tabla_poster <- data.frame(
    Gen = sig$Gene.Name,
    round(norm[sig$Gene.Name, , drop = FALSE], 1),
    log2FoldChange = round(sig$log2FoldChange, 2),
    padj = signif(sig$padj, 3),
    check.names = FALSE
  )
  write.csv(tabla_poster, "Resultados/tabla_poster.csv", row.names = FALSE)
}

# ------------------------------------------------------------------------------
# Figura 6. Enriquecimiento funcional GO: Proceso Biológico
# ------------------------------------------------------------------------------
ejecutar_enriquecimiento <- TRUE

if (ejecutar_enriquecimiento && nrow(sig) >= 1) {
  if (requireNamespace("clusterProfiler", quietly = TRUE) &&
      requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
      requireNamespace("enrichplot", quietly = TRUE)) {

    suppressPackageStartupMessages({
      library(clusterProfiler)
      library(org.Hs.eg.db)
      library(enrichplot)
    })

    ego_panel <- enrichGO(
      gene = sig$Gene.Name, universe = rownames(norm),
      OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
      pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
      minGSSize = 2, maxGSSize = 500
    )
    if (!is.null(ego_panel) && nrow(as.data.frame(ego_panel)) > 0) {
      cat("=== ENRIQUECIMIENTO GO:BP (UNIVERSO = PANEL) ===\n")
      print(head(as.data.frame(ego_panel)[, c("Description", "GeneRatio", "p.adjust")], 10))
    }

    ego_genoma <- enrichGO(
      gene = sig$Gene.Name,
      OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
      pAdjustMethod = "BH", pvalueCutoff = 0.05
    )
    if (!is.null(ego_genoma) && nrow(as.data.frame(ego_genoma)) > 0) {
      cat("=== ENRIQUECIMIENTO GO:BP (UNIVERSO = GENOMA COMPLETO) ===\n")
      print(head(as.data.frame(ego_genoma)[, c("Description", "GeneRatio", "p.adjust")], 10))
      write.csv(as.data.frame(ego_genoma), "Resultados/enriquecimiento_GO_BP.csv", row.names = FALSE)

      envolver_texto <- function(x) {
        x <- paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
        sapply(strwrap(x, width = 40, simplify = FALSE), paste, collapse = "\n")
      }
      escala_p <- list(
        scale_color_gradient(low = COL_SUBE, high = COL_BAJA, name = "p ajustado",
                             guide = guide_colorbar(reverse = TRUE)),
        scale_fill_gradient(low = COL_SUBE, high = COL_BAJA, name = "p ajustado",
                            guide = guide_colorbar(reverse = TRUE))
      )

      p_go <- suppressMessages(
        dotplot(ego_genoma, showCategory = 8) +
          scale_y_discrete(labels = envolver_texto) +
          escala_p +
          scale_size_continuous(name = "N.º de genes", range = c(4, 9)) +
          labs(
            title    = "Enriquecimiento funcional (GO: Proceso Biológico)",
            subtitle = paste0("Análisis de sobrerrepresentación de los ", nrow(sig),
                              " DEGs frente al genoma humano"),
            x = "Proporción de genes (GeneRatio)", y = NULL,
            caption  = "clusterProfiler::enrichGO; p ajustado por Benjamini-Hochberg (< 0,05). Se muestran los 8 términos más significativos."
          ) +
          theme_poster(13) +
          theme(legend.position = "right",
                axis.text.y = element_text(size = rel(0.85), lineheight = 0.95))
      )

      guardar_ggplot(p_go, "fig6_enriquecimiento_GO", w = 10, h = 6.4)
    }
  } else {
    cat("Aviso: instala bioconductor-clusterprofiler, bioconductor-org.hs.eg.db y",
        "bioconductor-enrichplot con conda para generar la Fig. 6.\n")
  }
}

cat("\nTerminado. Figuras (PNG + PDF) en Figuras/ y tablas en Resultados/\n")
