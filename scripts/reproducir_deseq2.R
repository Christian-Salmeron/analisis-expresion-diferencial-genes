#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(DESeq2))

base <- file.path(
  "Datos_y_pruebas", "Paso4_Analisis_de_expresion_diferencial+Volcano+Heatmap",
  "Archivos_entrada_Naia"
)

counts <- as.matrix(read.csv(file.path(base, "conteos_crudos.csv"),
                             row.names = 1, check.names = FALSE))
metadata <- read.csv(file.path(base, "Design.csv"), stringsAsFactors = FALSE)
conditions <- c("Sobrepeso/Obeso1", "Sobrepeso/Obeso2")
metadata <- metadata[metadata$Condition %in% conditions, , drop = FALSE]

stopifnot(!anyDuplicated(metadata$Sample), !anyDuplicated(rownames(counts)),
          setequal(colnames(counts), metadata$Sample), all(is.finite(counts)),
          all(counts >= 0), all(counts == round(counts)))
rownames(metadata) <- metadata$Sample
metadata <- metadata[colnames(counts), , drop = FALSE]
metadata$Condition <- factor(metadata$Condition, levels = conditions)
storage.mode(counts) <- "integer"

dds <- DESeqDataSetFromMatrix(countData = counts, colData = metadata,
                              design = ~ Condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds, sfType = "poscounts", test = "Wald")
result <- as.data.frame(results(dds, contrast = c("Condition", rev(conditions)),
                                alpha = 0.05, pAdjustMethod = "BH"))
result <- data.frame(Gene = rownames(result), result, row.names = NULL)
result <- result[order(result$padj), , drop = FALSE]
significant <- subset(result, !is.na(padj) & padj < 0.05)

out <- "reproduccion"
dir.create(out, showWarnings = FALSE)
write.csv(result, file.path(out, "Resultados_DESeq2_completos.csv"),
          row.names = FALSE)
write.csv(significant, file.path(out, "Genes_significativos.csv"),
          row.names = FALSE)
write.csv(counts(dds, normalized = TRUE),
          file.path(out, "Counts_normalizados_DESeq2.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
