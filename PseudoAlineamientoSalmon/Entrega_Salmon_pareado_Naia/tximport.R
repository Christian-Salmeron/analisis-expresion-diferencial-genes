####Cuantifivcacion y normalizacion 
library(tximport)
library(DESeq2)

### mirar el archivo y esas cosas 
homer <- read.delim("Quantification/HomerSimpson/quant.sf")
head(homer)


nrow(homer)
sum(homer$NumReads)
sum(homer$NumReads > 0)


## lista trascrito 
tx2gene <- read.delim("Transcrito_a_Gen.tsv", header = FALSE)
head(tx2gene)


##.....Juntar los transcritos en genes con tximport
library(tximport)
muestras <- readLines("muestras.txt")
archivos <- file.path("Quantification", muestras, "quant.sf")
names(archivos) <- muestras
txi <- tximport(archivos, type = "salmon", tx2gene = tx2gene)
dim(txi$counts)


##.......normalizar con DESeq2.

#Prepara el diseño, que dice quién es Obeso1 y quién Obeso2:
library(DESeq2)
diseno <- read.csv("Design.csv", row.names = 1)
diseno <- diseno[muestras, ]
diseno$Grupo <- factor(sub("Sobrepeso/", "", diseno$Condition))
diseno

##c) Calcula la normalización:

dds <- DESeqDataSetFromTximport(txi, colData = diseno, design = ~ Grupo)
colSums(counts(dds))##lecturas ed cvada persona 
dds <- estimateSizeFactors(dds)
round(colMeans(normalizationFactors(dds)), 3)##el factor
# Gráfico normalización (antes / después)
norm <- counts(dds, normalized = TRUE)
nombres <- c("Abraham", "Homer", "Marge", "Patty", "Selma")
par(mfrow = c(1, 2))
boxplot(log2(counts(dds) + 1), main = "Antes", names = nombres, cex.axis = 0.7)
boxplot(log2(norm + 1), main = "Después", names = nombres, cex.axis = 0.7)

# Gráfico % lecturas asignadas por Salmon
salmon <- read.delim("Resultados_Salmon.tsv")
par(mfrow = c(1, 1))
barplot(salmon$Porcentaje_mapeo, names.arg = nombres, ylim = c(0, 100), cex.names = 0.8)

# Guardar conteos normalizados
write.csv(round(norm, 1), "conteos_normalizados.csv")


nombres <- c("Abraham", "Homer", "Marge", "Patty", "Selma")
colores <- c("steelblue", "steelblue", "orange", "orange", "orange")

# Gráfico 1: % de lecturas asignadas por Salmon
png("grafica_mapeo.png", width = 1600, height = 1000, res = 200)
barplot(salmon$Porcentaje_mapeo,
        names = nombres,
        col = colores,
        ylim = c(0, 100),
        main = "Lecturas asignadas por Salmon",
        ylab = "% lecturas asignadas")
legend("bottomright", legend = c("Obeso1", "Obeso2"), fill = c("steelblue", "orange"))
dev.off()

# Gráfico 2: antes y después de normalizar
png("grafica_antes_despues.png", width = 2000, height = 1000, res = 200)
par(mfrow = c(1, 2))
boxplot(log2(counts(dds) + 1), col = colores, main = "Antes de normalizar",
        ylab = "log2(conteos + 1)", names = nombres, cex.axis = 0.8)
boxplot(log2(norm + 1), col = colores, main = "Después (DESeq2)",
        ylab = "log2(conteos + 1)", names = nombres, cex.axis = 0.8)
dev.off()



##comparacion de Bowtie2 con Salmon


bowtie <- read.delim(file.choose(), row.names = 1)
dim(bowtie)    # tiene que salir 37 5
head(bowtie)

dds_b <- DESeqDataSetFromMatrix(as.matrix(bowtie), colData = diseno, design = ~ Grupo)
colSums(counts(dds_b))
dds_b <- estimateSizeFactors(dds_b)
sizeFactors(dds_b)


# 12. ¿Cuánto cambia cada gen entre grupos con cada método?
norm_s <- counts(dds, normalized = TRUE)[rownames(bowtie), ]   # Salmon
norm_b <- counts(dds_b, normalized = TRUE)                      # Bowtie2

obeso1 <- c("AbrahamSimpson", "HomerSimpson")
obeso2 <- c("MargeSimpson", "PattyBouvier", "SelmaBouvier")

cambio_s <- log2((rowMeans(norm_s[, obeso2]) + 1) / (rowMeans(norm_s[, obeso1]) + 1))
cambio_b <- log2((rowMeans(norm_b[, obeso2]) + 1) / (rowMeans(norm_b[, obeso1]) + 1))

# Tabla con los 10 genes que más cambian
tabla <- data.frame(Salmon = round(cambio_s, 2), Bowtie2 = round(cambio_b, 2))
tabla[order(-abs(tabla$Salmon)), ][1:10, ]

# ¿Se parecen? (número de 0 a 1)
cor(cambio_s, cambio_b)

# Gráfico
cambian <- abs(cambio_s) > 0.5 | abs(cambio_b) > 0.5   # genes que cambian
r <- round(cor(cambio_s, cambio_b), 2)

png("comparacion_cambios.png", width = 1600, height = 1400, res = 200)
plot(cambio_s, cambio_b, pch = 19,
     col = ifelse(cambian, "firebrick", "grey"),
     xlab = "Cambio con Salmon (log2 Obeso2/Obeso1)",
     ylab = "Cambio con Bowtie2 (log2 Obeso2/Obeso1)",
     main = "Salmon vs Bowtie2",
     sub = paste("Correlación =", r))
abline(h = 0, v = 0, lty = 2, col = "grey")
abline(0, 1, col = "steelblue")          # diagonal: mismo resultado en los dos
text(cambio_s[cambian], cambio_b[cambian], labels = names(cambio_s)[cambian],
     cex = 0.7, pos = 4)
dev.off()


