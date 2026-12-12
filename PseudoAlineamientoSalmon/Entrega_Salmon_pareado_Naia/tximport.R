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
txi <- tximport(archivos, type = "red", tx2gene = tx2gene)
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
