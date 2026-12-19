# Análisis de expresión diferencial mediante RNA-seq

**Actividad 2 · Grupo 27 · Máster en Bioinformática (UNIR)**

## Qué archivos corresponden al póster

- **Cuantificación principal.** La ejecución de referencia es [Salmon en modo pareado](Datos_y_pruebas/PseudoAlineamientoSalmon/Entrega_Salmon_pareado_Naia). Para seguir la agrupación de transcritos a genes, consulta el [tximport.R de esa entrega](Datos_y_pruebas/PseudoAlineamientoSalmon/Entrega_Salmon_pareado_Naia/tximport.R).
- **Contraste con DESeq2.** Empieza con [conteos_crudos.csv](Datos_y_pruebas/Paso4_Analisis_de_expresion_diferencial%2BVolcano%2BHeatmap/Archivos_entrada_Naia/conteos_crudos.csv) y [Design.csv](Datos_y_pruebas/Paso4_Analisis_de_expresion_diferencial%2BVolcano%2BHeatmap/Archivos_entrada_Naia/Design.csv). Los resultados del contraste están en [Resultados_DESeq2_completos.csv](Datos_y_pruebas/Paso4_Analisis_de_expresion_diferencial%2BVolcano%2BHeatmap/Resultados_DESeq2_completos.csv) y [Genes_significativos.csv](Datos_y_pruebas/Paso4_Analisis_de_expresion_diferencial%2BVolcano%2BHeatmap/Genes_significativos.csv). Para la tabla por muestra del póster, usa [Counts_normalizados_DESeq2.csv](Datos_y_pruebas/Paso4_Analisis_de_expresion_diferencial%2BVolcano%2BHeatmap/Counts_normalizados_DESeq2.csv).
- **Pruebas y análisis complementarios.** La otra entrega de Salmon y las carpetas `Quantification*` conservan ejecuciones adicionales. Bowtie2 corresponde a la comparación descriptiva y [DElite–Lancaster](Datos_y_pruebas/DElite) usa su propia matriz `counts_genes.csv`. El PDF de enriquecimiento GO es [Anexo1_GO.pdf](Fuentes_y_Documentos/Anexo1_GO.pdf).

Se compararon los perfiles de expresión de 37 genes relacionados con la obesidad en cinco muestras simuladas. El contraste principal fue **Obeso 2 frente a Obeso 1**. Un log₂FC positivo indica mayor expresión en Obeso 2.

| Grupo | Muestras |
| --- | --- |
| Obeso 1 | Abraham Simpson y Homer Simpson |
| Obeso 2 | Marge Simpson, Patty Bouvier y Selma Bouvier |

## Resultados principales

| Gen | log₂FC | p ajustado | Expresión en Obeso 2 |
| --- | ---: | ---: | --- |
| *MC4R* | +3,58 | 0,0234 | Mayor |
| *LEPR* | −1,89 | 0,000167 | Menor |

Con el umbral de p ajustado < 0,05, dos genes resultaron significativos. La comparación es exploratoria porque solo incluye cinco muestras y, en el diseño simulado, el sexo coincide con el grupo.

## Archivos del proyecto

| Etapa | Dónde empezar |
| --- | --- |
| Calidad y preparación | [Informe MultiQC](Datos_y_pruebas/Calidad_y_filtrado/MultiQC/multiqc_report.html) y [FASTQ pareados](Datos_y_pruebas/Calidad_y_filtrado/Fastqs_pareados). |
| Cuantificación principal | [Ejecución pareada de Salmon](Datos_y_pruebas/PseudoAlineamientoSalmon/Entrega_Salmon_pareado_Naia) y [agrupación de transcritos con tximport](Datos_y_pruebas/PseudoAlineamientoSalmon/Entrega_Salmon_pareado_Naia/tximport.R). |
| Expresión diferencial | [Entradas y resultados de DESeq2](Datos_y_pruebas/Paso4_Analisis_de_expresion_diferencial+Volcano+Heatmap). |
| Figuras | [Volcano plot, heatmap y gráficos complementarios](Datos_y_pruebas/Paso4_Analisis_de_expresion_diferencial+Volcano+Heatmap/Plots). |
| Alineamiento alternativo | [Bowtie2 y matriz de recuentos](Datos_y_pruebas/AlineamientoBowtie2/Quantification_Bowtie2). |
| Análisis exploratorio | [DElite–Lancaster](Datos_y_pruebas/DElite). |

FastQC y MultiQC se usaron para revisar la calidad. Tras sincronizar R1 y R2, se cuantificó por transcrito con Salmon en modo pareado y se agruparon los recuentos por gen con tximport. El Paso 4 utilizó como entrada el CSV de recuentos y el archivo de diseño.

Los cambios estimados con Salmon y Bowtie2 mostraron una correlación de Pearson de 0,94. La comparación fue descriptiva. Salmon cuantificó fragmentos pareados y Bowtie2 procesó lecturas independientes. El análisis DElite–Lancaster se realizó con una matriz distinta.

## Reproducir el contraste principal

El [script de DESeq2](scripts/reproducir_deseq2.R) requiere R y el paquete Bioconductor **DESeq2**. Desde la raíz del repositorio, ejecutar el siguiente comando.

```sh
Rscript scripts/reproducir_deseq2.R
```

El script utiliza los recuentos crudos y el diseño del Paso 4. Genera en `reproduccion/` los resultados completos, la lista de genes significativos, los recuentos normalizados y la información de sesión. El filtro conserva genes con al menos 10 recuentos sumados. DESeq2 usa factores de tamaño `poscounts`, una prueba de Wald y el ajuste de Benjamini–Hochberg.

Los resultados publicados se mantienen en la carpeta del Paso 4. Los recuentos de la tabla por muestra del póster están en el archivo `Counts_normalizados_DESeq2.csv` de esa carpeta.

## Anexo 1 · Enriquecimiento funcional GO

El [Anexo 1 (PDF)](Fuentes_y_Documentos/Anexo1_GO.pdf) recoge el análisis exploratorio de Gene Ontology (GO) de los nueve genes seleccionados mediante DElite–Lancaster. Se muestran los resultados por proceso biológico, componente celular y función molecular. Entre los términos representados, ninguno alcanzó el umbral de significación de p ajustado ≤ 0,05.
