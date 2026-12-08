Proyecto grupal de bioinformática para el análisis de expresión diferencial de genes relacionados con la obesidad mediante RNA-seq

ACTIVIDAD 2 - RNA-seq
Grupo 27: Obeso1 frente a Obeso2
Fecha: 08/12/2026
Estado: Resultados provisionales

Fases y estado de cada fase:
1. Control de calidad y filtrado: Realizado
2. Pseudoalineamiento: Realizado
3. Cuantificación y normalización: Pendiente de completar o validar
4. Expresión diferencial: Pendiente
5. Enriquecimiento funcional: Pendiente
6. Póster científico: Pendiente

-----
Información:

1. SOFTWARE Y ENTORNO

Software: Salmon 2.12.0
Sistema operativo: Ubuntu
Entorno Conda: actividad2
Numero de hilos: 4

Activacion del entorno:
conda activate actividad2

Comprobacion de la version:
salmon --version

2. FICHEROS DE ENTRADA

Referencia.fasta: transcriptoma de referencia.
Transcrito_a_Gen.tsv: correspondencia entre transcritos y genes.
Design.csv: diseno experimental.
muestras.txt: muestras correspondientes al grupo 27.

Se utilizaron los FASTQ paired-end sincronizados
por el companero encargado del control de calidad,
ubicados en Fastqs_pareados.

3. MUESTRAS ANALIZADAS

Obeso1:
AbrahamSimpson
HomerSimpson

Obeso2:
MargeSimpson
PattyBouvier
SelmaBouvier

4. INDEXACION DEL TRANSCRIPTOMA

Comando utilizado:

salmon index \
    -t mubio03_act2/TallerGrupal_Ficheros/Referencia.fasta \
    -i Reference/salmon_index \
    -p 4

Resultados:
Transcritos originales: 706
Transcritos indexados: 679
Transcritos duplicados colapsados: 27
Genes diferentes: 37
Longitud del k-mer: 31

Se comprobo mediante duplicate_clusters.tsv y
Transcrito_a_Gen.tsv que los transcritos duplicados
colapsados pertenecian al mismo gen que el transcrito
conservado.

5. PSEUDOALINEAMIENTO Y CUANTIFICACION

Se utilizo Salmon en modo sketch, con deteccion
automatica del tipo de biblioteca y cuatro hilos.

Comando utilizado:

for i in $(cat muestras.txt); do
    echo "Procesando muestra: $i"
    salmon quant \
        -i Reference/salmon_index \
        -l A \
        -1 "Archivos_Grupo27/Calidad y filtrado/Fastqs_pareados/${i}_R1.fastq.gz" \
        -2 "Archivos_Grupo27/Calidad y filtrado/Fastqs_pareados/${i}_R2.fastq.gz" \
        -p 4 \
        --sketch \
        -g mubio03_act2/TallerGrupal_Ficheros/Transcrito_a_Gen.tsv \
        -o "Quantification/$i" || break
done

6. FICHEROS DE SALIDA

quant.sf:
Cuantificacion de la expresion por transcrito.

quant.genes.sf:
Cuantificacion agrupada por gen.

aux_info/meta_info.json:
Estadisticas de procesamiento y mapeo.

cmd_info.json:
Parametros de ejecucion.

lib_format_counts.json:
Informacion sobre el tipo de biblioteca.

logs/salmon_quant.log:
Registro de ejecucion.

7. VALIDACION DE RESULTADOS

Se realizaron las siguientes comprobaciones:

- 679 transcritos cuantificados por muestra.
- 37 genes cuantificados por muestra.
- Suma de TPM aproximadamente igual a 1000000.
- Conservacion del numero de fragmentos cuantificados.
- Correspondencia entre fragmentos mapeados y cuantificados.
- Convergencia del algoritmo en las cinco muestras.
- Tipo de biblioteca ISF en todas las muestras.
- Validacion individual de la agrupacion por gen.
- 185 comparaciones realizadas (37 genes x 5 muestras).
- Diferencias individuales maximas de 0.001 fragmentos,
  compatibles con el redondeo de los resultados.

8. RESULTADOS DEL PSEUDOALINEAMIENTO

Fragmentos procesados: 6296
Fragmentos mapeados: 5177
Porcentaje global de mapeo: 82.23 %
Porcentaje minimo por muestra: 79.06 %
Porcentaje maximo por muestra: 84.18 %

Los resultados individuales se encuentran en
Resultados_Salmon.tsv.

9. CONTINUACION DEL ANALISIS

Se proporcionan los ficheros quant.sf y
Transcrito_a_Gen.tsv para realizar la importacion
y agrupacion por gen mediante tximport en R.

El analisis de expresion diferencial debe realizarse
a nivel de gen, no de transcrito.

Los TPM no deben utilizarse directamente como
conteos de entrada de DESeq2.

La normalizacion y el analisis de expresion
diferencial no se han realizado en esta fase.

10. LIMITACIONES

El grupo Obeso1 contiene dos muestras masculinas
y el grupo Obeso2 tres muestras femeninas.

La condicion experimental esta confundida con
el sexo, por lo que no pueden separarse sus efectos
en el analisis de expresion diferencial.

El numero de muestras y la profundidad de
secuenciacion son reducidos.

Los resultados son provisionales hasta confirmar
los FASTQ definitivos del control de calidad.





