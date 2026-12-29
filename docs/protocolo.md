# Protocolo computacional

## Estado

| Paso | Estado |
|---|---|
| 1. Integridad y calidad de los FASTQ crudos | Hecho (2026-12-29) |
| 2. Variantes bacterianas (ASV) y taxonomía | Hecho (2026-12-29) |
| 3. Comparación entre dietas | Hecho (2026-12-29) |
| Transcriptoma del rodaballo | Pendiente de disponer de FASTQ de RNA-seq |

## Diseño

- Especie: rodaballo (*Scophthalmus maximus*).
- Grupos: dieta suplementada con tocoferol (150 µmol por gramo de pienso) y dieta control, 5 peces por grupo.
- Muestras: `TOC1` a `TOC5` (tocoferol) y `C_TOC1` a `C_TOC5` (control; asignación deducida del nombre, por confirmar).
- Un par de archivos por muestra. Tejido, tanques y significado de las 3 réplicas por pez: por confirmar.

Los FASTQ crudos no se guardan en este repositorio. La tabla de resultados incluye el MD5 de cada uno.

## Paso 1. Integridad y calidad

```
python scripts/01_calidad_fastq.py CARPETA_FASTQ resultados/01_calidad_fastq.csv
```

Requiere Python 3.8 o posterior, numpy y pandas. Por cada archivo se comprueba que el gzip se lee completo, que los registros están bien formados y que las lecturas 1 y 2 llevan los mismos nombres en el mismo orden. Se calculan el número y la longitud de las lecturas, GC, Q30, adaptadores, repetición de los primeros 50 pb, celda de secuenciación y porcentaje de lecturas con cebadores 16S V3-V4 en los primeros 40 pb:

- 341F, en la lectura 1: `CCTACGGGNGGCWGCAG`
- 805R, en la lectura 2: `GACTACHVGGGTATCTAATCC`

### Resultados

Tabla completa: [`resultados/01_calidad_fastq.csv`](../resultados/01_calidad_fastq.csv).

- Los 20 archivos están íntegros, sin registros malformados, y los 10 pares coinciden.
- Hay 3 504 943 pares en total, entre 189 164 (`TOC4`) y 447 559 (`C_TOC1`) por muestra, de 2 × 301 pb.
- Entre el 96,2 % y el 98,0 % de las bases tiene calidad Q30 o superior.
- **Entre el 92,0 % y el 96,7 % de las lecturas contiene el cebador 16S V3-V4 esperado.** En `C_TOC1`, por ejemplo, las secuencias iniciales más frecuentes son el cebador 341F seguido de secuencia de 16S bacteriano.
- Hay dos corridas: 387 (`C_TOC1`, `C_TOC2`, `C_TOC4`, `TOC2`, `TOC3`, `TOC5`) y 391 (`C_TOC3`, `C_TOC5`, `TOC1`, `TOC4`). Están repartidas por igual entre las dietas (3 y 3, 2 y 2).

### Conclusión

Estos archivos son amplicones del gen 16S rRNA y describen la comunidad bacteriana de las muestras. No contienen el transcriptoma del rodaballo, así que no sirven para medir expresión génica (estrés oxidativo o metabolismo lipídico) ni para DESeq2 sobre genes del pez.

## Paso 2. Variantes bacterianas y taxonomía

```
bash scripts/02_cebadores.sh CARPETA_FASTQ CARPETA_SIN_CEBADORES
Rscript scripts/03_dada2.R CARPETA_SIN_CEBADORES CARPETA_SILVA CARPETA_TRABAJO resultados
```

- **Cebadores:** cutadapt quita 341F y 805R y descarta los pares que no tienen ambos.
- **Filtrado:** DADA2 1.38.0 (R 4.5.3), lecturas cortadas a 260 y 210 pb, máximo 2 errores esperados por lectura.
- **Modelo de error:** uno por corrida, ajustado a calidades agrupadas en pocos valores (`makeBinnedQualErrfun`).
- **Longitud y quimeras:** se conservan secuencias unidas de 390 a 435 pb y se quitan quimeras por consenso.
- **Taxonomía:** SILVA 138.2 en formato DADA2 ([doi:10.5281/zenodo.14169026](https://doi.org/10.5281/zenodo.14169026)), confianza mínima 50. La especie solo se asigna con coincidencia exacta.
- **Exclusiones:** cloroplastos, mitocondrias, eucariotas y secuencias sin filo.

Quedan 432 ASV y entre 162 607 y 422 812 lecturas por pez. Ver [`03_seguimiento_lecturas.csv`](../resultados/03_seguimiento_lecturas.csv) y [`03_tabla_ASV.csv`](../resultados/03_tabla_ASV.csv).

## Paso 3. Comparación entre dietas

```
Rscript scripts/04_diversidad_abundancia.R resultados
python scripts/05_figura.py resultados resultados/05_microbiota_dieta.png
```

La unidad de análisis es el pez (5 por dieta).

- **Diversidad alfa:** ASV observadas, Shannon y Simpson tras rarefacción a 162 607 lecturas; prueba de Wilcoxon.
- **Composición:** distancias de Bray-Curtis y de Aitchison; PERMANOVA de la dieta ajustada por corrida, con todas las permutaciones posibles dentro de cada corrida, y prueba de dispersión.
- **Abundancia diferencial:** ANCOM-BC2 2.14.0 con la corrida como covariable, en taxones presentes en al menos 4 peces y con 0,01 % de media o más. Contraste con Wilcoxon sobre CLR. Corrección de Benjamini-Hochberg.

### Resultados

![Microbiota por dieta](../resultados/05_microbiota_dieta.png)

*No se detectan diferencias entre dietas en la microbiota. (a) Géneros por pez; C, control; T, tocoferol. (b) Diversidad de Shannon; la línea es la mediana. (c) PCoA de Bray-Curtis. Cada punto es un pez, n = 5 por dieta.*

| Comparación | Resultado | p |
|---|---|---|
| ASV observadas (mediana) | 68 control, 76 tocoferol | 1,00 |
| Shannon (mediana) | 1,30 control, 1,06 tocoferol | 0,42 |
| Simpson (mediana) | 0,52 control, 0,32 tocoferol | 0,42 |
| PERMANOVA, Bray-Curtis | R² = 0,03 | 0,67 |
| PERMANOVA, Aitchison | R² = 0,13 | 0,15 |

- *Vibrio* domina en todos los peces, con entre el 76 % y el 98 % de las lecturas.
- Ningún género (44 probados) ni ASV (65 probadas) cambia de forma significativa tras corregir por comparaciones múltiples (q mínimo 0,18 en géneros y 0,56 en ASV).
- Las señales más fuertes, sin ser significativas, son menos *Pseudotenacibaculum* (0,84 % frente a 0,09 %; p = 0,009) y menos *Pseudophaeobacter* con tocoferol, y más *Lactobacillus* (0,03 % frente a 0,12 %; p = 0,009). Son hipótesis para comprobar, no resultados.
- `C_TOC1` y `TOC1` comparten un perfil distinto del resto: la variante `ASV0002` de *Vibrio* supone el 44 % y el 39 % de sus lecturas, frente a menos del 5 % en los demás peces. Conviene saber si comparten tanque, día o lote.

### Límites

- Con 5 peces por dieta solo se detectan con fiabilidad diferencias grandes. No detectar un cambio no demuestra que no exista.
- Falta confirmar cuántos tanques hubo por dieta. Si fue uno, el efecto de la dieta no se puede separar del efecto del tanque.
- No hay controles negativos de extracción ni de PCR entre los archivos, así que no se puede descartar contaminación en los taxones poco abundantes.
- La región V3-V4 no distingue bien entre especies de *Vibrio*, de modo que las especies asignadas son orientativas.
- Con 44 géneros, ANCOM-BC2 avisa de que estima peor el sesgo entre muestras (recomienda más de 50 taxones).
