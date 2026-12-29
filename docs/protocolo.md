# Protocolo computacional

## Estado

| Paso | Estado |
|---|---|
| 1. Integridad y calidad de los FASTQ crudos | Hecho (2026-12-29) |
| Siguientes pasos | En espera: los FASTQ analizados son amplicones 16S, no RNA-seq |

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
