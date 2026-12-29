#!/usr/bin/env python3
"""Paso 1: integridad, número de lecturas, pares y calidad de FASTQ pareados.

Uso: python scripts/01_calidad_fastq.py CARPETA_FASTQ SALIDA.csv [MUESTRA ...]
Espera archivos MUESTRA_1.fastq.gz y MUESTRA_2.fastq.gz (Phred+33).
Requiere numpy y pandas. No modifica los FASTQ.
"""
import collections, gzip, hashlib, os, re, sys
import numpy as np
import pandas as pd

TRUSEQ = b"AGATCGGAAGAGC"
NEXTERA = b"CTGTCTCTTATACACATCT"
# Cebadores del amplicón 16S V3-V4 (341F y 805R), escritos con sus bases degeneradas.
CEBADOR = {1: re.compile(rb"CCTACGGG[ACGT]GGC[AT]GCAG"),
           2: re.compile(rb"GACTAC[ACT][ACG]GGGTATCTAATCC")}
MUESTRAS = [f"C_TOC{i}" for i in range(1, 6)] + [f"TOC{i}" for i in range(1, 6)]
MAXL = 400


def analizar(ruta, lectura):
    """Devuelve (métricas, huella de los nombres de lectura en orden)."""
    longitudes, inicios = [], collections.Counter()
    q_suma, q_n = np.zeros(MAXL), np.zeros(MAXL)
    n = gc = n_bases = q30 = truseq = nextera = poli = malformadas = cebador = 0
    nombres, error, celdas = hashlib.md5(), "", set()
    try:
        with gzip.open(ruta, "rb") as f:
            while cab := f.readline():
                seq = f.readline().rstrip()
                sep = f.readline()
                cal = f.readline().rstrip()
                if cab[:1] != b"@" or sep[:1] != b"+" or len(seq) != len(cal):
                    malformadas += 1
                ident = cab.split()[0]
                if ident[-2:] in (b"/1", b"/2"):
                    ident = ident[:-2]
                nombres.update(ident + b"\n")
                n += 1
                celdas.add(b":".join(ident[1:].split(b":")[1:3]).decode())
                longitudes.append(len(seq))
                gc += seq.count(b"G") + seq.count(b"C")
                n_bases += seq.count(b"N")
                truseq += TRUSEQ in seq
                nextera += NEXTERA in seq
                poli += b"A" * 20 in seq or b"T" * 20 in seq
                cebador += CEBADOR[lectura].search(seq, 0, 40) is not None
                inicios[seq[:50]] += 1
                v = np.frombuffer(cal, np.uint8) - 33.0
                m = min(len(v), MAXL)
                q_suma[:m] += v[:m]
                q_n[:m] += 1
                q30 += (v >= 30).sum()
    except (OSError, EOFError) as e:
        error = f"{type(e).__name__}: {e}"
    if n == 0:
        return dict(lecturas=0, error=error or "vacío"), ""
    L = np.array(longitudes)
    total, lmax = L.sum(), min(L.max(), MAXL)
    q = q_suma / np.maximum(q_n, 1)
    with open(ruta, "rb") as f:
        md5 = hashlib.md5(f.read()).hexdigest()
    return dict(
        lecturas=n, long_min=L.min(), long_mediana=np.median(L), long_max=L.max(),
        gc_pct=100 * gc / total, n_pct=100 * n_bases / total, q30_pct=100 * q30 / total,
        q_media_inicio=q[:5].mean(), q_media_final=q[lmax - 5:lmax].mean(),
        truseq_pct=100 * truseq / n, nextera_pct=100 * nextera / n,
        poliA_T_pct=100 * poli / n, duplicadas_50pb_pct=100 * (1 - len(inicios) / n),
        secuencia_top_pct=100 * inicios.most_common(1)[0][1] / n,
        cebador_16S_pct=100 * cebador / n, corrida_celda=";".join(sorted(celdas)),
        malformadas=malformadas, md5=md5, error=error,
    ), nombres.hexdigest()


def main():
    carpeta, salida, *muestras = sys.argv[1:]
    filas = []
    for s in muestras or MUESTRAS:
        res = {r: analizar(os.path.join(carpeta, f"{s}_{r}.fastq.gz"), r) for r in (1, 2)}
        pares = res[1][1] == res[2][1] != ""
        for r in (1, 2):
            filas.append(dict(muestra=s, lectura=r, pares_coinciden=pares, **res[r][0]))
    t = pd.DataFrame(filas).round(3)
    t.to_csv(salida, index=False)
    print(t.to_string())


if __name__ == "__main__":
    main()
