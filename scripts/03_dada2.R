#!/usr/bin/env Rscript
# Paso 2b: variantes de secuencia (ASV) con DADA2 y taxonomía con SILVA 138.2.
# Uso: Rscript 03_dada2.R CARPETA_SIN_CEBADORES CARPETA_SILVA CARPETA_TRABAJO CARPETA_RESULTADOS
suppressMessages(library(dada2))
a <- commandArgs(TRUE); entrada <- a[1]; silva <- a[2]; trabajo <- a[3]; salida <- a[4]
dir.create(trabajo, showWarnings = FALSE, recursive = TRUE); set.seed(100)
muestras <- c(paste0("C_TOC", 1:5), paste0("TOC", 1:5))
corrida <- c("387","387","391","387","391", "391","387","387","391","387")
f1 <- file.path(entrada, paste0(muestras, "_1.fastq.gz")); f2 <- file.path(entrada, paste0(muestras, "_2.fastq.gz"))
g1 <- file.path(trabajo, paste0(muestras, "_F.fastq.gz")); g2 <- file.path(trabajo, paste0(muestras, "_R.fastq.gz"))
filtro <- filterAndTrim(f1, g1, f2, g2, truncLen = c(260, 210), maxN = 0, maxEE = c(2, 2),
                        truncQ = 2, rm.phix = TRUE, multithread = 4)
# Las calidades vienen agrupadas en pocos valores: el modelo de error se ajusta para eso.
q <- unique(unlist(lapply(g1, function(f) {
  x <- ShortRead::yield(ShortRead::FastqSampler(f, 5000))
  unique(as.vector(as(Biostrings::quality(x), "matrix"))) })))
q <- sort(q[!is.na(q)]); cat("Valores de calidad:", q, "\n")
errfun <- if (length(q) <= 8) makeBinnedQualErrfun(q) else loessErrfun
# Cada corrida tiene su propio modelo de error.
tablas <- list(); seguimiento <- NULL
for (r in unique(corrida)) {
  i <- which(corrida == r)
  eF <- learnErrors(g1[i], nbases = 1e8, multithread = 4, errorEstimationFunction = errfun, randomize = TRUE)
  eR <- learnErrors(g2[i], nbases = 1e8, multithread = 4, errorEstimationFunction = errfun, randomize = TRUE)
  saveRDS(list(eF, eR), file.path(trabajo, paste0("errores_", r, ".rds")))
  dF <- dada(g1[i], err = eF, multithread = 4); dR <- dada(g2[i], err = eR, multithread = 4)
  m <- mergePairs(dF, g1[i], dR, g2[i], minOverlap = 20)
  names(m) <- muestras[i]; tablas[[r]] <- makeSequenceTable(m)
  seguimiento <- rbind(seguimiento, data.frame(muestra = muestras[i], corrida = r,
    entrada = filtro[i, 1], filtradas = filtro[i, 2],
    sin_ruido_F = sapply(dF, function(x) sum(getUniques(x))),
    sin_ruido_R = sapply(dR, function(x) sum(getUniques(x))),
    unidas = rowSums(tablas[[r]])))
}
st <- mergeSequenceTables(tables = tablas); saveRDS(st, file.path(trabajo, "st_bruta.rds"))
cat("Longitudes:\n"); print(tapply(colSums(st), nchar(colnames(st)), sum))
st <- st[, nchar(colnames(st)) %in% 390:435, drop = FALSE]
lg <- rowSums(st)
st <- removeBimeraDenovo(st, method = "consensus", multithread = 4)
seguimiento$longitud_ok <- lg[seguimiento$muestra]
seguimiento$sin_quimeras <- rowSums(st)[seguimiento$muestra]
saveRDS(st, file.path(trabajo, "st.rds"))
tax <- assignTaxonomy(st, file.path(silva, "silva_nr99_v138.2_toGenus_trainset.fa.gz"), multithread = 4, minBoot = 50)
tax <- addSpecies(tax, file.path(silva, "silva_v138.2_assignSpecies.fa.gz"))
saveRDS(tax, file.path(trabajo, "tax.rds"))
quitar <- is.na(tax[, "Phylum"]) | tax[, "Kingdom"] %in% "Eukaryota" |
  tax[, "Order"] %in% "Chloroplast" | tax[, "Family"] %in% "Mitochondria"
seguimiento$bacterias <- rowSums(st[, !quitar, drop = FALSE])[seguimiento$muestra]
st <- st[muestras, !quitar]; tax <- tax[!quitar, ]
o <- order(-colSums(st)); st <- st[, o]; tax <- tax[o, ]
id <- sprintf("ASV%04d", seq_len(ncol(st)))
write.csv(data.frame(ASV = id, tax, t(st), secuencia = colnames(st), row.names = NULL, check.names = FALSE),
          file.path(salida, "03_tabla_ASV.csv"), row.names = FALSE)
seguimiento <- seguimiento[match(muestras, seguimiento$muestra), ]
write.csv(seguimiento, file.path(salida, "03_seguimiento_lecturas.csv"), row.names = FALSE)
print(seguimiento, row.names = FALSE); cat("ASV:", ncol(st), "\n"); print(packageVersion("dada2")); print(R.version.string)
