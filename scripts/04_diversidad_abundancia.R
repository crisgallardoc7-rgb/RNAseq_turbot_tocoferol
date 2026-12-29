#!/usr/bin/env Rscript
# Paso 3: diversidad, composición y abundancia diferencial (tocoferol frente a control).
# Uso: Rscript 04_diversidad_abundancia.R CARPETA_RESULTADOS
# Unidad de análisis: el pez (n = 5 por dieta). La corrida de secuenciación entra como bloque.
suppressMessages({library(vegan); library(permute)})
sal <- commandArgs(TRUE)[1]; set.seed(100)
x <- read.csv(file.path(sal, "03_tabla_ASV.csv"), check.names = FALSE)
muestras <- c(paste0("C_TOC", 1:5), paste0("TOC", 1:5))
meta <- data.frame(muestra = muestras, dieta = factor(rep(c("Control", "Tocoferol"), each = 5)),
  corrida = factor(c("387","387","391","387","391","391","387","387","391","387")))
asv <- t(as.matrix(x[, muestras])); colnames(asv) <- x$ASV
gen <- ifelse(is.na(x$Genus), paste0(ifelse(is.na(x$Family), ifelse(is.na(x$Order), x$Phylum, x$Order), x$Family), " (sin género)"), x$Genus)
G <- t(rowsum(t(asv), gen)); rel <- 100 * G / rowSums(G)
write.csv(data.frame(genero = colnames(rel), t(rel), check.names = FALSE)[order(-colMeans(rel)), ],
          file.path(sal, "04_generos_porcentaje.csv"), row.names = FALSE)
cat("Géneros principales (%):\n"); print(round(rel[, order(-colMeans(rel))[1:12]], 1))

prof <- min(rowSums(asv)); rar <- rrarefy(asv, prof)
alfa <- data.frame(meta, ASV_observadas = specnumber(rar), Shannon = diversity(rar), Simpson = diversity(rar, "simpson"))
write.csv(alfa, file.path(sal, "04_diversidad_alfa.csv"), row.names = FALSE)
cat("\nProfundidad de rarefacción:", prof, "\n"); print(alfa, row.names = FALSE)
pruebas <- do.call(rbind, lapply(c("ASV_observadas", "Shannon", "Simpson"), function(v) {
  w <- suppressWarnings(wilcox.test(alfa[[v]] ~ alfa$dieta))
  data.frame(prueba = paste("Wilcoxon", v), mediana_control = median(alfa[1:5, v]), mediana_tocoferol = median(alfa[6:10, v]), estadistico = w$statistic, R2 = NA, p = w$p.value) }))
clr <- function(m) { l <- log(m + 0.5); l - rowMeans(l) }
D <- list(Bray_Curtis = vegdist(asv / rowSums(asv)), Aitchison = dist(clr(asv[, colSums(asv > 0) >= 2])))
perm <- how(blocks = meta$corrida, nperm = 9999, complete = TRUE, maxperm = 99999)
for (d in names(D)) {
  a <- adonis2(D[[d]] ~ corrida + dieta, meta, permutations = perm, by = "margin")
  cat(d, ": permutaciones dentro de corrida:", nrow(allPerms(10, perm)), "\n")
  b <- permutest(betadisper(D[[d]], meta$dieta), permutations = 9999)
  pruebas <- rbind(pruebas,
    data.frame(prueba = paste("PERMANOVA dieta,", d), mediana_control = NA, mediana_tocoferol = NA, estadistico = a["dieta", "F"], R2 = a["dieta", "R2"], p = a["dieta", "Pr(>F)"]),
    data.frame(prueba = paste("Dispersión por dieta,", d), mediana_control = NA, mediana_tocoferol = NA, estadistico = b$tab[1, "F"], R2 = NA, p = b$tab[1, "Pr(>F)"]))
}
rownames(pruebas) <- NULL; write.csv(pruebas, file.path(sal, "04_pruebas_globales.csv"), row.names = FALSE)
cat("\n"); print(pruebas)
pc <- cmdscale(D$Bray_Curtis, k = 2, eig = TRUE)
write.csv(data.frame(meta, PCo1 = pc$points[, 1], PCo2 = pc$points[, 2],
  var1 = 100 * pc$eig[1] / sum(pc$eig[pc$eig > 0]), var2 = 100 * pc$eig[2] / sum(pc$eig[pc$eig > 0])),
  file.path(sal, "04_pcoa_bray.csv"), row.names = FALSE)

# Abundancia diferencial por género y por ASV: presentes en >= 4 peces y >= 0,01 % de media.
# Principal: ANCOM-BC2 con la corrida como covariable. Contraste: Wilcoxon sobre CLR.
suppressMessages(library(ANCOMBC))
analizar <- function(M, nivel) {
  C <- clr(M); ok <- colSums(M > 0) >= 4 & colMeans(M / rowSums(M)) >= 1e-4
  w <- apply(C[, ok], 2, function(v) wilcox.test(v ~ meta$dieta, exact = TRUE)$p.value)
  md <- data.frame(meta[, c("dieta", "corrida")], row.names = meta$muestra)
  o <- ancombc2(as.data.frame(t(M[, ok])), taxa_are_rows = TRUE, meta_data = md, fix_formula = "corrida + dieta", p_adj_method = "BH",
                prv_cut = 0, lib_cut = 0, struc_zero = FALSE, pseudo_sens = TRUE, n_cl = 1, verbose = FALSE)$res
  r <- data.frame(nivel = nivel, taxon = o$taxon, control_pct = NA, tocoferol_pct = NA,
    lfc_ln = o$lfc_dietaTocoferol, ee = o$se_dietaTocoferol, p = o$p_dietaTocoferol, q_BH = o$q_dietaTocoferol,
    pasa_sensibilidad = o$passed_ss_dietaTocoferol, p_wilcoxon_clr = w[o$taxon])
  P <- 100 * M / rowSums(M)
  r$control_pct <- colMeans(P[1:5, r$taxon]); r$tocoferol_pct <- colMeans(P[6:10, r$taxon])
  r$q_wilcoxon <- p.adjust(r$p_wilcoxon_clr, "BH"); r[order(r$p), ]
}
da <- rbind(analizar(G, "género"), analizar(asv, "ASV"))
write.csv(da, file.path(sal, "04_abundancia_diferencial.csv"), row.names = FALSE)
for (n in unique(da$nivel)) { cat("\n", n, ": probados", sum(da$nivel == n), ", q < 0,05:", sum(da$q_BH[da$nivel == n] < 0.05, na.rm = TRUE), "\n")
  print(head(da[da$nivel == n, -1], 12), row.names = FALSE, digits = 3) }
for (p in c("vegan", "ANCOMBC")) cat(p, as.character(packageVersion(p)), "\n")
