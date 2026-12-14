#!/usr/bin/env Rscript
# Haplotypes d'un amplicon avec DADA2.
# Usage : dada2_amplicon.R NOM_AMPLICON      (ex. HeOME_A)
library(dada2)

amplicon <- commandArgs(trailingOnly = TRUE)[1]
dossier <- file.path("trimmed", amplicon)
sortie <- file.path("results/dada2", amplicon)
dir.create(file.path(sortie, "filtered"), recursive = TRUE, showWarnings = FALSE)
threads <- 6

# 1) Fichiers d'entrée : on ignore les fichiers vides
fnF <- sort(list.files(dossier, pattern = "\\.1\\.fastq\\.gz$", full.names = TRUE))
fnF <- fnF[file.size(fnF) > 200]
fnR <- sub("\\.1\\.fastq\\.gz$", ".2.fastq.gz", fnF)
echantillons <- sub("\\.1\\.fastq\\.gz$", "", basename(fnF))
filtF <- file.path(sortie, "filtered", paste0(echantillons, ".1.fastq.gz"))
filtR <- file.path(sortie, "filtered", paste0(echantillons, ".2.fastq.gz"))

# 2) Filtrage qualité (pas de troncature à longueur fixe)
filt <- filterAndTrim(fnF, filtF, fnR, filtR, maxN = 0, maxEE = c(2, 2),
                      truncQ = 2, minLen = 50, rm.phix = FALSE,
                      compress = TRUE, multithread = threads)
rownames(filt) <- echantillons

# On ne garde que les échantillons qui ont encore des reads
garde <- file.exists(filtF) & file.exists(filtR)
filtF <- filtF[garde]; filtR <- filtR[garde]
names(filtF) <- echantillons[garde]
names(filtR) <- echantillons[garde]

# 3) Modèle d'erreur, débruitage (pooling pseudo) et fusion des paires
errF <- learnErrors(filtF, multithread = threads)
errR <- learnErrors(filtR, multithread = threads)
ddF <- dada(filtF, err = errF, pool = "pseudo", multithread = threads)
ddR <- dada(filtR, err = errR, pool = "pseudo", multithread = threads)
fusion <- mergePairs(ddF, filtF, ddR, filtR, minOverlap = 12, maxMismatch = 0)
fusion <- fusion[sapply(fusion, nrow) > 0]

# 4) Table d'haplotypes, triés par abondance totale
seqtab <- makeSequenceTable(fusion)
seqtab <- seqtab[, order(colSums(seqtab), decreasing = TRUE), drop = FALSE]
ids <- sprintf("%s_H%03d", amplicon, seq_len(ncol(seqtab)))

# 5) Sorties : FASTA des haplotypes, table longue, suivi des reads
writeLines(c(rbind(paste0(">", ids), colnames(seqtab))), file.path(sortie, "haplotypes.fasta"))
position <- which(seqtab > 0, arr.ind = TRUE)
longue <- data.frame(run = rownames(seqtab)[position[, 1]],
                     amplicon = amplicon,
                     haplotype = ids[position[, 2]],
                     reads = seqtab[position])
write.table(longue, file.path(sortie, "haplotypes_par_echantillon.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
suivi <- data.frame(run = rownames(filt), entree = filt[, 1], filtres = filt[, 2],
                    fusionnes = ifelse(rownames(filt) %in% rownames(seqtab),
                                       rowSums(seqtab)[rownames(filt)], 0))
write.table(suivi, file.path(sortie, "suivi_reads.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 6) Résumé à l'écran
cat("\n== ", amplicon, " ==\n", sep = "")
cat("échantillons avec haplotypes :", nrow(seqtab), "\n")
cat("haplotypes distincts :", ncol(seqtab), "\n")
cat("reads : entrée", sum(suivi$entree), "| filtrés", sum(suivi$filtres),
    "| fusionnés", sum(suivi$fusionnes), "\n")
cat("haplotypes par échantillon (médiane) :", median(rowSums(seqtab > 0)), "\n")
cat("longueurs des haplotypes :\n"); print(head(sort(table(nchar(colnames(seqtab))), decreasing = TRUE), 5))
