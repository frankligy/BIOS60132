

# load packages and set up the working directory
library(dada2)
packageVersion('dada2')
path <- '/mnt'
setwd('/mnt')

# read in all the trimmed fastq
list.files(path)
fnFs <- sort(list.files(path, pattern="_1.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_2.fastq", full.names = TRUE))
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)

# QC plot for R1, use first two samples
pdf("quality_profile_forward.pdf", width = 10, height = 6)
plotQualityProfile(fnFs[1:2])
dev.off()

# QC plot for R2, use first two samples
pdf("quality_profile_backward.pdf", width = 10, height = 6)
plotQualityProfile(fnRs[1:2])
dev.off()

# filter the reads
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(260,260),
              maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
              compress=TRUE, multithread=TRUE)  
head(out)

# denoising
errF <- learnErrors(filtFs, multithread=TRUE)
errR <- learnErrors(filtRs, multithread=TRUE)

pdf("learn_error.pdf", width = 10, height = 6)
plotErrors(errF, nominalQ=TRUE)
dev.off()

dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)

# merge
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE, minOverlap=12, maxMismatch=0)

# remove chimera
seqtab <- makeSequenceTable(mergers)
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)

# generate ASV table
write.table(seqtab.nochim,'df.txt',sep='\t',col.names=NA)

# assign taxa, download the training dataset from https://zenodo.org/records/14169026
taxa <- assignTaxonomy(seqtab.nochim, "silva_nr99_v138.2_toSpecies_trainset.fa.gz", multithread=TRUE)
write.table(taxa,'df_taxa.txt',sep='\t',col.names=NA)

'''for downstream'''
df <- read.delim("/mnt/df.txt",row.names = 1,check.names = FALSE)
tax <- read.delim("/mnt/df_taxa.txt",row.names = 1,check.names = FALSE)
outdir <- "/mnt/qiime2_input"
dir.create(outdir, showWarnings = FALSE)

# Assign short ASV IDs
sequences <- colnames(df)
asv_ids <- paste0("ASV", seq_along(sequences))
colnames(df) <- asv_ids
rownames(tax) <- asv_ids

# Representative sequences
writeLines(
  as.vector(rbind(paste0(">", asv_ids), sequences)),
  file.path(outdir, "rep-seqs.fasta")
)

# Feature table: ASVs as rows, samples as columns
feature_table <- data.frame(
  "#OTU ID" = asv_ids,
  t(df),
  check.names = FALSE
)

write.table(
  feature_table,
  file.path(outdir, "feature-table.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# QIIME 2 taxonomy table
taxon <- apply(tax, 1, function(x) {
  x <- x[!is.na(x) & x != ""]

  if (length(x) == 0) {
    "Unassigned"
  } else {
    paste(x, collapse = "; ")
  }
})

taxonomy <- data.frame(
  "Feature ID" = asv_ids,
  Taxon = taxon,
  Confidence = 1,
  check.names = FALSE
)

write.table(
  taxonomy,
  file.path(outdir, "taxonomy.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)