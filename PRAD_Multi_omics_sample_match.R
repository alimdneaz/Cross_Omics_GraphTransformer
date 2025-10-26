#
# Md. Neaz Ali
# M.Sc in Statistics
# Islamic University, Kushtia - 7003,
# Bangladesh
# Date: 23092025

library(TCGAbiolinks)
library(DESeq2)
library(edgeR)
library(tximport)
library(edgeR)
library(org.Hs.eg.db)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(tidyr)
library(SummarizedExperiment)
library(sesame)
library(sesameData)

# RNA-seq ----------
prad.proj.rna <- GDCquery(project = "TCGA-PRAD",
                          data.category = "Transcriptome Profiling",
                          data.type = "Gene Expression Quantification",
                          experimental.strategy = "RNA-Seq",
                          workflow.type = "STAR - Counts",
                          access = "Open")
out.prad.rna <- getResults(prad.proj.rna)
# View(out.prad.rna)

out.prad.rna %>% 
  select(sample_type) %>% 
  table()
#  the metastatic
cases.rna = out.prad.rna %>%
  filter(sample_type %in% c("Solid Tissue Normal", "Primary Tumor")) %>% 
  pull(cases)

prad.proj.rna <- GDCquery(project = "TCGA-PRAD",
                          data.category = "Transcriptome Profiling",
                          data.type = "Gene Expression Quantification",
                          experimental.strategy = "RNA-Seq",
                          workflow.type = "STAR - Counts",
                          access = "Open",
                          barcode = cases.rna)


out.prad.rna <- getResults(prad.proj.rna)
out.prad.rna %>% select(sample_type) %>% table()

# miRNA -----------
prad.query.mirna <- GDCquery(project = "TCGA-PRAD",
                             data.category = "Transcriptome Profiling",
                             data.type = "miRNA Expression Quantification",
                             access = "Open")
out.prad.mirna <- getResults(prad.query.mirna)
out.prad.mirna %>% dim()

out.prad.mirna %>% 
  select(sample_type) %>% 
  table()
cases.mirna = out.prad.mirna %>%
  filter(sample_type %in% c("Solid Tissue Normal", "Primary Tumor")) %>% 
  pull(cases)


prad.query.mirna <- GDCquery(project = "TCGA-PRAD",
                             data.category = "Transcriptome Profiling",
                             data.type = "miRNA Expression Quantification",
                             access = "Open",
                             barcode = cases.mirna)

out.prad.mirna <- getResults(prad.query.mirna)
out.prad.mirna$sample_type %>% table()

# Methylation ---------
query_meth <- GDCquery(project = "TCGA-PRAD",
                      data.category = "DNA Methylation",
                      data.type = "Methylation Beta Value",
                      platform = "Illumina Human Methylation 450",
                      access = "open")

out.prad.meth <- getResults(query_meth)

out.prad.meth %>% select(sample_type) %>% table()
cases.meth <- out.prad.meth %>%
  filter(sample_type %in% c("Solid Tissue Normal", "Primary Tumor")) %>% 
  pull(cases)

query_meth2 <- GDCquery(project = "TCGA-PRAD",
                        data.category = "DNA Methylation",
                        data.type = "Methylation Beta Value",
                        platform = "Illumina Human Methylation 450",
                        access = "open",
                        barcode = cases.meth)

out.prad.meth <- getResults(query_meth2)
out.prad.meth$sample_type %>% table()

GDCdownload(query_meth2, files.per.chunk = 20)


# CNV ------------
prad.query.cnv <- GDCquery(
  project = "TCGA-PRAD",
  data.category = "Copy Number Variation",
  data.type = "Copy Number Segment",
  access = "open"
)

out.prad.cnv <- getResults(prad.query.cnv)
cases.cnv <- out.prad.cnv %>%
  filter(sample_type %in% c("Solid Tissue Normal", "Primary Tumor")) %>% 
  pull(cases)

# prad.query.cnv %>% View()
# prad.query.cnv$results %>% View()
# out.prad.cnv <- prad.query.cnv$results[[1]]
# out.prad.cnv$sample_type %>% table()




# # Select barcodces
# cases.cnv <- out.prad.cnv %>%
#   filter(sample_type %in% c("Solid Tissue Normal", "Primary Tumor")) %>% 
#   pull(cases)

prad.query.cnv2 <- GDCquery(
  project = "TCGA-PRAD",
  data.category = "Copy Number Variation",
  data.type = "Copy Number Segment",
  access = "open",
  barcode = cases.cnv
)

out.prad.cnv2 <- getResults(prad.query.cnv2)
GDCdownload(prad.query.cnv2, files.per.chunk = 20)

# out.prad.snv$sample_type %>% table()
# cases.snv <- out.prad.snv %>% 
#   filter(sample_type %in% c("Metastatic", "Primary Tumor")) %>% 
#   pull(cases)
# 
# query_snv <- GDCquery(project = "TCGA-SKCM",
#                       data.category = "Simple Nucleotide Variation",
#                       data.type = "Masked Somatic Mutation",
#                       access = "open",
#                       barcode = cases.snv)
# 
# out.prad.snv <- getResults(query_snv)

# Keep only the tumor barcodes as it has two barcode for each SNV
out.prad.snv <- out.prad.snv %>%
  mutate(tumor_case = strsplit(cases, ",") %>% sapply(., `[`, 1))

View(out.prad.snv)

GDCdownload(query_snv, files.per.chunk = 20)

snv_data <- GDCprepare(query_snv)
snv_data[1:10, 1:10]
class(snv_data)
write.csv(snv_data, "data/41_snv_data.csv")
write.csv(output_snv, "data/42_snv_data_metadata.csv")


# Check sample barcodes --------
out.prad.rna %>% head() %>% View()
out.prad.mirna %>% head() %>% View()
out.prad.meth %>% head() %>% View()
out.prad.cnv2 %>% head() %>% View()
# out.prad.rna, out.prad.mirna, out.prad.meth, out.prad.snv
# Common Cases
out.prad.rna$cases[1:5]
out.prad.mirna$cases[1:5]
out.prad.meth$cases[1:5]
out.prad.cnv2$cases[1:5]

# Use only the first 12 characters of the cases
out.prad.rna <- out.prad.rna %>% mutate(patient = substr(cases, 1, 12))
out.prad.mirna <- out.prad.mirna %>% mutate(patient = substr(cases, 1, 12))
out.prad.meth <- out.prad.meth %>% mutate(patient = substr(cases, 1, 12))
out.prad.cnv2 <- out.prad.cnv2 %>% mutate(patient = substr(cases, 1, 12))


common.patients <- Reduce(intersect, list(out.prad.rna$patient,
                                          out.prad.mirna$patient,
                                          out.prad.meth$patient,
                                          out.prad.cnv2$patient))
common.patients %>% length()
if(!dir.exists("data/PRAD")) dir.create("data/PRAD")

write.table(common.patients, "data/PRAD/common_patient.txt")
common.patients <- read.table("data/PRAD/common_patient.txt")$x

# class(common.patients)
# sum(out.prad.rna$patient %>% table() > 1)

# Download specific common patient wise datasets and 
# preprocess accordingly + do the differential expression analysis first, then other analysis.

get_one_case_per_patient <- function(df, case_col="cases") {
  df %>%
    filter(patient %in% common.patients) %>%
    group_by(patient) %>%
    slice(1) %>%   # keep first sample (or apply your selection rule)
    ungroup() %>%
    pull({{case_col}})
}
### Cases to select ------------
rna.cases <- get_one_case_per_patient(out.prad.rna)
mirna.cases <- get_one_case_per_patient(out.prad.mirna)
meth.cases <- get_one_case_per_patient(out.prad.meth)
cnv.cases <- get_one_case_per_patient(out.prad.cnv2)

write.table(rna.cases, "data/PRAD/rna_cases.txt")
write.table(mirna.cases, "data/PRAD/mirna_case.txt")
write.table(meth.cases, "data/PRAD/meth_case.txt")
write.table(cnv.cases, "data/PRAD/cnv_cases.txt")
# Read Cases
rna.cases <- read.table("data/PRAD/rna_cases.txt")$x
mirna.cases <- read.table("data/PRAD/mirna_case.txt")$x
meth.cases <- read.table("data/PRAD/meth_case.txt")$x
cnv.cases <- read.table("data/PRAD/cnv_cases.txt")$x


rna.cases %>% length()
mirna.cases %>% length()
meth.cases %>% length()
cnv.cases %>% length()


# Download Data Now For these cases ----------- 
#RNA ----------
prad.proj.rna <- GDCquery(project = "TCGA-PRAD",
                          data.category = "Transcriptome Profiling",
                          data.type = "Gene Expression Quantification",
                          experimental.strategy = "RNA-Seq",
                          workflow.type = "STAR - Counts",
                          access = "Open",
                          barcode = rna.cases)

out.prad.rna2 <- getResults(prad.proj.rna)
GDCdownload(prad.proj.rna, files.per.chunk = 20)
rna.data <- GDCprepare(prad.proj.rna, summarizedExperiment = TRUE)
rna.data.matrix <- assay(rna.data)
rna.data.matrix %>% head() %>% View()

rna.row.data <- as.data.frame(SummarizedExperiment::rowData(rna.data))
rna.col.data <- as.data.frame(SummarizedExperiment::colData(rna.data))

# save data
if(!dir.exists("data/PRAD/rna")) dir.create("data/PRAD/rna")
write.csv(rna.data.matrix, "data/PRAD/rna/rna_data_matrix.csv")
write.csv(rna.row.data, "data/PRAD/rna/rna_row_data.csv")


for(col in names(rna.col.data)){
  if(is.list(rna.col.data[[col]])){
    rna.col.data[[col]] <- sapply(rna.col.data[[col]], function(x) paste(x, collapse = ";"))
  }
}
write.csv(rna.col.data, "data/PRAD/rna/rna_col_data.csv")


rna.row.data %>% head() %>% View()





# Data Filtering: Protein coding
protein.coding <- rna.row.data %>% 
  filter(gene_type == "protein_coding") %>% 
  pull(gene_id) 

# Filter Data: Protein Coding
rna.data.matrix.filtered <- rna.data.matrix[protein.coding, ]
rna.data.matrix.filtered %>% dim() # 19962 x 490

# Quality Control
keep <- rowSums(rna.data.matrix.filtered > 20) > 10
keep %>% sum()
rna.data.filt2 <- rna.data.matrix.filtered[keep, ] 
rna.data.filt2 %>% dim() # 16893 x 490

# Library Size
sample_sums <- colSums(rna.data.filt2)
hist(sample_sums, main = "Library Sizes",
     xlab = "total counts per sample")

# Differential Expression Analysis
all(colnames(rna.data.filt2) %in% rownames(rna.col.data))
all(colnames(rna.data.filt2) ==  rownames(rna.col.data))

rna.col.data$sample_type <- as.factor(rna.col.data$sample_type)
levels(rna.col.data$sample_type) # have two types: Primary Tumor, Solid Tissue Normal
rna.col.data$sample_type %>% table()

dds <- DESeqDataSetFromMatrix(countData = rna.data.filt2,
                              colData = rna.col.data,
                              design = ~sample_type)
dds
dds <- DESeq(dds)
res <- results(dds)

if(!dir.exists("data/PRAD/rna/")) dir.create("data/PRAD/rna")
write.csv(res, "data/PRAD/rna/Differential_expression_result.csv")

# Extract Gene Informations
gene.codes <- rownames(res)
gene.names <- rna.row.data[gene.codes,c("gene_id", "gene_name")]
gene.names %>% 
  head() %>% 
  View()

res <-  cbind(res, gene.names)
res %>% head() %>% View()
# Filter Significant Genes
sig.genes <- res %>%
  as.data.frame() %>%
  filter(padj < 0.01 & abs(log2FoldChange) > 2) %>% 
  rownames()

# Filter main data
rna.data.filtered <- rna.data[sig.genes, ]

# Differential expressed results
res.sig <- res %>%
  as.data.frame() %>%
  filter(padj < 0.05 & abs(log2FoldChange) > 2)
write.csv(res.sig, "data/PRAD/rna/Differential_expression_result_sig.csv")
sig.genes <- read.csv("data/PRAD/rna/Differential_expression_result_sig.csv",
                      header = TRUE,
                      row.names = 1)

rna.data <- read.csv("data/PRAD/rna/rna_data_matrix.csv",
                     header = TRUE,
                     row.names = 1)

rna.data %>% head() %>% View()

sig.genes.names <- sig.genes$gene_name
sig.gene.id <- sig.genes$gene_id

rna.data.filtered <- rna.data[sig.gene.id, ]
rna.data.filtered %>% dim()
write.csv(rna.data.filtered, "data/PRAD/rna/rna_filtered_data_matrix.csv")



# miRNA -------------
prad.query.mirna <- GDCquery(project = "TCGA-PRAD",
                             data.category = "Transcriptome Profiling",
                             data.type = "miRNA Expression Quantification",
                             access = "open",
                             barcode = mirna.cases)

out.prad.mirna <- getResults(prad.query.mirna)
out.prad.mirna %>% dim()

GDCdownload(prad.query.mirna, files.per.chunk = 20)
mirna.data <- GDCprepare(prad.query.mirna, summarizedExperiment = TRUE)

mirna.data %>% head() %>% View()
mirna.col <- out.prad.mirna

if(!dir.exists("data/PRAD/mirna")) dir.create("data/PRAD/mirna")
write.csv(mirna.data, "data/PRAD/mirna/mirna_data_matrix.csv")
write.csv(mirna.col, "data/PRAD/mirna/mirna_col_data.csv")

mirna.data <- read.csv("data/PRAD/mirna/mirna_data_matrix.csv", row.names = 1)
mirna.data %>% head() %>% View() # Need to match the samples

mirna.col.data <- read.csv("data/PRAD/mirna/mirna_col_data.csv", row.names = 1)
mirna.col.data %>% head() %>% View() # Need to match the samples

# Extract Gene based miRNA
BiocManager::install("miRBaseConverter")
library(multiMiR)
library(miRBaseConverter)

mirna_target <- get_multimir(target = sig.genes.names,
                             table = "validated",
                             summary = TRUE)

mirna.multiMiR.data <- mirna_target@data
candidate_mirnas <- unique(mirna.multiMiR.data$mature_mirna_id)

# 2. Convert mature IDs (from multiMiR) -> precursor IDs (as in TCGA data)
conversion <- miRNA_NameToAccession(candidate_mirnas, version = "v22")
precursors <- miRNA_AccessionToName(conversion$Accession, targetVersion = "v22")

# Extract precursor names
candidate_precursors <- unique(precursors$TargetName)

candidate_roots <- gsub("-[35]p$", "", candidate_precursors)
candidate_roots <- gsub("miR", "mir", candidate_roots) # match TCGA naming

candidate_precursors <- intersect(candidate_roots, mirna.data$miRNA_ID) 

# 3. Filter TCGA miRNA expression matrix (rows = precursor IDs)
mirna.data.filtered <- mirna.data[mirna.data$miRNA_ID %in% candidate_precursors, ]

# 4. Check results
dim(mirna.data)
dim(mirna.data.filtered)
head(rownames(mirna.data.filtered))
mirna.data.filtered %>% head() %>% View()
colnames(mirna.data.filtered)[1:5]

rownames(mirna.data.filtered) <- mirna.data.filtered$miRNA_ID
# Further select only read_per_million
mirna_rpm <- mirna.data.filtered[, c(grep("^reads_per_million", colnames(mirna.data), value = TRUE))]
mirna_rpm %>% dim()
mirna_rpm %>% head() %>% View()
# mirna.data$miRNA_ID <- gsub("^mir", "miR", mirna.data$miRNA_ID)
# rownames(mirna_rpm) <- gsub("^mir", "miR",candidate_precursors)
rownames(mirna_rpm) <- gsub("hsa-mir", "hsa-miR", rownames(mirna_rpm))

write.csv(mirna_rpm, "data/PRAD/mirna/mirna_matched_filtered_data.csv")
mirna.filtered.data <- read.csv("data/PRAD/mirna/mirna_matched_filtered_data.csv", header = T,
                                row.names = 1)

mirna.filtered.data %>% dim()




# Methylation ------------
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)  # if 450k
library(minfi)

prad.query.meth <- GDCquery(project = "TCGA-PRAD",
                        data.category = "DNA Methylation",
                        data.type = "Methylation Beta Value",
                        platform = "Illumina Human Methylation 450",
                        access = "open",
                        barcode = meth.cases)

out.prad.meth <- getResults(prad.query.meth)
GDCdownload(prad.query.meth, files.per.chunk = 20)
prad.meth.data <- GDCprepare(prad.query.meth)
prad.meth.data.matrix <- assay(prad.meth.data)
prad.meth.row.data <- as.data.frame(SummarizedExperiment::rowData(prad.meth.data))
prad.meth.col.data <- as.data.frame(SummarizedExperiment::colData(prad.meth.data))
# prad.meth.data %>% head() %>% View()
if(!dir.exists("data/PRAD/meth")) dir.create("data/PRAD/meth")
# write.csv(prad.meth.data.matrix, "data/PRAD/meth/meth_data_matrix.csv")
write.csv(prad.meth.row.data, "data/PRAD/meth/meth_row_data.csv")
# Convert list columns to character
for(col in names(prad.meth.col.data)){
  if(is.list(prad.meth.col.data[[col]])){
    prad.meth.col.data[[col]] <- sapply(prad.meth.col.data[[col]], function(x) paste(x, collapse = ";"))
  }
}

# Now write to CSV
write.csv(prad.meth.col.data, "data/PRAD/meth/meth_col_data.csv", row.names = TRUE)

dim(prad.meth.data.matrix)
# Get annotations
anno <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
# Check columns
head(anno[, c("Name", "UCSC_RefGene_Name")])

candidate_cpgs <- anno$Name[
  sapply(anno$UCSC_RefGene_Name, function(x) any(sig.genes.names %in% unlist(strsplit(x, ";"))))
]

length(candidate_cpgs) 

meth.filtered <- prad.meth.data.matrix[rownames(prad.meth.data.matrix) %in% candidate_cpgs, ]
dim(meth.filtered)
meth.filtered %>% head() %>% View()
write.csv(meth.filtered, "data/PRAD/meth/meth_filtered_data.csv")



# CNV -----------
cnv.cases
prad.query.cnv <- GDCquery(
  project = "TCGA-PRAD",
  data.category = "Copy Number Variation",
  data.type = "Copy Number Segment",
  access = "open",
  barcode = cnv.cases
)

out.prad.cnv <- getResults(prad.query.cnv)
GDCdownload(prad.query.cnv, files.per.chunk = 20)

prad.cnv.data <- GDCprepare(prad.query.cnv)
# prad.cnv.data.matrix <- assay(prad.cnv.data)
prad.cnv.data %>% head() %>% View()
prad.cnv.data %>% dim()
names(prad.cnv.data)

if(!dir.exists("data/PRAD/cnv")) dir.create('data/PRAD/cnv')
write.csv(prad.cnv.data, "data/PRAD/cnv/cnv_raw_data.csv")
write.csv(out.prad.cnv, "data/PRAD/cnv/cnv_col_data.csv")


# Create Data Matrix
library(GenomicRanges)
library(biomaRt)

deg.genes <- sig.genes.names
# Connect to Ensembl (hg38/GRCh38)
mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

# Fetch coordinates
gene.coords <- getBM(
  attributes = c("hgnc_symbol", "chromosome_name", "start_position", "end_position"),
  filters = "hgnc_symbol",
  values = deg.genes,
  mart = mart
)

head(gene.coords)



cnv.gr <- GRanges(seqnames = prad.cnv.data$Chromosome,
                  ranges = IRanges(start = prad.cnv.data$Start,
                                   end   = prad.cnv.data$End),
                  seg.mean = prad.cnv.data$Segment_Mean,
                  sample   = prad.cnv.data$Sample)

# Convert genes to GRanges
gene.gr <- GRanges(seqnames = gene.coords$chromosome_name,
                   ranges = IRanges(start = gene.coords$start_position,
                                    end   = gene.coords$end_position),
                   gene = gene.coords$hgnc_symbol)


hits <- findOverlaps(gene.gr, cnv.gr)

# Build a table: Gene × Sample × Segment_Mean
gene.cnv <- data.frame(
  gene   = mcols(gene.gr)$gene[queryHits(hits)],
  sample = mcols(cnv.gr)$sample[subjectHits(hits)],
  seg    = mcols(cnv.gr)$seg.mean[subjectHits(hits)]
)

library(tidyr)
# 
# cnv.matrix <- gene.cnv %>%
#   pivot_wider(names_from = sample, values_from = seg)

cnv.matrix.clean <- gene.cnv %>%
  group_by(gene, sample) %>%
  summarise(seg = mean(seg, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = sample, values_from = seg)

cnv.matrix.clean %>% dim()
head(cnv.matrix.clean) %>% View()
cnv.matrix <- as.data.frame(cnv.matrix.clean)
# rownames(cnv.matrix.clean) <- cnv.matrix.clean$gene
# cnv.matrix.clean <- cnv.matrix.clean[,-1]
write.csv(cnv.matrix.clean, "data/PRAD/cnv/cnv_data_matrix.csv")
