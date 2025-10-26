if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("multiMiR")


# miRNA --> mRNA prior -----------
library(multiMiR)
library(dplyr)

# Get validated human miRNA-target interactions
# Suppose you have a list of gene symbols from your RNA-seq data
sig.gene <- read.csv("data/prad/rna/Differential_expression_result_sig.csv")
sig.gene.names <- sig.gene$gene_name


mirna_targets <- get_multimir(target = sig.gene.names,
                              table = "validated")

# class(mirna_targets)
# Extract miRNA-gene pairs
mi_pairs <- mirna_targets@data[, c("mature_mirna_id", "target_symbol", "support_type")]


# Convert to adjacency (miRNA x genes)
mirna_list <- unique(mi_pairs$mature_mirna_id)
gene_list  <- sig.gene.names  # keep all input genes
adj_mi_gene <- matrix(0, nrow = length(mirna_list), ncol = length(gene_list),
                      dimnames = list(mirna_list, gene_list))


# Fill adjacency only for validated interactions
for(i in seq_len(nrow(mi_pairs))){
  gene <- mi_pairs$target_symbol[i]
  # Only fill if the gene is in your sig.gene.names
  if(gene %in% gene_list){
    adj_mi_gene[mi_pairs$mature_mirna_id[i], gene] <- 1
  }
}

adj_mi_gene %>% head() %>% View()

if(!dir.exists("data/PRAD/priors")) dir.create("data/PRAD/priors")
write.csv(adj_mi_gene, "data/PRAD/priors/adj_mi_gene.csv")


# CpG (DNA methylation) → mRNA Prior --------
# Bioconductor packages
if (!requireNamespace("BiocManager", quietly=TRUE))
    install.packages("BiocManager")
# BiocManager::install("IlluminaHumanMethylation450kanno.ilmn12.hg19")
# BiocManager::install("IlluminaHumanMethylationEPICanno.ilm10b4.hg19")
BiocManager::install(c("org.Hs.eg.db", "GenomicRanges"), ask = FALSE)

library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)

anno <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)


# 2. Define genes of interest

my_genes <- sig.gene.names


# 3. Extract relevant annotation columns

cpg_anno <- anno[, c("Name", "UCSC_RefGene_Name", "UCSC_RefGene_Group")]


# 4. Filter CpGs in promoter region (~100–1500 bp upstream)
# Approximate using TSS1500 + part of TSS200
promoter_cpgs <- subset(cpg_anno,
                        grepl("TSS1500", UCSC_RefGene_Group) | 
                          (grepl("TSS200", UCSC_RefGene_Group) & !grepl("TSS200", UCSC_RefGene_Group)[1:100]))  # exclude closest 100bp approx
promoter_cpgs <- promoter_cpgs[sapply(promoter_cpgs$UCSC_RefGene_Name, function(x){
  any(my_genes %in% unlist(strsplit(x, ";")))
}), ]


# 5. Build CpG -> gene adjacency matrix

cpgs <- unique(promoter_cpgs$Name)
genes <- sig.gene.names

adj_cpg_gene <- matrix(0, nrow = length(cpgs), ncol = length(genes),
                       dimnames = list(cpgs, genes))

for(i in 1:nrow(promoter_cpgs)){
  gene_names <- unlist(strsplit(promoter_cpgs$UCSC_RefGene_Name[i], ";"))
  gene_names <- intersect(gene_names, genes)  # keep only selected genes
  adj_cpg_gene[promoter_cpgs$Name[i], gene_names] <- 1
}



adj_cpg_gene %>% head() %>% View()
adj_cpg_gene %>% dim()
write.csv(adj_cpg_gene, "data/PRAD/priors/adj_cpg_gene.csv")



# mRNA -> mRNA -------------------------------
# mRNA ↔ mRNA (PPI Prior) for selected genes 
BiocManager::install("STRINGdb")
library(STRINGdb)

string_db <- STRINGdb$new(version="12", species=9606, score_threshold=400)
class(string_db)
# Map selected gene symbols to STRING IDs
genes <- sig.gene.names
gene_map <- string_db$map(data.frame(gene=genes), "gene", removeUnmappedRows=TRUE)

# Retrieve interactions only among selected genes
options(timeout = 600)   # increase to 10 minutes
ppi <- string_db$get_interactions(gene_map$STRING_id)
ppi <- subset(ppi, from %in% gene_map$STRING_id & to %in% gene_map$STRING_id)

# Build adjacency matrix (weighted by confidence /1000)
all_genes <- unique(c(ppi$from, ppi$to))
adj_ppi <- matrix(0, nrow=length(all_genes), ncol=length(all_genes),
                  dimnames=list(all_genes, all_genes))

View(adj_ppi)

for(i in seq_len(nrow(ppi))){
  g1 <- ppi$from[i]; g2 <- ppi$to[i]
  adj_ppi[g1,g2] <- ppi$combined_score[i] / 1000
  adj_ppi[g2,g1] <- adj_ppi[g1,g2]  # symmetric
}


# 4. Outputs
# adj_cpg_gene   # binary CpG -> gene adjacency
adj_ppi        # weighted mRNA -> mRNA adjacency
adj_ppi %>% dim()
write.csv(adj_ppi, "data/PRAD/priors/adj_genes_genes.csv")




# CNV ------
deg.genes <- sig.gene.names
prad.cnv.data <- read.csv("./data/PRAD/cnv/cnv_data_matrix.csv", header = TRUE,
                          row.names = 1)
prad.rna.data <- read.csv("./data/PRAD/rna/rna_filtered_data_matrix.csv",
                          header = TRUE,
                          row.names = 1)
prad.rna.data %>% dim()
# prad.cnv.data <- prad.cnv.data[,-1]
prad.cnv.data %>% dim()
prad.cnv.data %>% head() %>% View()

cnv.deg <- prad.cnv.data[prad.cnv.data$gene %in% deg.genes, ]
cnv.deg %>% dim()


# Using org.Hs.eg.db
library(org.Hs.eg.db)
library(org.Hs.eg.db)

gene.info <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = deg.genes,              # your DEG list
  columns = c("ENTREZID", "SYMBOL", "CHR", "GENENAME"),
  keytype = "SYMBOL"
)
