install.packages("BiocManager")

BiocManager::install("DESeq2")
BiocManager::install("tibble")
BiocManager::install("tidyverse")

library(DESeq2)
library(tibble)
library(tidyverse)
library(ggplot2)

source("ExtendedMetaCols.R")

metadata <- read.csv("/Volumes/Elements/PPMI_Project_133_RNASeq/metadata.csv", row.names=1)
metaDataIR3 <- read.csv("/Volumes/Elements/PPMI_Project_133_RNASeq/metaDataIR3.csv", row.names=1)
counts <-  read.csv("/Volumes/Elements/PPMI_Project_133_RNASeq/counts_matrix.csv", row.names=1)

metaDataIR3$HudAlphaID <- rownames(metaDataIR3)
mergeCols <- append(meta_qty_cols, "HudAlphaID")
metadata <- merge(metadata, metaDataIR3[, mergeCols])
rownames(metadata) <- metadata$Sample

dds <- DESeqDataSetFromMatrix(
  t(counts),
  metadata,
  design = ~ 1
)

dds <- estimateSizeFactors(dds)
dds <- dds[, dds$Diagnosis %in% c("PD", "Control")]

dds_males <- dds[, dds$Gender == "Male" & dds$Diagnosis %in% c("PD", "Control")]

dds_males_50_70 <- dds_males[, dds_males$Age_Group == "50-70"]
rm(dds)
rm(dds_males)
gc(full=T)

results <- list()
for(metric in meta_qty_cols) {
  if(metric %in% colnames(colData(dds_males_50_70))) {
    formula <- as.formula(paste(metric, "~ Diagnosis"))
    test_result <- t.test(formula, data = colData(dds_males_50_70))
    results[[metric]] <- c(
      p_value = test_result$p.value,
      control_mean = mean(colData(dds_males_50_70)[colData(dds_males_50_70)$Diagnosis == "Control", metric], na.rm = TRUE),
      pd_mean = mean(colData(dds_males_50_70)[colData(dds_males_50_70)$Diagnosis == "PD", metric], na.rm = TRUE)
    )
  }
}

do.call(rbind, results)
results_df <- t(as.data.frame(results))
results_df <- as.data.frame(results_df)
write.csv(results_df, "./potential_confounder_t_test.csv", row.names=T, col.names=T)

results_df_stat_sign <- results_df[results_df$p_value < 0.05,]
rm(results)
rm(results_df)
gc(full=T)

write.csv(results_df_stat_sign, "./potential_confounder_t_test_stat_sign.csv", row.names=T, col.names=T)

designs <- list()
for (metric in rownames(results_df_stat_sign)) {
  designs[[metric]] <- paste(metric, " + Visit + Diagnosis", sep="")
}

col_data <- colData(dds_males_50_70)
col_data$Diagnosis <- as.factor(col_data$Diagnosis)
col_data$Visit <- as.factor(col_data$Visit)
colData(dds_males_50_70) <- col_data

results <- lapply(designs, function(design) {
  print(paste("Design=", design))
  design(dds_males_50_70) <- formula(paste("~ ", design))
  dds_res <- DESeq(dds_males_50_70)
  res <- results(dds_res, contrast=c("Diagnosis", "PD", "Control"))
  write.csv(res, file=paste("./dgea_", design, ".csv", sep=""), row.names = T, col.names = T)
  rm(dds_res)
  rm(res)
})

rm(col_data, counts, metadataIR3, results, results_df_stat_sign)
gc(full=T)

dgea_csvs <- list.files("./", pattern = "dgea.*csv")
for (dgea_csv in dgea_csvs) {
  dgea <- read.csv(dgea_csv, row.names=1)
  dgea <- dgea[!is.na(dgea$padj),]
  dgea <- dgea[dgea$padj < 0.05 & abs(dgea$log2FoldChange) > 0.5,]
  dgea <- dgea[with(dgea, order(-dgea$log2FoldChange, dgea$padj)),]
  write.csv(dgea, file=paste("./clean_", dgea_csv, sep=""), row.names = T, col.names = T)
  rm(dgea)
}

clean_dgea_csvs <- list.files("./", pattern = "clean_dgea.*csv")
candidate_results <- list()
all_reg_threshold <- 500
for (clean_dgea_csv in clean_dgea_csvs) {
  clean_dgea <- read.csv(clean_dgea_csv, row.names=1)
  cnt_up <- nrow(clean_dgea[clean_dgea$log2FoldChange > 0.5, ])
  cnt_down <- nrow(clean_dgea[clean_dgea$log2FoldChange < -0.5, ])
  print(paste(clean_dgea_csv, ": There are", cnt_up, "upregulated genes"))
  print(paste(clean_dgea_csv, ": There are", cnt_down, "downregulated genes"))
  if (cnt_up < all_reg_threshold & cnt_down < all_reg_threshold) {
    candidate_results[[clean_dgea_csv]] <- clean_dgea
  }
  rm(clean_dgea)
}

common <- Reduce(intersect, lapply(candidate_results, rownames))

for (current in candidate_results) {
  print(nrow(current[common,]))
  sub <- current[common,]
  write.csv(paste("consesus_", ))
}


# ____ Scrappad for correlation investigation
df <- as.data.frame(colData(dds_males_50_70))
df$Diagnosis_numeric <- as.numeric(df$Diagnosis) - 1
selected_metrics <- c("avg_input_read_length", "avg_mapped_read_length", 
                      "Concentration.Flag", "Normalization.Volume..30ng.ul.",
                      "PCT_CODING_BASES", "PCT_INTRONIC_BASES", 
                      "PCT_MRNA_BASES", "PCT_USABLE_BASES")
available_metrics <- selected_metrics[selected_metrics %in% colnames(df)]
print(available_metrics)

correlation_results <- sapply(available_metrics, function(metric) {
  if(metric %in% colnames(df)) {
    cor_test <- cor.test(df[[metric]], df$Diagnosis_numeric, 
                         use = "complete.obs")  # handles missing values
    return(c(correlation = cor_test$estimate, p_value = cor_test$p.value))
  } else {
    return(c(correlation = NA, p_value = NA))
  }
})
correlation_df <- as.data.frame(t(correlation_results))
correlation_df$metric <- rownames(correlation_df)
correlation_df <- correlation_df[order(abs(correlation_df$correlation), decreasing = TRUE), ]
correlation_df

vsd <- vst(dds_males_50_70)
pca_data <- plotPCA(vsd, intgroup = c("avg_input_read_length", "avg_mapped_read_length", 
                                      "Concentration.Flag", "Normalization.Volume..30ng.ul.",
                                      "PCT_CODING_BASES", "PCT_INTRONIC_BASES", 
                                      "PCT_MRNA_BASES", "PCT_USABLE_BASES"), returnData=T)
ggplot(pca_data, aes(x=PC1, y=PC2, color = Normalization.Volume..30ng.ul., shape=Diagnosis)) +
  geom_point(size = 0.7) + ggtitle("PCA: By Normalization Volume") + theme_minimal()

ggplot(pca_data, aes(x=PC1, y=PC2, color = avg_input_read_length, shape=Diagnosis)) +
  geom_point(size = 0.7) + ggtitle("PCA: By avg_input_read_length") + theme_minimal()

ggplot(pca_data, aes(x=PC1, y=PC2, color = avg_mapped_read_length, shape=Diagnosis)) +
  geom_point(size = 0.7) + ggtitle("PCA: By avg_mapped_read_length") + theme_minimal()

ggplot(pca_data, aes(x=PC1, y=PC2, color = PCT_CODING_BASES, shape=Diagnosis)) +
  geom_point(size = 1.4) + ggtitle("PCA: By PCT_CODING_BASES") + theme_minimal()

ggplot(pca_data, aes(x=PC1, y=PC2, color = PCT_INTRONIC_BASES, shape=Diagnosis)) +
  geom_point(size = 1) + ggtitle("PCA: By PCT_INTRONIC_BASES") + theme_minimal()

ggplot(pca_data, aes(x=PC1, y=PC2, color = PCT_MRNA_BASES, shape=Diagnosis)) +
  geom_point(size = 1) + ggtitle("PCA: By PCT_MRNA_BASES") + theme_minimal()

ggplot(pca_data, aes(x=PC1, y=PC2, color = PCT_USABLE_BASES, shape=Diagnosis)) +
  geom_point(size = 1) + ggtitle("PCA: By PCT_USABLE_BASES") + theme_minimal()


