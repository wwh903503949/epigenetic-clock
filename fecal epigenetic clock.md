# 1.Get the methylation report 

```
######################################################################
# WGBS Analysis Pipeline
# High-quality version with detailed SCI-grade methodological comments
######################################################################

###############################
# 1. Read Quality Control
###############################

# Copy compatible libstdc++.so to avoid fastp runtime library errors
cp "/home/gradethree/libstdc++.so.6" "./libstdc++.so"

# Perform initial read quality control using fastp (Chen et al., 2018)
# - Adapter trimming
# - Quality filtering
# - Per-read poly-G trimming
# - Automatic detection of paired-end adapter contamination
nohup fastp \
  -i *_1.fq.gz \
  -I *_2.fq.gz \
  -o "$(basename $(pwd))"_R1_trimmed.fq.gz \
  -O "$(basename $(pwd))"_R2_trimmed.fq.gz \
  --detect_adapter_for_pe \
  --json "$(basename $(pwd))"_fastp_report.json \
  --html "$(basename $(pwd))"_fastp_report.html \
  --thread 4 &


###############################
# 2. Adapter trimming for bisulfite sequencing
###############################
# Trim Galore v0.6.7 (Krueger et al.)
# Recommended for bisulfite-converted reads due to its optimized detection of
#  bisulfite-induced low-complexity sequences.

nohup trim_galore \
  --adapter  GATCGGAAGAGCACACGTCTGAACTCCAGTCACGAAGGAAGATCTCGTATGCCGTCTTCTGCTTG \
  --adapter2 AATGATACGGCGACCACCGAGATCTACACATGACGTCACACTCTTTCCCTACACGACGCTCTTCCGATCT \
  --paired \
  --basename p37h-1 \
  -q 10 \
  --phred33 \
  --stringency 3 \
  -e 0.1 \
  --cores 4 \
  --length 2 \
  --clip_r1 10 \
  --clip_r2 15 \
  --three_prime_clip_R1 10 \
  --three_prime_clip_R2 10 \
  -o "$(basename $(pwd))".trimmed \
  P115_1.fq.gz P115_2.fq.gz \
  2>&1 &

# Notes:
# --stringency 3      Minimum adapter overlap of 3 bp required before trimming.
# --length 2          Reads shorter than 2 bp after trimming are discarded.
# --clip_r1/r2        Removes low-quality or biased bases at 5' ends.
# --three_prime_clip  Removes end-bias at 3' ends.
# Adapter sequences correspond to TruSeq library preparation.


###############################
# 3. Bisulfite alignment
###############################
# Using BSMAP v2.90 (Xi and Li 2009)
#  – supports directional/undirectional bisulfite conversion
#  – wildcard mapping for C-T mismatches

nohup /home/gradethree/miniconda3/pkgs/bsmap-2.90-he860b03_2/bin/bsmap \
  -a fastq_R1 \
  -b fastq_R2 \
  -d /home/gradethree/data/amt/WDS.genome.HiC.rename.X.Y.fa \
  -p 3 \
  -v 1 \
  -m 8 \
  -o "$(basename $(pwd))".bam \
  2>&1 &

# Options:
# -p 3       Use 3 threads.
# -v 1       Allow mismatches up to 1 bp.
# -m 8       Allow up to 8 bp gaps.
# Output BAM is coordinate-unsorted.


###############################
# 4. BAM merging, sorting, indexing
###############################

# Sort BAM by genomic coordinates
nohup samtools sort -@ 60 "$(basename $(pwd))".bam -o "$(basename $(pwd))".dedup.bam 2>&1 &

# Build index for downstream methylation calling
nohup samtools index -@ 60 "$(basename $(pwd))".dedup.bam 2>&1 &


###############################
# 5. Duplicate removal
###############################
# Essential to eliminate PCR duplicates which inflate methylation estimates

# Remove duplicates using sambamba (faster multithreaded C++ tool)
nohup sambamba markdup \
  --overflow-list-size 1000000 \
  --tmpdir tmp \
  -t 10 \
  "$(basename $(pwd))".sort.bam \
  "$(basename $(pwd))".dedup.bam \
  2>&1 &


###############################
# 6. Methylation extraction
###############################
# Using MethylDackel (formerly PileOMeth)
# Produces CpG/CHG/CHH methylation calls
# --methylKit produces output compatible with methylKit R package

MethylDackel extract \
  -@ 30 \
  --CHH \
  --CHG \
  --methylKit \
  /home/gradethree/data/amt/WDS.genome.HiC.rename.X.Y.fa \
  "$(basename $(pwd))".dedup.bam \
  -o "$(basename $(pwd))"

# Outputs:
# "$(basename $(pwd))"_CpG.methylKit       CpG methylation in methylKit format
# "$(basename $(pwd))"_CHG.methylKit       Non-CG methylation (CHG)
# "$(basename $(pwd))"_CHH.methylKit       Non-CG methylation (CHH)

```

# 2. Model Construction

### **2.1 CpG Site Integration (methylKit Output → Merged Matrix)**

```R
############################################################
# 1. Merge CpG methylKit tables into one matrix
############################################################

library(dplyr)
library(data.table)

## 用户修改：存放 CpG.methylKit 文件的目录
cpg_dir <- "/home/gradethree/data/PTGDATA/PDATA/CpG/"

## 所有 methylKit CpG 文件（例如：sample1.CpG.methylKit）
cpg_files <- list.files(
  path       = cpg_dir,
  pattern    = "CpG\\.methylKit$",   # 更严谨的正则
  full.names = TRUE
)

stopifnot(length(cpg_files) > 0)

## 读取并提取 chrBase + 频率列，freqC 转为 0–1
cpg_list <- lapply(cpg_files, function(f) {
  df <- read.table(f, header = TRUE, check.names = FALSE)
  
  if (!"freqC" %in% colnames(df)) {
    stop("File ", f, " does not contain column 'freqC'")
  }
  
  df$freqC <- df$freqC / 100
  
  sample_name <- tools::file_path_sans_ext(basename(f))  # 去掉扩展名
  colname_freq <- paste0("freqC_", sample_name)
  names(df)[names(df) == "freqC"] <- colname_freq
  
  df[, c("chrBase", colname_freq)]
})

## 全外连接按照 chrBase 合并
merged_cpg <- Reduce(function(x, y) full_join(x, y, by = "chrBase"), cpg_list)

## 导出 TXT
output_txt <- file.path(cpg_dir, "merged_cpg_output.txt")

write.table(
  merged_cpg,
  file      = output_txt,
  sep       = "\t",
  row.names = FALSE,
  quote     = FALSE
)

message("Merged CpG table saved to: ", output_txt)

## 可选：读入再去除含 NA 行并导出 CSV
merged_cpg_dt <- fread(output_txt, sep = "\t", na.strings = "NA")
merged_cpg_noNA <- na.omit(merged_cpg_dt)

output_csv <- file.path(cpg_dir, "merged_cpg_output_noNA.csv")
fwrite(merged_cpg_noNA, output_csv)
message("NA-free CpG matrix saved to: ", output_csv)

```

### **2.2 Spearman Correlation between Sites and Age**

```R
############################################################
# 2. Per-CpG Spearman Correlation with Age
############################################################

library(readr)
library(dplyr)

## User input: CpG matrix after KNN imputation.
## Expected format:
##   - First row:    NA, age1, age2, ...
##   - First column: CpG_id, CpG1, CpG2, ...
##   - Matrix body:  beta or m-values
cpg_age_file <- "knn_imputed_filtered_no_na_cols.csv"

raw_mat <- read_csv(cpg_age_file, col_names = FALSE)

# 1) Extract CpG site names (first column, excluding header row)
locus_names <- raw_mat[[1]][-1]

# 2) Extract age values (first row, excluding CpG column)
ages <- as.numeric(as.vector(unlist(raw_mat[1, -1])))

if (any(is.na(ages))) {
  warning("Some ages could not be converted to numeric.")
}

# 3) Extract numeric matrix of methylation values
#    (remove first row and first column)
numeric_mat <- as.matrix(raw_mat[-1, -1])
mode(numeric_mat) <- "numeric"

# Validate consistency between names, matrix rows/columns, and ages
stopifnot(length(locus_names) == nrow(numeric_mat))
stopifnot(length(ages)       == ncol(numeric_mat))

## Compute Spearman correlation between each CpG and age
spearman_cor <- apply(
  numeric_mat,
  1,
  function(v) cor(ages, v, method = "spearman", use = "complete.obs")
)

# Construct results table
spearman_df <- data.frame(
  Locus     = locus_names,
  SpearmanR = spearman_cor,
  stringsAsFactors = FALSE
)

## Optional filtering, e.g., remove NA correlations
spearman_filtered <- spearman_df %>%
  filter(!is.na(SpearmanR))

# Save results
write.csv(
  spearman_df,
  "spearman_correlation_results_all_loci.csv",
  row.names = FALSE
)

write.csv(
  spearman_filtered,
  "spearman_correlation_results_filtered.csv",
  row.names = FALSE
)

message("Spearman correlation computed for ", nrow(spearman_df), " loci.")

```

### **2.3 Age Model Development**

```R
# =====================================================================
# Data Preprocessing and Model Training Pipeline
# =====================================================================

# -------------------------------#
# Step 1: Data Import and Split
# -------------------------------#

setwd("C:/Users/lenovo/Desktop/")
data <- read.csv("C:/Users/lenovo/Desktop/400-heterogenity.csv")

# Remove entries containing missing values
data <- na.omit(data)

# Randomly partition dataset into training (80%) and testing (20%) subsets
set.seed(88)
index <- sample(1:nrow(data), round(0.8 * nrow(data)))
train <- data[index, ]
test  <- data[-index, ]

# -------------------------------#
# Step 2: Numeric Conversion
# -------------------------------#

# Convert all variables to numeric format
train <- data.frame(apply(train, 2, as.numeric))
test  <- data.frame(apply(test, 2, as.numeric))

# =====================================================================
# Step 3 (Removed): Feature Screening Based on Spearman Correlation
# ---------------------------------------------------------------------
# No feature filtering is applied. All variables are retained for modeling.
# =====================================================================

# Remove response variable "age" from predictor list
predictor_names <- setdiff(names(train), "age")

# =====================================================================
# Step 4: LOOCV Hyperparameter Optimization for ML Models
# =====================================================================

library(caret)
library(randomForest)
library(e1071)
library(glmnet)
library(ggplot2)

# Define Leave-One-Out Cross-Validation scheme
train_control <- trainControl(method = "LOOCV")

# Hyperparameter grids for model tuning
grid_elastic <- expand.grid(alpha = 0:1, lambda = seq(0.001, 0.1, length = 10))
grid_svm     <- expand.grid(sigma = seq(0.001, 0.1, length = 10),
                            C = 2^(2:9))
grid_rf      <- expand.grid(mtry = 2:length(predictor_names))

# -------------------------------#
# Elastic Net Regression
# -------------------------------#
set.seed(88)
model_elastic <- train(
  age ~ ., data = train, method = "glmnet",
  preProcess = c("center", "scale"),
  tuneGrid = grid_elastic, trControl = train_control
)

# -------------------------------#
# Support Vector Machine (RBF Kernel)
# -------------------------------#
set.seed(88)
model_svm <- train(
  age ~ ., data = train, method = "svmRadial",
  preProcess = c("center", "scale"),
  tuneGrid = grid_svm, trControl = train_control
)

# -------------------------------#
# Random Forest
# -------------------------------#
set.seed(88)
model_rf <- train(
  age ~ ., data = train, method = "rf",
  preProcess = c("center", "scale"),
  ntree = 100, tuneGrid = grid_rf,
  trControl = train_control
)

# =====================================================================
# Step 5: Model Performance Evaluation
# =====================================================================

calculate_metrics <- function(model, dataset) {
  predictions <- predict(model, dataset)
  actual <- dataset$age
  
  mae  <- mean(abs(actual - predictions))
  rmse <- sqrt(mean((actual - predictions)^2))
  r2   <- cor(actual, predictions)^2
  
  return(data.frame(MAE = mae, RMSE = rmse, R2 = r2))
}

# Compute metrics in training and test sets
train_metrics_elastic <- calculate_metrics(model_elastic, train)
test_metrics_elastic  <- calculate_metrics(model_elastic, test)

train_metrics_svm <- calculate_metrics(model_svm, train)
test_metrics_svm  <- calculate_metrics(model_svm, test)

train_metrics_rf <- calculate_metrics(model_rf, train)
test_metrics_rf  <- calculate_metrics(model_rf, test)

# Combine metrics into a single table
results <- data.frame(
  Model = rep(c("Elastic Net", "SVM", "Random Forest"), each = 2),
  Dataset = rep(c("Train", "Test"), 3),
  rbind(
    train_metrics_elastic, test_metrics_elastic,
    train_metrics_svm, test_metrics_svm,
    train_metrics_rf, test_metrics_rf
  )
)

write.csv(results, "model_performance_metrics.csv", row.names = FALSE)

# =====================================================================
# Step 6: Export Optimal Hyperparameters
# =====================================================================

best_params <- data.frame(
  Model = c("Elastic Net", "SVM", "Random Forest"),
  Best_Parameters = I(list(
    model_elastic$bestTune,
    model_svm$bestTune,
    model_rf$bestTune
  ))
)

best_params$Best_Parameters <- sapply(
  best_params$Best_Parameters,
  function(x) paste(names(x), x, sep = "=", collapse = ", ")
)

write.csv(best_params, "best_hyperparameters.csv", row.names = FALSE)

# =====================================================================
# Step 7: Visualization of Prediction Performance
# =====================================================================

plot_and_save <- function(model, train, test, model_name) {
  predictions_train <- predict(model, train)
  predictions_test  <- predict(model, test)
  
  data_plot <- rbind(
    data.frame(Age_Actual = train$age, Age_Predicted = predictions_train, Set = "Train"),
    data.frame(Age_Actual = test$age,  Age_Predicted = predictions_test,  Set = "Test")
  )
  
  min_range <- min(c(data_plot$Age_Actual, data_plot$Age_Predicted))
  max_range <- max(c(data_plot$Age_Actual, data_plot$Age_Predicted))
  
  p <- ggplot(data_plot, aes(x = Age_Actual, y = Age_Predicted, color = Set)) +
    geom_point() +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
    xlim(min_range, max_range) + ylim(min_range, max_range) +
    labs(title = paste("Prediction Performance of", model_name),
         x = "Observed Age", y = "Predicted Age") +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      panel.border = element_rect(color = "black", fill = NA, size = 1)
    ) +
    scale_color_manual(values = c("Train" = "blue", "Test" = "red"))
  
  ggsave(
    filename = paste(model_name, "scatter_plot.png", sep = "_"),
    plot = p, width = 5, height = 5, dpi = 300
  )
}

plot_and_save(model_elastic, train, test, "Elastic_Net")
plot_and_save(model_svm,     train, test, "SVM")
plot_and_save(model_rf,      train, test, "Random_Forest")

```



# 3.Differential DNA methylation  

```r
###########################################################################
# Whole-Genome Bisulfite Sequencing (WGBS) Analysis Pipeline
# DMR identification (methylKit) + Gene Annotation (ChIPpeakAnno) + 
# Custom KEGG/GO Database Construction + Functional Enrichment
# SCI-standard methodological annotation version
###########################################################################

library(methylKit)
setwd("/home/gradethree/data/PTGDATA/chh/")

###############################################################################
# 1. Load methylation call files (methylKit format)
#-------------------------------------------------------------------------------
# Each methylKit file contains per-base methylation counts (mC, uC) for one sample.
# 'treatment' indicates group assignment for differential methylation testing:
#   1 = treatment group
#   0 = control group
#-------------------------------------------------------------------------------
###############################################################################

myobj = methRead(
  list(
    "/home/gradethree/data/PTGDATA/chh/p5-012_CHH.methylKit",
    "/home/gradethree/data/PTGDATA/chh/p182_CHH.methylKit",
    "/home/gradethree/data/PTGDATA/chh/p115_CHH.methylKit",
    "/home/gradethree/data/PTGDATA/chh/p15_CHH.methylKit",
    "/home/gradethree/data/PTGDATA/chh/p1136_CHH.methylKit"
  ),
  sample.id = list("p5-012","p182","p115","p15","p1136"),
  assembly  = "PanTig1.0",
  treatment = c(1,1,1,0,0),
  context   = "CpG"   # although file name says CHH, methylKit uses CpG/CHH/CHG context internally
)

###############################################################################
# 2. Filter low-coverage and extremely high-coverage (PCR bias) sites
#-------------------------------------------------------------------------------
# remove bases with coverage < 3 reads
# remove top 0.1% excessively covered sites to mitigate PCR artifacts
###############################################################################

filtered.myobj = filterByCoverage(
  myobj,
  lo.count = 3,
  lo.perc  = NULL,
  hi.count = NULL,
  hi.perc  = 99.9
)

###############################################################################
# 3. Unite methylation data across samples
#-------------------------------------------------------------------------------
# Only cytosines present in all samples are retained.
###############################################################################

meth = unite(filtered.myobj, destrand = FALSE)

###############################################################################
# 4. Identify differentially methylated cytosines (DMCs)
#-------------------------------------------------------------------------------
# Uses logistic regression with overdispersion correction.
# num.cores enables parallel computation.
###############################################################################

myDiff = calculateDiffMeth(meth, num.cores = 12)
write.csv(myDiff, "myDiff.csv")
write.csv(meth,  "meth.csv")

# Extract significant DMCs under three q-value cutoffs
myDiff0.01p = getMethylDiff(myDiff, difference=0, qvalue=0.01)
myDiff0.05p = getMethylDiff(myDiff, difference=0, qvalue=0.05)
myDiff0.10p = getMethylDiff(myDiff, difference=0, qvalue=0.10)

write.csv(myDiff0.01p, "myDiff0.01p.csv")
write.csv(myDiff0.05p, "myDiff0.05p.csv")
write.csv(myDiff0.10p, "myDiff0.10p.csv")

save.image("ptg5.RData")

###############################################################################
# 5. Genomic Annotation of DMRs
#-------------------------------------------------------------------------------
# Use ChIPpeakAnno + GenomicRanges to annotate DMRs relative to gene features
# using gene annotation (BED/GTF/GFF).
###############################################################################

setwd("E:/东北虎/结果/cpg")
dmrs <- read.csv("dmrs.csv", header = TRUE)

library(GenomicRanges)
library(ChIPpeakAnno)

# Load gene annotation in BED format
gene.obj = readTranscriptFeatures("E:/东北虎/结果/genes.bed")
annotation.obj = readTranscriptFeatures("E:/东北虎/结果/genes.bed", remove.unusual = FALSE)

# Annotate DMRs to promoter/exon/intron/TSS/etc.
diffAnn = annotateWithGeneParts(as(dmrs, "GRanges"), annotation.obj)

# Export TSS association annotation
write.csv(getAssociationWithTSS(diffAnn), "dmrs-anno.csv")

###############################################################################
# 6. Merge DMR coordinates with annotation results
###############################################################################

dmrs1 = dmrs
dmrs1$target.row = 1:nrow(dmrs1)
write.csv(dmrs1, "dmrs1.csv", row.names = FALSE)

data1 = read.csv("dmrs1.csv")
data2 = read.csv("dmrs-anno.csv")

merge_result = merge(data1, data2, by = "target.row")
write.csv(merge_result, "all-anno.csv", row.names = FALSE)

###############################################################################
# 7. Construct custom GO / KEGG annotation database using EggNOG-mapper output
###############################################################################

library(dplyr)
library(stringr)
library(jsonlite)
library(AnnotationForge)

options(stringsAsFactors = FALSE)

# Load EggNOG functional annotation result
emapper <- read.table(
  "C:/Users/lenovo/Desktop/out.emapper.annotations",
  header = TRUE,
  sep = "\t",
  quote = " ",
  fill  = TRUE
)

emapper[emapper == ""] <- NA

# Extract gene name table
gene_info <- emapper %>% 
  select(GID = query, GENENAME = Preferred_name) %>% 
  na.omit()

# Extract GO terms per gene
gos <- emapper %>% select(query, GOs) %>% na.omit()

gene2go = data.frame(GID = character(), GO = character(), EVIDENCE = character())

for (i in 1:nrow(gos)) {
  gid  <- gos$query[i]
  go_l <- unlist(strsplit(gos$GOs[i], ","))
  df_t <- data.frame(GID=gid, GO=go_l, EVIDENCE="IEA")
  gene2go <- rbind(gene2go, df_t)
}

gene2go <- na.omit(unique(gene2go))

# Extract KEGG KO terms
gene2ko <- emapper %>% select(GID=query, Ko=KEGG_ko) %>% na.omit()
gene2ko$Ko <- gsub("ko:", "", gene2ko$Ko)
gene2ko <- unique(gene2ko)

###############################################################################
# 8. Download KEGG hierarchy and build KO → Pathway mapping
###############################################################################

update_kegg <- function(json = "E:/东北虎/结果/ko00001.json") {

  pathway2name <- tibble(Pathway=character(), Name=character())
  ko2pathway   <- tibble(Ko=character(), Pathway=character())

  kegg <- fromJSON(json)

  for (a in seq_along(kegg$children$children)) {
    for (b in seq_along(kegg$children$children[[a]]$children)) {
      for (c in seq_along(kegg$children$children[[a]]$children[[b]]$children)) {

        p_info <- kegg$children$children[[a]]$children[[b]]$children[[c]]$name
        p_id   <- str_match(p_info, "ko[0-9]{5}")[1]
        p_name <- gsub(" \\[PATH:ko[0-9]{5}\\]", "", p_info)

        pathway2name <- rbind(pathway2name, tibble(Pathway=p_id, Name=p_name))

        kos <- str_match(
          kegg$children$children[[a]]$children[[b]]$children[[c]]$name,
          "K[0-9]+"
        )[,1]

        ko2pathway <- rbind(
          ko2pathway,
          tibble(Ko=kos, Pathway=rep(p_id, length(kos)))
        )
      }
    }
  }

  save(pathway2name, ko2pathway, file="kegg_info.RData")
}

update_kegg()
load("kegg_info.RData")

###############################################################################
# 9. Build gene → pathway mapping
###############################################################################

gene2pathway <- gene2ko %>%
  left_join(ko2pathway, by="Ko") %>%
  select(GID, Pathway) %>%
  na.omit() %>%
  distinct()

###############################################################################
# 10. Build custom organism annotation package
#      using AnnotationForge: org.Pamt.eg.db
###############################################################################

makeOrgPackage(
  gene_info = gene_info,
  go        = gene2go,
  ko        = gene2ko,
  pathway   = gene2pathway,
  version   = "1.0",
  maintainer = "wangwenhui <903503949@qq.com>",
  author     = "wangwenhui",
  outputDir  = "E:/东北虎/结果/mt",
  tax_id     = 74533,
  genus      = "Panthera tigris",
  species    = "amt",
  goTable    = "go"
)

install.packages("E:/东北虎/结果/mt/org.Pamt.eg.db", repos=NULL, type="source")
install.packages("E:/东北虎/结果/mt/TxDb.PTG.NCBI.PanTig2.0", repos=NULL, type="source")

library(org.Pamt.eg.db)

###############################################################################
# 11. Export KEGG background files for clusterProfiler
###############################################################################

pathway2name$Name <- gsub(" \\[BR:ko[0-9]{5}\\]", "", pathway2name$Name)
pathway2name <- na.omit(pathway2name)

pathway2gene <- gene2pathway[, c("Pathway","GID")]

write.table(pathway2name, "E:/东北虎/结果/mt/pathway2name", sep="\t", quote=FALSE, row.names=FALSE)
write.table(pathway2gene, "E:/东北虎/结果/mt/pathway2gene", sep="\t", quote=FALSE, row.names=FALSE)

###############################################################################
# 12. KEGG & GO Functional Enrichment (clusterProfiler)
###############################################################################

library(clusterProfiler)

gene_list <- read.csv("C:/Users/lenovo/Desktop/1.csv")$feature.name

pathway2gene <- read.table("E:/东北虎/结果/mt/pathway2gene", header=TRUE, sep="\t")
pathway2name <- read.table("E:/东北虎/结果/mt/pathway2name", header=TRUE, sep="\t")

# KEGG enrichment using custom organism
ekp2 <- enricher(
  gene_list,
  TERM2GENE = pathway2gene,
  TERM2NAME = pathway2name,
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  pAdjustMethod = "fdr"
)

dotplot(ekp2)

# GO enrichment using custom annotation package
ego2 <- enrichGO(
  gene = gene_list,
  OrgDb = org.Pamt.eg.db,
  keyType = "GID",
  ont = "ALL",
  pvalueCutoff = 1,
  qvalueCutoff = 1
)

dotplot(ego2)

###############################################################################
# 13. Export enrichment results
###############################################################################

write.csv(as.data.frame(ego2), "E:/东北虎/结果/mt/ego_results.csv", quote=FALSE)
write.csv(as.data.frame(ekp2), "E:/东北虎/结果/mt/ekp2_results.csv", quote=FALSE)
write.table(as.data.frame(ekp2), "E:/东北虎/结果/mt/ekp2_results.txt", quote=FALSE)

```

# 4.**Calculating Methylation Heterogeneity with Metheor**

## 4.1. Download and Installation (Software Setup)**

```
https://anaconda.org/dohlee/metheor/files
#download
tar -xvjf /home/gradethree/software/metheor-0.1.8-h3fd9d12_0.tar.bz2
```

## 4.2.**Calculating Methylation Heterogeneity 

```
#1.Epipolymorphism (PM) 
/home/gradethree/software/bin/metheor pm --input read_bismark_bt2.bam --output "$(basename $(pwd))".PM --min-depth 10 --min-qual 10

#2.Methylation entropy (ME) 
/home/gradethree/software/bin/metheor me --input read_bismark_bt2.bam --output "$(basename $(pwd))".ME --min-depth 10 --min-qual 10 

#3.Fraction of discordant read pairs (FDRP)
/home/gradethree/software/bin/metheor fdrp --input read_bismark_bt2.bam --output "$(basename $(pwd))".FDRP --min-qual 10 --max-depth 40 --min-overlap 35

#4.Quantative fraction of discordant read pairs (qFDRP)
/home/gradethree/software/bin/metheor qfdrp --input read_bismark_bt2.bam --output "$(basename $(pwd))".qFDRP --min-qual 10 --max-depth 40 --min-overlap 35
```



