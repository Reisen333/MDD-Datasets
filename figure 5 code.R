#validation cohort data preprocessing
data <- read.delim("C:/R/Rworking/抑郁症数据/TR202509281050J5EB/input/4_expression/4.1_expression/Expression_with_annotation_fpkm.xls", row.names = 1, sep = '\t', check.names = FALSE)
library(dplyr)
library(tibble)
processed_data_dplyr <- data %>%
  rownames_to_column("EnsemblID") %>%
  select(EnsemblID, Name, contains(":read count")) %>%
  mutate(Gene = ifelse(is.na(Name) | Name == "" | Name == "-", EnsemblID, Name)) %>%
  group_by(Gene) %>%
  summarise(across(where(is.numeric), mean), .groups = 'drop') %>%
  mutate(across(where(is.numeric), round)) %>%
  column_to_rownames("Gene") %>%
  rename_with(~gsub(":read count", "", .x), contains(":read count"))
head(processed_data_dplyr)
#DEG analysis
library(DESeq2)
count_data <- as.matrix(round(processed_data_dplyr))
head(count_data)
sample_names <- colnames(count_data)
sample_groups <- gsub("_.*", "", sample_names)
colData <- data.frame(
  row.names = sample_names,
  condition = factor(sample_groups))
print(colData)
all(colnames(count_data) == rownames(colData))
dds <- DESeqDataSetFromMatrix(
  countData = count_data,colData = colData, design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "MDD", "HC"))
head(res)
res_df <- as.data.frame(res)
pvalue_threshold <- 0.05  
log2fc_threshold <- log2(1.1)
significant_genes_pvalue <- subset(
  res_df, !is.na(pvalue) & pvalue < pvalue_threshold & abs(log2FoldChange) > log2fc_threshold)
upregulated_genes <- subset(significant_genes_pvalue, log2FoldChange > 0)
downregulated_genes <- subset(significant_genes_pvalue, log2FoldChange < 0)


#figure 5B violin plot
#need to run the "preprocessing of sc-RNA data" part of the code in "figure 2 code"
my_colors <- c(
  "AST" = "#9999FF", 
  "EXN" = "#39c5bb", 
  "INH" = "#2A9D8E", 
  "INT" = "#2A9D8E",
  "MIC" = "#497cc2", 
  "OLI" = "#e50f4b",
  "OPC" = "#ff8800")
bulk_up_genes <- rownames(upregulated_genes)
bulk_down_genes <- rownames(downregulated_genes)
#create enrichment scoring function
run_seurat_enrichment <- function(seurat_obj, up_genes, down_genes, cell_type_col, dataset_name, color_palette) {
  genes_in_obj <- rownames(seurat_obj)
  up_genes_in_obj <- intersect(up_genes, genes_in_obj)
  down_genes_in_obj <- intersect(down_genes, genes_in_obj)
  seurat_obj <- AddModuleScore(
    object = seurat_obj,
    features = list(up_genes_in_obj),
    name = "UP_Score")
  seurat_obj <- AddModuleScore(
    object = seurat_obj,
    features = list(down_genes_in_obj),
    name = "DOWN_Score")
  up_medians <- tapply(seurat_obj[["UP_Score1"]][,1], seurat_obj[[cell_type_col]], median)
  up_sorted_levels <- names(sort(up_medians, decreasing = TRUE))
  seurat_obj$temp_sorted_up <- factor(seurat_obj[[cell_type_col]][,1], levels = up_sorted_levels)
  down_medians <- tapply(seurat_obj[["DOWN_Score1"]][,1], seurat_obj[[cell_type_col]], median)
  down_sorted_levels <- names(sort(down_medians, decreasing = TRUE))
  seurat_obj$temp_sorted_down <- factor(seurat_obj[[cell_type_col]][,1], levels = down_sorted_levels)
  p_up <- VlnPlot(
    object = seurat_obj,
    features = "UP_Score1",
    group.by = "temp_sorted_up",
    cols = color_palette, 
    pt.size = 0) +
    geom_boxplot(width=0.1, fill="white", outlier.shape = NA) +
    labs(title = paste("Up-regulated Genes Score in", dataset_name),
         y = "Enrichment Score", x = "Cell Type") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "none")
  p_down <- VlnPlot(
    object = seurat_obj,
    features = "DOWN_Score1",
    group.by = "temp_sorted_down",
    cols = my_colors,
    pt.size = 0) + 
    geom_boxplot(width=0.1, fill="white", outlier.shape = NA) +
    labs(title = paste("Down-regulated Genes Score in", dataset_name),
         y = "Enrichment Score", 
         x = "Cell Type") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "none")
  return(list(plot_up = p_up, plot_down = p_down))}
#execute function
mdd_plots <- run_seurat_enrichment( 
  seurat_obj = MDD,
  up_genes = bulk_up_genes,
  down_genes = bulk_down_genes,
  cell_type_col = "cell_type_simplified",
  dataset_name = "Human Data",
  color_palette = my_colors) 
yiyv_plots <- run_seurat_enrichment(
  seurat_obj = yiyv,
  up_genes = bulk_up_genes,
  down_genes = bulk_down_genes,
  cell_type_col = "cell_type",
  dataset_name = "Monkey Data",
  color_palette = my_colors)
print(mdd_plots$plot_up | mdd_plots$plot_down)
print(yiyv_plots$plot_up | yiyv_plots$plot_down)


#figure 5C bubble plot
library(dplyr)
library(ggplot2)
library(forcats)
library(readr)
library(patchwork)
pathway <- read_csv("验证实验通路富集结果.csv") %>% mutate(method = "验证实验")
pathway <- pathway %>%
  mutate(database = if_else(source %in% c("GO:BP", "GO:MF", "GO:CC"), "GO", source))
significant_results <- pathway %>%
  filter(adjusted_p_value < 0.05)
top_n_value <- 20#top20
top_pathways_data <- significant_results %>%
  group_by(database) %>%
  top_n(top_n_value, wt = negative_log10_of_adjusted_p_value) %>%
  ungroup()
db_levels <- c("GO", "KEGG", "REAC")
plot_list <- list()
for (db in db_levels) {
  local_data <- top_pathways_data %>%
    filter(database == db)
  if(nrow(local_data) == 0) next
  local_data <- local_data %>%
    arrange(intersection_size) %>%
    mutate(term_name = fct_inorder(term_name))
  p <- ggplot(local_data, aes(x = intersection_size, y = term_name, 
                              color = negative_log10_of_adjusted_p_value,
                              size = intersection_size)) +
    geom_point(alpha = 0.8) +
    scale_color_gradient(
      low = "#497cc2", high = "#e50f4b", 
      name = "-log10(P.adj)") +
    scale_size_continuous(range = c(3, 10), name = "Gene Count") +
    theme_bw() +
    theme(axis.text.y = element_text(size = 10),
          axis.text.x = element_text(size = 10),
          axis.title.y = element_blank(), 
          panel.grid.major.y = element_line(colour = "grey90", linetype = "dashed"),
          panel.grid.major.x = element_line(colour = "grey95"),
          panel.grid.minor = element_blank(),
          plot.title = element_text(size = 12, face = "bold", hjust = 1)) +
    labs(x = NULL, title = db)
  plot_list[[db]] <- p}
final_plot <- wrap_plots(plot_list, ncol = 1) + 
  plot_layout(guides = "collect") + 
  plot_annotation(title = paste0("Top ", top_n_value, " Enriched Pathways"),
                  theme = theme(plot.title = element_text(size = 14, hjust = 0.5))) &
  theme(plot.margin = margin(5, 5, 5, 5))
last_db <- names(plot_list)[length(plot_list)]
plot_list[[last_db]] <- plot_list[[last_db]] + labs(x = "Gene Count (Intersection Size)")
final_plot <- wrap_plots(plot_list, ncol = 1) + 
  plot_layout(guides = "collect") +
  plot_annotation(title = paste0("Top ", top_n_value, " Enriched Pathways"))
print(final_plot)


#figure 5D bar plot
library(ggplot2)
library(tidyr)
library(dplyr)
library(tibble)
library(ggpubr)
mdd_samples_to_keep <- c("MDD_1", "MDD_2", "MDD_4", "MDD_6")
hc_samples_to_keep <- c("HC_1", "HC_2", "HC_3")
all_samples_to_keep <- c(mdd_samples_to_keep, hc_samples_to_keep)
normalized_counts <- counts(dds, normalized = TRUE)
normalized_counts_subset <- normalized_counts[, all_samples_to_keep]
target_genes <- c("ANO10", "HK2", "CCDC50")
plot_data_subset <- as.data.frame(normalized_counts_subset) %>%
  rownames_to_column("Gene") %>%
  filter(Gene %in% target_genes) %>%
  pivot_longer(-Gene, names_to = "Sample", values_to = "Expression") %>%
  mutate(condition = factor(ifelse(grepl("MDD", Sample), "MDD", "HC"), levels = c("HC", "MDD")))
head(plot_data_subset)
ggplot(plot_data_subset, aes(x = condition, y = Expression, fill = condition)) +
  geom_rect(data = . %>% distinct(condition),
            aes(xmin = as.numeric(condition) - 0.5,
                xmax = as.numeric(condition) + 0.5,
                ymin = -Inf,ymax = Inf,fill = condition),
            alpha = 0.2, 
            inherit.aes = FALSE) + 
  geom_violin(trim = FALSE, alpha = 0.7) + 
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  facet_wrap(~ Gene, scales = "free_y") +
  labs(title = "Gene Expression in MDD vs HC Subgroups",
       x = "Group",
       y = "Normalized Expression Count") +
  scale_fill_manual(values = c("MDD" = "#e50f4b", "HC" = "#497cc2")) + 
  theme_bw() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        strip.background = element_blank(), 
        strip.text = element_text(face = "bold", size = 12))


#figure 5E bar plot
library(readr)
library(dplyr)
library(ggplot2)
library(ggpubr)
samples_to_include <- c(
  "MDD_1", "MDD_2", "MDD_4", "MDD_6",  
  "HC_1", "HC_2", "HC_3" )              
calibration_method <- "mean" 
control_group_name <- "HC"
calibrator_sample_id <- "HC_1"
data_dct <- read_csv("qPCR_delta_ct.csv")
data_filtered <- data_dct %>%
  filter(Group1 %in% samples_to_include)
if (calibration_method == "mean") {
  calibrator_dcts <- data_filtered %>%
    filter(Group == control_group_name) %>%
    group_by(Gene) %>%
    summarise(calibrator_val = mean(delta_Ct))
  plot_title <- paste(control_group_name)} else if (calibration_method == "single") {
    calibrator_dcts <- data_filtered %>%
      filter(Group1 == calibrator_sample_id) %>%
      select(Gene, calibrator_val = delta_Ct)
    plot_title <- paste(calibrator_sample_id)} else {
      stop("WARNING")}
print(calibrator_dcts)
#calculate ΔΔCt and relative expression levels
data_recalculated <- data_filtered %>%
  left_join(calibrator_dcts, by = "Gene") %>%
  mutate(delta_delta_ct = delta_Ct - calibrator_val,
         relative_expression = 2^(-delta_delta_ct))
summary_data <- data_recalculated %>%
  group_by(Group, Gene) %>%
  summarise(N = n(),
            mean_expression = mean(relative_expression),
            sem = sd(relative_expression) / sqrt(N),.groups = 'drop')
summary_data$Group <- factor(summary_data$Group, levels = c("HC", "MDD"))
data_recalculated$Group <- factor(data_recalculated$Group, levels = c("HC", "MDD"))
group_colors <- c("HC" = "#497cc2", "MDD" = "#e50f4b")
final_plot <- ggplot(data = summary_data, 
                     aes(x = Gene, y = mean_expression, fill = Group)) +
  geom_bar(stat = "identity",
           position = position_dodge(0.8),
           width = 0.7, color = "black", 
           linewidth = 0.5) +
  geom_errorbar(aes(ymin = mean_expression - sem, ymax = mean_expression + sem),
                position = position_dodge(0.8),
                width = 0.25,linewidth = 0.8) +
  stat_compare_means(data = data_recalculated,
                     aes(y = relative_expression, group = Group),
                     label = "p.signif",method = "t.test",
                     hide.ns = FALSE) +
  scale_fill_manual(values = group_colors) +
  labs(title = plot_title,x = "Gene",
       y = expression("Relative Expression (2"^-Delta*Delta*C[t]*")"),fill = "Group") +
  theme_classic(base_size = 14) +
  theme( plot.title = element_text(hjust = 0.5, face = "bold"),
         axis.text = element_text(color = "black", size = 12),
         axis.title = element_text(face = "bold"),
         legend.position = "top")
print(final_plot)


#figure 5F box plot and bar plot
library(Matrix)
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

setwd("C:/R/Rworking/抑郁症数据/GSE213982")

counts <- readMM("GSE213982_combined_counts_matrix.mtx.gz")

genes <- read.csv("GSE213982_combined_counts_matrix_genes_rows.csv.gz", header = TRUE)
cells <- read.csv("GSE213982_combined_counts_matrix_cells_columns.csv.gz", header = TRUE)

rownames(counts) <- genes$x
colnames(counts) <- cells$x

cell_meta <- data.frame(barcode = colnames(counts), stringsAsFactors = FALSE)
parts <- strsplit(cell_meta$barcode, ".", fixed = TRUE)
cell_meta$sample <- vapply(parts, `[`, character(1), 1)
cell_meta$cell_type <- vapply(parts, `[`, character(1), 3)
cell_meta$cell_subtype <- vapply(parts, `[`, character(1), 4)

cond <- read.csv("sample_condition.csv", stringsAsFactors = FALSE)
cond$group <- ifelse(cond$group == "Case", "MDD", "Control")
keep <- cell_meta$sample %in% cond$sample
counts <- counts[, keep]
cell_meta <- cell_meta[keep, ]
cell_meta <- left_join(cell_meta, cond, by = "sample")
rownames(cell_meta) <- colnames(counts)

sce <- CreateSeuratObject(counts = counts, meta.data = cell_meta,
                          min.cells = 3, min.features = 100)
sce[["percent.mt"]] <- PercentageFeatureSet(sce, pattern = "^MT-")
sce <- subset(sce, subset = percent.mt < 5)
sce <- NormalizeData(sce)

saveRDS(sce, file = "GSE213982_seurat.rds")

sce <- readRDS("GSE213982_seurat.rds")
target <- c("ANO10", "HK2", "CCDC50")
expr <- GetAssayData(sce, assay = "RNA", layer = "data")
mat <- as.matrix(expr[target, , drop = FALSE])

df <- data.frame(sample = sce$sample, group = sce$group, cell_type = sce$cell_type,
                 t(mat), check.names = FALSE)

pb_all <- do.call(rbind, lapply(target, function(g) {
  pb <- tapply(df[, g], df$sample, mean)
  grp <- tapply(df$group, df$sample, unique)
  grp <- grp[names(pb)]
  data.frame(sample = names(pb), group = grp, gene = g, pseudobulk_mean = as.numeric(pb))
}))
write.csv(pb_all, "GSE213982_三基因_pseudobulk.csv", row.names = FALSE)

pb_ct <- do.call(rbind, lapply(target, function(g) {
  do.call(rbind, lapply(unique(df$cell_type), function(ct) {
    d <- df[df$cell_type == ct, ]
    pb <- tapply(d[, g], d$sample, mean)
    grp <- tapply(d$group, d$sample, unique)
    grp <- grp[names(pb)]
    data.frame(sample = names(pb), group = grp, cell_type = ct, gene = g,
               pseudobulk_mean = as.numeric(pb))
  }))
}))
write.csv(pb_ct, "GSE213982_三基因_pseudobulk_ct.csv", row.names = FALSE)

fc <- do.call(rbind, lapply(target, function(g) {
  do.call(rbind, lapply(unique(df$cell_type), function(ct) {
    d <- pb_ct[pb_ct$gene == g & pb_ct$cell_type == ct, ]
    m_ctrl <- mean(d$pseudobulk_mean[d$group == "Control"])
    m_mdd <- mean(d$pseudobulk_mean[d$group == "MDD"])
    data.frame(gene = g, cell_type = ct,
               log2FC = log2((m_mdd + 0.001) / (m_ctrl + 0.001)),
               FC = (m_mdd + 0.001) / (m_ctrl + 0.001))
  }))
}))
write.csv(fc, "GSE213982_三基因_log2FC.csv", row.names = FALSE)

utf8_path <- function(x) {
  y <- iconv(x, from = "UTF-8", to = "UTF-8")
  if (is.na(y)) {
    stop("Cannot encode path as UTF-8: ", x)
  }
  y
}

data_dir <- utf8_path("C:/R/Rworking/抑郁症数据/GSE213982/废弃文件")

pb_file <- utf8_path(file.path(data_dir, "GSE213~2.CSV"))
fc_file <- utf8_path(file.path(data_dir, "GSE213~1.CSV"))

pb <- read.csv(pb_file, check.names = FALSE)
fc <- read.csv(fc_file, check.names = FALSE)

ct_order <- c("ExN", "InN", "Oli", "Ast", "Mic", "OPC", "End", "Mix")
group_order <- c("Control", "MDD")
condition_palette <- c("Control" = "#497cc2", "MDD" = "#e50f4b")
direction_palette <- c(
  "up in MDD" = "#e50f4b",
  "down in MDD" = "#497cc2"
)

pb_hk2 <- pb %>%
  filter(gene == "HK2") %>%
  mutate(
    group = factor(group, levels = group_order),
    pseudobulk_mean = as.numeric(pseudobulk_mean)
  )

wilcox_p <- wilcox.test(
  pseudobulk_mean ~ group,
  data = pb_hk2,
  exact = FALSE
)$p.value

y_range <- range(pb_hk2$pseudobulk_mean, na.rm = TRUE)
y_span <- diff(y_range)
if (!is.finite(y_span) || y_span == 0) {
  y_span <- max(abs(y_range), 1)
}
p_label_y <- y_range[2] + 0.12 * y_span

p_box_hk2 <- ggplot(
  pb_hk2,
  aes(x = group, y = pseudobulk_mean, fill = group)
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.9
  ) +
  annotate(
    "text",
    x = 1.5,
    y = p_label_y,
    label = paste0("Wilcoxon p = ", format.pval(
      wilcox_p,
      digits = 3,
      eps = 1e-3
    )),
    size = 3.8
  ) +
  scale_fill_manual(values = condition_palette) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.22))
  ) +
  labs(
    title = "HK2 expression",
    x = "Group",
    y = "Pseudobulk mean (normalized RNA)"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none"
  )

fc_hk2 <- fc %>%
  filter(gene == "HK2") %>%
  mutate(
    cell_type = factor(cell_type, levels = ct_order),
    log2FC = as.numeric(log2FC),
    direction = ifelse(log2FC >= 0, "up in MDD", "down in MDD")
  ) %>%
  arrange(cell_type)

p_fc_hk2 <- ggplot(
  fc_hk2,
  aes(x = cell_type, y = log2FC, fill = direction)
) +
  geom_col(width = 0.7, alpha = 0.9) +
  geom_text(
    data = fc_hk2 %>% filter(log2FC >= 0),
    aes(label = sprintf("%.2f", log2FC)),
    vjust = -0.35,
    size = 3.3
  ) +
  geom_text(
    data = fc_hk2 %>% filter(log2FC < 0),
    aes(label = sprintf("%.2f", log2FC)),
    vjust = 1.25,
    size = 3.3
  ) +
  geom_hline(yintercept = 0, linewidth = 0.5) +
  scale_fill_manual(values = direction_palette) +
  scale_y_continuous(
    expand = expansion(mult = c(0.12, 0.18))
  ) +
  labs(
    title = "HK2 log2FC by cell type",
    x = "Cell type",
    y = "log2(MDD / Control)"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

p_combined <- (p_box_hk2 | p_fc_hk2) +
  plot_annotation(tag_levels = "A")

print(p_combined)
