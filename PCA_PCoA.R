# =========================
# 0. 加载包
# =========================
library(ggplot2)
library(dplyr)
library(ggpubr)
library(reshape2)

# =========================
# 1. 读取数据
# =========================

df <- read.csv("//filer-5/user/tan/evolution/crp/new/alphafold_barley/crp_structural_dist_matrix.csv", header = TRUE)

# 距离矩阵
dist_mat_raw <- df
rownames(dist_mat_raw) <- dist_mat_raw[,1]
dist_mat <- as.matrix(dist_mat_raw[,-1])

# meta
meta_data <- read.csv("//filer-5/user/tan/evolution/crp/new/alphafold_barley/mds/meta.tsv", sep = "\t")

# =========================
# 2. 数据对齐
# =========================

target_ids <- rownames(dist_mat)
meta_data_ordered <- meta_data[match(target_ids, meta_data$Row.Labels), ]

stopifnot(identical(target_ids, meta_data_ordered$Row.Labels))

# 删除异常点
bad_id <- "13894_0_001231___cropped_35_135"

keep_idx <- target_ids != bad_id

dist_mat_clean <- dist_mat[keep_idx, keep_idx]
meta_clean <- meta_data_ordered[keep_idx, ]

stopifnot(identical(rownames(dist_mat_clean), meta_clean$Row.Labels))

# =========================
# 3. 距离 / 相似度矩阵
# =========================

tm_sim_mat <- 1 - dist_mat_clean
dist_matrix <- 1 - tm_sim_mat   # = 原始 distance

dist_matrix[is.na(dist_matrix)] <- 1
diag(dist_matrix) <- 0

# =========================
# 4. PCoA (cmdscale)
# =========================

dist_obj <- as.dist(dist_matrix)

pcoa_res <- cmdscale(dist_obj, k = 2, eig = TRUE)

pcoa_df <- data.frame(
  ID = rownames(dist_matrix),
  PC1 = pcoa_res$points[,1],
  PC2 = pcoa_res$points[,2]
)

plot_data <- left_join(pcoa_df, meta_clean, by = c("ID" = "Row.Labels"))

# =========================
# 5. PCoA 可视化
# =========================

p_pcoa <- ggplot(plot_data, aes(PC1, PC2, color = bigfamily)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c(
    "Emerging_families" = "#e7b800",
    "Major_Superfamilies" = "#e64b35",
    "Sub_families" = "#4dbbd5"
  )) +
  theme_bw(base_size = 14) +
  labs(title = "PCoA of Protein Structural Space")

print(p_pcoa)

# =========================
# 6. Global centrality（核心）
# =========================

ef_idx <- plot_data$bigfamily == "Emerging_families"

plot_data$global_dist <- rowMeans(dist_matrix[, ef_idx], na.rm = TRUE)

# 统计
print(aggregate(global_dist ~ bigfamily, plot_data, mean))

# 可视化
p_global <- ggplot(plot_data, aes(bigfamily, global_dist, fill = bigfamily)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.1, fill = "white") +
  stat_compare_means(method = "wilcox.test") +
  scale_fill_manual(values = c(
    "Emerging_families" = "#e7b800",
    "Major_Superfamilies" = "#e64b35",
    "Sub_families" = "#4dbbd5"
  )) +
  theme_bw(base_size = 14) +
  labs(title = "Global Structural Centrality",
       y = "Mean Distance to EF",
       x = "")

print(p_global)

# =========================
# 7. 组间距离 heatmap
# =========================

get_group_dist <- function(g1, g2) {
  idx1 <- plot_data$bigfamily == g1
  idx2 <- plot_data$bigfamily == g2
  mean(dist_matrix[idx1, idx2], na.rm = TRUE)
}

groups <- unique(plot_data$bigfamily)

res <- expand.grid(groups, groups)
res$dist <- mapply(get_group_dist, res$Var1, res$Var2)

res_mat <- acast(res, Var1 ~ Var2, value.var = "dist")
res_df <- melt(res_mat)

p_heatmap <- ggplot(res_df, aes(Var1, Var2, fill = value)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(value, 3))) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B") +
  coord_fixed() +
  theme_minimal(base_size = 14) +
  labs(title = "Inter-family Structural Distance")

print(p_heatmap)

# =========================
# 8. Scree plot（解释PC）
# =========================

eig <- pcoa_res$eig
eig_pos <- eig[eig > 0]
var_exp <- eig_pos / sum(eig_pos) * 100

scree_data <- data.frame(
  PC = 1:length(var_exp),
  Variance = var_exp
)

p_scree <- ggplot(scree_data[1:20,], aes(factor(PC), Variance)) +
  geom_col(fill = "steelblue") +
  geom_line(group = 1, color = "red") +
  geom_point(color = "red") +
  theme_bw() +
  labs(title = "Scree Plot",
       x = "PCo",
       y = "% Variance")

print(p_scree)

# =========================
# 9. PCA（用于对比UMAP/PCoA）
# =========================


library(ggplot2)
library(dplyr)

# 1. 读入 Python 算好的 PCA 结果
pca_data <- read.csv("U:/project/evolution_of_CRP_new/3.Cluster_Feature/protein_pca_results.csv")

# 2. 读入你的表型/分组数据 (假设你有一个样本注释表 metadata.csv，里面包含 Protein_ID 和 Group 列)
metadata <- read.csv("clipboard",sep = "\t")
pca_data <- left_join(pca_data, metadata, by = "Protein_ID")

# 3. 绘图 (请根据 Python 打印出的实际方差修改下面的 12.3% 和 8.5%)
ggplot(pca_data, aes(x = PC1, y = PC2, color = bigfamily)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c(
    "Emerging_families" = "#e7b800",
    "Major_Superfamilies" = "#e64b35",
    "Sub_families" = "#4dbbd5"
  )) +
  labs(
    x = "PC1 (11.34%)", 
    y = "PC2 (7.84%)",
    title = "PCA Landscape of Protein Embeddings"
  ) +
  theme_bw() +
  theme(
    text = element_text(face = "bold", size = 12),
    plot.title = element_text(hjust = 0.5, size = 14)
  )













library(ggplot2)
library(dplyr)

# 1. 拆分数据：背景点（普通点）和最上层的高亮点
bg_data <- pca_data

# 过滤出需要置顶高亮的 3 个 type
top_data <- pca_data %>% 
  filter(type %in% c("PNI1", "CRP", "CGRP"))

# 2. 开始分层绘图
ggplot() +
  # 【图层 1：底层背景】画所有的点，保持原本的 bigfamily 颜色映射
  geom_point(data = bg_data, aes(x = PC1, y = PC2, color = bigfamily), 
             alpha = 0.5, size = 1.5) +
  
  # 配置背景大面积点的颜色
  scale_color_manual(values = c(
    "Emerging_families"   = "#e7b800",
    "Major_Superfamilies" = "#e64b35",
    "Sub_families"        = "#4dbbd5"
  )) +
  
  # 新型特殊机制：允许同一张图里同时存在 color 映射和 fill 映射
  ggnewscale::new_scale_color() + 
  
  # 【图层 2：顶层高亮】因为代码写在后面，它会强制覆盖在最上层
  # shape = 21 允许我们同时定义黑色边框（color="black"）和彩色填充（aes(fill=type)）
  geom_point(data = top_data, aes(x = PC1, y = PC2, fill = type), 
             shape = 21, color = "black", stroke = 0.8, alpha = 0.9, size = 2) +
  
  # 配置最顶层高亮点的填充颜色
  scale_fill_manual(values = c(
    "PNI1"   = "#ff00ff",   # 荧光洋红
    "CRP" = "#00ffff",   # 亮青色
    "CGRP"     = "#00ff00"    # 纯绿色
  )) +
  
  labs(
    x = "PC1 (11.34%)", 
    y = "PC2 (7.84%)",
    title = "PCA Landscape with Highlighted Protein Types",
    color = "Big Taxonomy Families",
    fill = "Highlighted Target Types"
  ) +
  theme_bw(base_size = 14) +
  labs(title = "PCoA of Protein Structural Space")
