library(umap)
library(dplyr)
library(ggplot2)

# =========================
# 1. 读取数据
# =========================

df <- read.csv("//filer-5/user/tan/evolution/crp/new/alphafold_barley/crp_structural_dist_matrix.csv")

rownames(df) <- df[,1]
dist_mat <- as.matrix(df[,-1])

meta_data <- read.csv("clipboard", sep = "\t")


# =========================
# 2. UMAP
# =========================

set.seed(100)

config <- umap.defaults
config$n_neighbors <- 30
config$min_dist <- 0.5
config$input <- "dist"   

umap_res <- umap(dist_mat, config = config)

plot_data <- data.frame(
  ID = rownames(dist_mat),
  U1 = umap_res$layout[,1],
  U2 = umap_res$layout[,2]
) %>%
  left_join(meta_data, by = c("ID" = "Row.Labels"))

cols <- c(
  "Emerging_families" = "#e7b800",
  "Major_Superfamilies" = "#e64b35",
  "Sub_families" = "#4dbbd5"
)

p_umap <- ggplot(plot_data, aes(U1, U2, color = bigfamily)) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = cols) +
  theme_bw(base_size = 14) +
  labs(
    title = "UMAP of Protein Structural Space",
    subtitle = "Based on pairwise TM-score distance",
    x = "UMAP1",
    y = "UMAP2"
  )

print(p_umap)

# region zoom
library(ggplot2)
library(ggforce)
library(ggrepel)

# 1. 定义包含多个的目标类型
target_type <- c("PNI1", "CRP")

# 2. 筛选高亮点
highlight_point <- subset(plot_data, !is.na(type) & type %in% target_type)

# 3. 💡 核心：根据进化树颜色精准定义颜色向量
# PNI1 为绿色（参考图片中的嫩绿/草绿色），CRP 为蓝色（参考图片中的 InterT 亮蓝色）
tree_cols <- c("PNI1" = "#7CD800", "CRP" = "#1C86EE")

# 4. 开始绘图
p_umap_zoom <- ggplot(plot_data, aes(U1, U2, color = Taxonomic.Distribution)) +
  geom_point(alpha = 0.6, size = 1.2) +
  #scale_color_manual(values = cols) + # 全局 bigfamily 的配色保持不变
  scale_color_manual(values = c("Brassicaceae specific" = "red3","Poaceae specific" = "green4",
                                "Common or Other species specific" = "grey80")) + # 全局 bigfamily 的配色保持不变
  
  # 5. 叠加高亮圆点
  geom_point(
    data = highlight_point,
    aes(x = U1, y = U2, fill = type), # 映射到 fill 属性
    size = 4,
    shape = 21,                      # 使用带边框的圆点
    color = "black",                 # 黑色边框，让绿点和蓝点在底色中极度醒目
    stroke = 0.8,                     
    inherit.aes = FALSE 
  ) +
  
  # 💡 新增：手动控制高亮点的填充颜色，完美呼应系统发育树
  scale_fill_manual(values = tree_cols) +
  
  # 6. 加上加粗斜体的基因标签 (如 PNI1 等)
#  geom_text_repel(
#    data = highlight_point,
#    aes(x = U1, y = U2, label = Row),
#    color = "black",          
#    size = 4.5,               
#    fontface = "bold.italic", 
#    box.padding = 0.8,        
#    point.padding = 0.5,      
#    segment.color = "grey30", 
#    segment.linewidth = 0.5,  
#    inherit.aes = FALSE       
#  ) +
  theme_bw(base_size = 14,base_line_size = 1,base_rect_size = 1) +
  labs(
    title = "UMAP of Protein Structural Space",
    subtitle = "Zoomed into PNI1 (Green) & CRP/InterT (Blue) structural clusters",
    x = "UMAP1",
    y = "UMAP2"
  ) +
  
  # 7. 联合放大这两个类型所在的区域
  facet_zoom(xy = type %in% target_type, zoom.size = 1) + 
  theme(zoom.area = element_rect(color = "black", fill = "gray98"))

print(p_umap_zoom)

# get nearby ID
library(dplyr)

# 1. 设定你指定的中心点（这里以你的核心突变体 PNI1 为例）
# 也可以直接指定某个 ID，例如: target_id <- "101020_0_00140a___cropped_41_123"
target_label <- "4565_0_003e42___cropped_204_252"
target_id <- "4565_0_003e42___cropped_204_252"
# 2. 获取这个中心点的 UMAP 坐标
center_point <- plot_data %>% 
  filter(ID == target_id) # 如果是用ID找，改成 filter(ID == target_id)

# 安全检查：确保能找到这个中心点
if (nrow(center_point) == 0) {
  stop("未在数据中找到指定的点，请检查名称是否正确！")
}

# 提取中心点的坐标
x_center <- center_point$U1[1]
y_center <- center_point$U2[1]

# 3. 计算所有点到该中心点的欧氏距离，并筛选出最近的 10 个点
# 距离公式：$$d = \sqrt{(U1_i - U1_{center})^2 + (U2_i - U2_{center})^2}$$
nearest_10 <- plot_data %>%
  # 排除中心点自身（如果你想在结果里包含它，可以删掉这行 filter）
  filter(label != target_label | is.na(label)) %>% 
  # 计算距离
  mutate(
    distance = sqrt((U1 - x_center)^2 + (U2 - y_center)^2)
  ) %>%
  # 按距离从小到大排序
  arrange(distance) %>%
  # 取前 10 行
  slice_head(n = 50)

# 4. 打印这 10 个点的 ID 及其空间信息
print(nearest_10 %>% select(ID, label, type, bigfamily, distance, Taxonomic.Distribution))





library(ggplot2)
library(ggrepel) # 强烈推荐引入这个包，防止文字直接死死压在绿色点上

# ==========================================
# 0. 在作图前，先把有特殊 label 的那个核心点单独捞出来
# ==========================================
highlight_point <- subset(plot_data, !is.na(label) & label != "")

# ==========================================
# 1. 开始绘图
# ==========================================
p_umap <- ggplot(plot_data, aes(U1, U2, color = bigfamily)) +
  
  # 【底层】全量 5.8w 个背景点
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = cols) +
  
  # 【中层】叠加：专门把那个特殊点再次画一遍，强制赋予纯正的“绿色”，尺寸放大到 4
  # 这样做能确保这个绿色点绝对不会被背后密密麻麻的背景点吃掉
  geom_point(
    data = highlight_point,
    color = "green",
    size = 4,
    inherit.aes = FALSE, # 切断全局 bigfamily 颜色映射的干扰
    aes(x = U1, y = U2)
  ) +
  
  # 【顶层】只给这个绿色点拉线加文字标签
  # geom_text_repel 会自动计算位置，产生一条高级的引线指向绿色点
  geom_text_repel(
    data = highlight_point,
    aes(x = U1, y = U2, label = label),
    color = "black",          # 标签颜色用黑色，看得最清楚
    size = 4.5,               # 标签字体大小
    fontface = "bold.italic", # 顶刊标配：加粗斜体（适合基因名或特异ID）
    box_padding = 0.8,        # 文字距离点的排斥距离
    point_padding = 0.5,      # 线条距离点的距离
    segment.color = "grey30", # 指引线的颜色
    segment.linewidth = 0.6,  # 指引线的粗细
    inherit.aes = FALSE       # 同样切断全局干扰
  ) +
  
  # 基础主题与图例美化
  theme_bw(base_size = 14) +
  theme(
    legend.position = "top",
    legend.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  ) +
  
  # 强制放大图例里的彩色圆点
  guides(color = guide_legend(
    override.aes = list(size = 4, alpha = 1)
  )) +
  
  labs(
    title = "UMAP of Protein Structural Space",
    subtitle = "Based on pairwise TM-score distance",
    x = "UMAP1",
    y = "UMAP2"
  )

# 打印查看
print(p_umap)































# 1. 确保安装并加载所需的包
# install.packages(c("ggplot2", "plotly", "htmlwidgets"))
library(ggplot2)
library(plotly)

# ==========================================
# 2. 数据合并与拼接（确保元数据和 UMAP 坐标对齐）
# ==========================================
# 假设你的 UMAP 坐标在 plot_data 里，我们需要通过 Row.Labels 把坐标和你的 meta_data 拼起来
# 如果你已经拼好了，请忽略这一步，直接把绘图数据源换成你的完整数据框
final_plot_data <- merge(plot_data, meta_data, by.x = "ID", by.y = "Row.Labels", all.x = TRUE)

# ==========================================
# 3. 构建静态 ggplot 图，并在 text 里埋入你指定的核心 Metadata
# ==========================================
p_static <- ggplot(plot_data, aes(
  x = U1, 
  y = U2, 
  color = bigfamily,
  # 【核心优化】：在这里定制专属的浮动窗口文本
  text = paste0(
    "<b>Gene ID:</b> ", ID, "\n",
    "<b>CDD Domain:</b> ", ifelse(is.na(CDD), "Unknown", CDD), "\n",
    "<b>Big Family:</b> ", bigfamily, "\n",
    "<b>Avg pLDDT:</b> ", round(average_pLDDT, 2), " %", "\n",
    "<b>Is RALF?:</b> ", ifelse(is.na(isRALF), "No", isRALF), "\n",
    "<b>Specific Class:</b> ", Class.1
  )
)) +
  # 设置 alpha=0.6, size=1.2 保持你原本的静态审美
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = cols) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "top",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  ) +
  labs(
    title = "Interactive UMAP of Protein Structural Space",
    subtitle = "Hover to check CDD, bigfamily, and pLDDT",
    x = "UMAP1", y = "UMAP2"
  )

# ==========================================
# 4. 一键激活交互，并导出 HTML
# ==========================================
# tooltip = "text" 确保浮动窗只展示我们上面用 paste0 拼出来的干净文本，隐藏掉 U1/U2 坐标噪音
p_interactive <- ggplotly(p_static, tooltip = "text")

# 5. 导出成独立的网页文件（死在本地，不连外网，绝对数据安全）
htmlwidgets::saveWidget(p_interactive, "//filer-5/user/tan/evolution/crp/crp_website/rep_seq/umap_interactive.html")
print("⚡ 完美的交互式 HTML 图表已成功生成并导出！")

