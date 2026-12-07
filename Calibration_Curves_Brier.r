library(ggplot2)
library(pROC)
library(dplyr)

## =======================================================
## 1. 提取概率并计算 Brier Score
## =======================================================
prob_train <- predict(enet, train[, c("medv", selected)], type = "prob")[, "T"]
prob_int   <- predict(enet, int[, c("medv", selected)],   type = "prob")[, "T"]
prob_ext1  <- predict(enet, ext1[, c("medv", selected)],  type = "prob")[, "T"]
prob_ext2  <- predict(enet, ext2[, c("medv", selected)],  type = "prob")[, "T"]

calc_brier <- function(pred_prob, true_label) {
  mean((pred_prob - true_label)^2)
}

brier_train <- calc_brier(prob_train, train$medv)
brier_int   <- calc_brier(prob_int,   int$medv)
brier_ext1  <- calc_brier(prob_ext1,  ext1$medv)
brier_ext2  <- calc_brier(prob_ext2,  ext2$medv)

brier_df <- data.frame(
  Cohort = c("Training", "Internal", "External1", "External2"),
  Brier_Score = c(brier_train, brier_int, brier_ext1, brier_ext2)
)

print(brier_df)
write.csv(brier_df, "Brier_Scores_Corrected1.csv", row.names = FALSE)

## =======================================================
## 2. 准备绘图数据
## =======================================================
df_plot <- rbind(
  data.frame(prob = prob_train, label = train$medv, Cohort = "Training"),
  data.frame(prob = prob_int,   label = int$medv,   Cohort = "Internal"),
  data.frame(prob = prob_ext1,  label = ext1$medv,  Cohort = "External1"),
  data.frame(prob = prob_ext2,  label = ext2$medv,  Cohort = "External2")
)

# 为了在图例中显示 Brier 分数，我们构造对应的标签
legend_labels <- c(
  "Training"  = sprintf("Training (Brier = %.3f)", brier_train),
  "Internal"  = sprintf("Internal (Brier = %.3f)", brier_int),
  "External1" = sprintf("External1 (Brier = %.3f)", brier_ext1),
  "External2" = sprintf("External2 (Brier = %.3f)", brier_ext2)
)

my_colors <- c("Training"  = "#E64B35", 
               "Internal"  = "#4DBBD5", 
               "External1" = "#00A087", 
               "External2" = "#3C5488")

## =======================================================
## 3. 绘制顶刊级校准曲线
## =======================================================
p_calib <- ggplot(df_plot, aes(x = prob, y = label, color = Cohort)) +
  
  # 1. 绘制完美校准的对角虚线
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey60", size = 0.8) +
  
  # 2. 绘制平滑曲线 (LOESS) 去除锯齿
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2) +
  
  # 3. 底部绘制地毯图 (展示样本预测概率的分布情况)
  geom_rug(alpha = 0.3, length = unit(0.05, "npc")) +
  
  # 4. 坐标轴设置
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  
  # 5. 标签与颜色映射
  labs(x = "Predicted Probability", 
       y = "Observed Proportion",
       title = "Calibration Curves") +
  scale_color_manual(values = my_colors, labels = legend_labels) +
  
  # 6. 经典顶刊主题
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.line = element_line(size = 0.8, color = "black"),
    axis.ticks = element_line(size = 0.8, color = "black"),
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(face = "bold", size = 14),
    legend.position = c(0.25, 0.8), # 图例移到左上角空白区
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.title = element_blank(),
    aspect.ratio = 1 # 强制正方形
  )

# 显示图片
print(p_calib)

# 保存高分辨率图片
ggsave("Calibration_Curves_With_Brier.pdf", p_calib, width = 6, height = 6, dpi = 300)
ggsave("Calibration_Curves_With_Brier.tiff", p_calib, width = 6, height = 6, dpi = 300, compression = "lzw")