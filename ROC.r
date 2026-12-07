library(tidyverse)
library(pROC)
library(rms)      # 用于画校准曲线
library(ggplot2)
library(ResourceSelection) # 用于 Hosmer-Lemeshow 检验（可选）

# 提取四组的预测概率和真实标签
prob_train <- cd_all$cd_score[cd_all$Dataset == "Training"]
prob_int   <- cd_all$cd_score[cd_all$Dataset == "Internal"]
prob_ext1  <- cd_all$cd_score[cd_all$Dataset == "External1"]
prob_ext2  <- cd_all$cd_score[cd_all$Dataset == "External2"]

# ROC 对象
roc_train <- roc(train$medv, prob_train, quiet = TRUE)
roc_int   <- roc(int$medv,   prob_int,   quiet = TRUE)
roc_ext1  <- roc(ext1$medv,  prob_ext1,  quiet = TRUE)
roc_ext2  <- roc(ext2$medv,  prob_ext2,  quiet = TRUE)

## =========================================================
## 回答 (v): DeLong 95% CI 与组间差异检验
## =========================================================
cat("=== (v) DeLong 95% CI 与 AUC 组间差异 ===\n")

# 1. 计算各队列的 DeLong 95% CI
# pROC 的 ci.auc 默认方法就是 DeLong
ci_train <- ci.auc(roc_train, method = "delong")
ci_int   <- ci.auc(roc_int,   method = "delong")
ci_ext1  <- ci.auc(roc_ext1,  method = "delong")
ci_ext2  <- ci.auc(roc_ext2,  method = "delong")

# 汇总所有 AUC 与 DeLong CI 到一个表格
res_auc <- data.frame(
  Cohort = c("Training", "Internal", "External1", "External2"),
  AUC = c(auc(roc_train), auc(roc_int), auc(roc_ext1), auc(roc_ext2)),
  DeLong_CI_Lower = c(ci_train[1], ci_int[1], ci_ext1[1], ci_ext2[1]),
  DeLong_CI_Upper = c(ci_train[3], ci_int[3], ci_ext1[3], ci_ext2[3])
)
# 格式化输出，保留三位小数
res_auc$AUC_95CI <- sprintf("%.3f (%.3f-%.3f)", res_auc$AUC, res_auc$DeLong_CI_Lower, res_auc$DeLong_CI_Upper)
write.csv(res_auc, "AUC_DeLong_95CI.csv", row.names = FALSE)
print(res_auc[, c("Cohort", "AUC_95CI")])

# 2. 组间差异检验 (AUC 差异对比)
# 如果审稿人想看你训练集和外部验证集之间有没有性能衰减，可以用 roc.test
cat("\n--- AUC 差异检验 (DeLong test) ---\n")
cat("Training vs Internal:\n")
print(roc.test(roc_train, roc_int, method = "delong"))

cat("\nTraining vs External 1:\n")
print(roc.test(roc_train, roc_ext1, method = "delong"))

cat("\nTraining vs External 2:\n")
print(roc.test(roc_train, roc_ext2, method = "delong"))


## =========================================================
## 回答 (iv): Brier 分数与校准曲线 (Calibration Curves)
## =========================================================

# 1. 计算 Brier Score
# Brier Score = mean((预测概率 - 真实标签)^2)，越接近 0 越好
calc_brier <- function(pred_prob, true_label) {
  mean((pred_prob - true_label)^2)
}

brier_df <- data.frame(
  Cohort = c("Training", "Internal", "External1", "External2"),
  Brier_Score = c(
    calc_brier(prob_train, train$medv),
    calc_brier(prob_int,   int$medv),
    calc_brier(prob_ext1,  ext1$medv),
    calc_brier(prob_ext2,  ext2$medv)
  )
)
cat("\n=== (iv) Brier Scores ===\n")
print(brier_df)
write.csv(brier_df, "Brier_Scores.csv", row.names = FALSE)

# 2. 绘制校准曲线 (Calibration Curves)
# 这里我们使用 ggplot 手动分箱来绘制，这是目前顶刊最常见的做法
# 通常将预测概率按分位数分为 5 个或 10 个区间，计算每个区间的平均预测概率和实际发生率

plot_calibration <- function(prob, label, cohort_name) {
  # 创建数据框
  df <- data.frame(prob = prob, label = label)
  
  # 将预测概率分为 5 等份 (Quintiles)
  df$bin <- cut(df$prob, breaks = quantile(df$prob, probs = seq(0, 1, 0.2)), 
                include.lowest = TRUE, labels = FALSE)
  
  # 计算每个箱内的：平均预测概率 (Predicted) 和 实际阳性率 (Observed)
  calib_data <- df %>%
    group_by(bin) %>%
    summarise(
      Predicted = mean(prob),
      Observed  = mean(label),
      Count     = n(),
      .groups   = 'drop'
    ) %>%
    mutate(Cohort = cohort_name)
  
  return(calib_data)
}

# 分别计算四组的校准数据
calib_train <- plot_calibration(prob_train, train$medv, "Training")
calib_int   <- plot_calibration(prob_int,   int$medv,   "Internal")
calib_ext1  <- plot_calibration(prob_ext1,  ext1$medv,  "External1")
calib_ext2  <- plot_calibration(prob_ext2,  ext2$medv,  "External2")

# 合并数据
calib_all <- rbind(calib_train, calib_int, calib_ext1, calib_ext2)

# 开始画图 (顶刊风格)
p_calib <- ggplot(calib_all, aes(x = Predicted, y = Observed, color = Cohort)) +
  # 理想对角线
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50", size = 0.8) +
  
  # 绘制校准曲线折线 + 散点
  geom_line(size = 1) +
  geom_point(aes(size = Count), alpha = 0.8, shape = 16) +
  
  # 设置坐标轴范围 (通常限制在 0-1)
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  
  # 设置标签
  labs(x = "Predicted Probability (cd-score)", 
       y = "Observed Proportion",
       title = "Calibration Curves",
       size = "Sample Size") +
  
  # 配色 (与 ROC 保持一致)
  scale_color_manual(values = c("Training" = "#E64B35", 
                                "Internal" = "#4DBBD5", 
                                "External1" = "#00A087", 
                                "External2" = "#3C5488")) +
  
  # CNS 经典主题风格
  theme_classic(base_size = 14, base_family = "sans") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.line = element_line(size = 0.8, color = "black"),
    axis.ticks = element_line(size = 0.8, color = "black"),
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(face = "bold", size = 14),
    legend.position = c(0.75, 0.25),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10)
  )

print(p_calib)

# 保存图片
ggsave("Calibration_Curves.pdf", p_calib, width = 4.5, height = 4.0, dpi = 300)
ggsave("Calibration_Curves.tiff", p_calib, width = 4.5, height = 4.0, dpi = 300, compression = "lzw")

