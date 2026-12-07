#诊断模型全流程代码：LASSO 筛选 + Elastic Net 建模 + 多队列验证
###############################################################################

## ---------------- 0. 加载包 ----------------
library(tidyverse)
library(caret)
library(glmnet)
library(pROC)
library(ggplot2)
library(dplyr)
library(boot)

set.seed(123)

## ---------------- 1. 读入数据 ----------------
train <- read.csv("Training.csv",  check.names = FALSE)
int   <- read.csv("Internal.csv",  check.names = FALSE)
ext1  <- read.csv("External1.csv", check.names = FALSE)
ext2  <- read.csv("External2.csv", check.names = FALSE)

# 提取所有特征名 (排除结局变量 medv)
feat_all <- setdiff(colnames(train), "medv")
train <- train[, c("medv", feat_all)]
int   <- int  [, c("medv", feat_all)]
ext1  <- ext1 [, c("medv", feat_all)]
ext2  <- ext2 [, c("medv", feat_all)]

## ---------------- 预处理：统一哑变量编码 (非常重要!) ----------------
# 因为有分类变量 (Batch)，训练集和验证集必须使用完全相同的设计矩阵列
# 我们先生成训练集的模型矩阵，提取列名
dummy_formula <- as.formula(paste("~", paste(setdiff(colnames(train), "medv"), collapse = " + ")))
train_matrix <- model.matrix(dummy_formula, data = train)[, -1]
valid_cols <- colnames(train_matrix) # 获取所有特征（含编码后的 Batch 和 Age）

# 为验证集生成完全一致的矩阵 (防止因为某个 Batch 在验证集里缺失而报错)
get_consistent_matrix <- function(df, cols) {
  mat <- model.matrix(dummy_formula, data = df)[, -1, drop = FALSE]
  missing_cols <- setdiff(cols, colnames(mat))
  for (m_col in missing_cols) mat <- cbind(mat, 0) # 缺失的批次补0
  colnames(mat) <- c(colnames(mat)[1:(ncol(mat)-length(missing_cols))], missing_cols)
  return(mat[, cols, drop = FALSE])
}

x_train <- train_matrix
y_train <- train$medv

x_int <- get_consistent_matrix(int, valid_cols)
x_ext1 <- get_consistent_matrix(ext1, valid_cols)
x_ext2 <- get_consistent_matrix(ext2, valid_cols)

# 将 Age 和 Batch 定义为需要强制保留的协变量
clinical_vars <- c("Age", grep("Batch", valid_cols, value = TRUE))
otu_vars <- setdiff(valid_cols, clinical_vars)

## ---------------- 2. 第一步：LASSO 筛选特征 (仅在训练集) ----------------
x_train <- model.matrix(medv ~ ., train)[, -1]
y_train <- train$medv

set.seed(123)
cv.lasso <- cv.glmnet(x_train, y_train, alpha = 1, family = "binomial", nfolds = 10)
set.seed(123)
n_repeats <- 100
k_folds   <- 10
freq_list <- list()

for (r in 1:n_repeats) {
  folds <- createFolds(y_train, k = k_folds, list = TRUE, returnTrain = FALSE)
  sel_this_rep <- c()
  for (f in seq_along(folds)) {
    train_idx <- unlist(folds[-f])
    cv_f <- cv.glmnet(x_train[train_idx, ], y_train[train_idx],
                      alpha = 1, family = "binomial", nfolds = k_folds)
    cf <- coef(cv_f, s = cv_f$lambda.min)
    sel_this_rep <- union(sel_this_rep, rownames(cf)[which(cf != 0)])
  }
  freq_list[[r]] <- setdiff(sel_this_rep, "(Intercept)")
}

all_selected <- unlist(freq_list)
freq_df <- as.data.frame(table(all_selected) / n_repeats * 100)
colnames(freq_df) <- c("Feature", "Selection_Frequency_pct")
freq_df <- freq_df[order(-freq_df$Selection_Frequency_pct), ]
write.csv(freq_df, "2b_LASSO_selection_frequency.csv", row.names = FALSE)

# 单独提取九个最终标志物的频率
freq_nine <- freq_df[freq_df$Feature %in% selected, ]
write.csv(freq_nine, "2b_nine_marker_frequency.csv", row.names = FALSE)
# 保存 LASSO 交叉验证图
pdf("1_LASSO_CV_Curve.pdf", width = 6, height = 5)
plot(cv.lasso, main = "LASSO Cross-Validation")
dev.off()

# 提取 lambda.min 下的特征
lasso.coef <- coef(cv.lasso, s = cv.lasso$lambda.min) 
selected <- setdiff(rownames(lasso.coef)[which(lasso.coef != 0)], "(Intercept)")
cat("LASSO 筛选出的特征数:", length(selected), "\n")

# 保存 LASSO 路径图
pdf("2_LASSO_Coefficient_Path.pdf", width = 6, height = 5)
plot(cv.lasso$glmnet.fit, xvar = "lambda", label = FALSE)
abline(v = log(cv.lasso$lambda.min), col = "red", lty = 2)
dev.off()

## ---------------- 3. 第二步：Elastic Net 建模 (仅在训练集) ----------------
train_sel <- train[, c("medv", selected)]
train_sel$medv <- factor(train_sel$medv, levels = c(0, 1), labels = c("N", "T"))

ctrl <- trainControl(
  method = "cv", number = 10,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final"
)

set.seed(123)
enet <- train(
  medv ~ ., data = train_sel, method = "glmnet",
  family = "binomial",
  trControl = ctrl,
  tuneLength = 20, 
  metric = "ROC"
)

best_alpha  <- enet$bestTune$alpha
best_lambda <- enet$bestTune$lambda

## ---------------- 4. 提取完整模型参数 (含 Bootstrap 计算 SE / p 值) ----------------
coef_mat <- coef(enet$finalModel, s = best_lambda)
original_coef <- as.numeric(coef_mat[, 1])
names(original_coef) <- rownames(coef_mat)

# 用 Bootstrap 算统计量 (仅针对训练集)
set.seed(123)
n_boot <- 500 # 为节省时间设为500，正式发表建议1000
coef_matrix <- matrix(NA, nrow = n_boot, ncol = length(original_coef))
for (i in 1:n_boot) {
  boot_idx <- sample(1:nrow(x_train), nrow(x_train), replace = TRUE)
  fit_boot <- glmnet(x_train[boot_idx, ], y_train[boot_idx], alpha = best_alpha, lambda = best_lambda, family = "binomial")
  coef_matrix[i, ] <- as.numeric(coef(fit_boot))
}
df_boot <- as.data.frame(coef_matrix)
colnames(df_boot) <- names(original_coef)

results <- data.frame(
  Feature = names(original_coef),
  Coefficient = original_coef,
  SE = apply(df_boot, 2, sd),
  CI_Lower = apply(df_boot, 2, quantile, probs = 0.025),
  CI_Upper = apply(df_boot, 2, quantile, probs = 0.975)
)
results$z_value <- results$Coefficient / results$SE
results$p_value <- 2 * pnorm(-abs(results$z_value))
results$p_value <- ifelse(results$p_value < 0.001, "< 0.001", sprintf("%.3f", results$p_value))

# 合并参数与超参数并保存
hyperparam <- data.frame(Feature = c("(alpha)", "(lambda)"), Coefficient = c(best_alpha, best_lambda),
                         SE = NA, CI_Lower = NA, CI_Upper = NA, z_value = NA, p_value = NA)
final_params <- rbind(hyperparam, results)
write.csv(final_params, "3_ENET_model_parameters.csv", row.names = FALSE)

## ---------------- 5. 第三步：各队列预测与性能计算 ----------------
get_predictions <- function(df, name) {
  d <- df[, c("medv", selected)]
  d$medv <- factor(d$medv, levels = c(0, 1), labels = c("N", "T"))
  prob <- predict(enet, d, type = "prob")[, "T"]
  data.frame(Dataset = name, Sample = rownames(df), TrueLabel = df$medv, cd_score = prob)
}

cd_all <- rbind(
  get_predictions(train, "Training"),
  get_predictions(int,   "Internal"),
  get_predictions(ext1,  "External1"),
  get_predictions(ext2,  "External2")
)
write.csv(cd_all, "4_cd_score.csv", row.names = FALSE)

# 计算阈值和临床指标 (敏感度、特异度等)
calc_metrics <- function(prob, true_label, dataset_name) {
  roc_obj <- roc(true_label, prob, quiet = TRUE)
  best_coords <- coords(roc_obj, "best", best.method = "youden", 
                        ret = c("threshold", "sensitivity", "specificity", "ppv", "npv", "accuracy"))
  data.frame(Dataset = dataset_name, AUC = as.numeric(auc(roc_obj)),
             Best_Cutoff = as.numeric(best_coords["threshold"]),
             Sensitivity = as.numeric(best_coords["sensitivity"]),
             Specificity = as.numeric(best_coords["specificity"]),
             PPV = as.numeric(best_coords["ppv"]),
             NPV = as.numeric(best_coords["npv"]),
             Accuracy = as.numeric(best_coords["accuracy"]))
}

metrics_all <- rbind(
  calc_metrics(cd_all$cd_score[cd_all$Dataset=="Training"], train$medv, "Training"),
  calc_metrics(cd_all$cd_score[cd_all$Dataset=="Internal"], int$medv,   "Internal"),
  calc_metrics(cd_all$cd_score[cd_all$Dataset=="External1"], ext1$medv, "External1"),
  calc_metrics(cd_all$cd_score[cd_all$Dataset=="External2"], ext2$medv, "External2")
)
write.csv(metrics_all, "5_Model_Performance_Metrics.csv", row.names = FALSE)

# 计算 Brier Scores
brier_df <- data.frame(
  Cohort = c("Training", "Internal", "External1", "External2"),
  Brier_Score = c(
    mean((cd_all$cd_score[cd_all$Dataset=="Training"] - train$medv)^2),
    mean((cd_all$cd_score[cd_all$Dataset=="Internal"] - int$medv)^2),
    mean((cd_all$cd_score[cd_all$Dataset=="External1"] - ext1$medv)^2),
    mean((cd_all$cd_score[cd_all$Dataset=="External2"] - ext2$medv)^2)
  )
)
write.csv(brier_df, "6_Brier_Scores.csv", row.names = FALSE)

## ---------------- 6. 生成顶刊级图表：ROC 与校准曲线 ----------------

# 定义颜色方案
my_colors <- c("Training"="#E64B35", "Internal"="#4DBBD5", "External1"="#00A087", "External2"="#3C5488")

# (1) 绘制 ROC 曲线 (带 95% CI 阶梯阴影)
get_roc_data_with_ci <- function(roc_obj, dataset_name) {
  df <- data.frame(FPR = 1 - roc_obj$specificities, TPR = roc_obj$sensitivities)
  df <- df %>% arrange(FPR, TPR) %>% distinct(FPR, .keep_all = TRUE)
  ci_val <- ci.auc(roc_obj, method = "delong")
  auc_val <- as.numeric(auc(roc_obj))
  label <- sprintf("%s: AUC = %.3f (95%% CI: %.3f-%.3f)", dataset_name, auc_val, ci_val[1], ci_val[3])
  df$Dataset <- dataset_name; df$Label <- label
  
  se_ci <- ci.se(roc_obj, specificities = 1 - df$FPR, boot.n = 200, progress = "none")
  ci_df <- data.frame(FPR = 1 - as.numeric(rownames(se_ci)), Lower = se_ci[, 1], Upper = se_ci[, 3], Dataset = dataset_name)
  ci_df$Lower[is.na(ci_df$Lower)] <- 0; ci_df$Upper[is.na(ci_df$Upper)] <- 1
  ci_df <- ci_df %>% arrange(FPR)
  
  ci_df_step <- ci_df[1, ]
  for (i in 2:nrow(ci_df)) {
    prev_row <- ci_df_step[nrow(ci_df_step), ]; curr_row <- ci_df[i, ]
    prev_row$FPR <- curr_row$FPR; ci_df_step <- rbind(ci_df_step, prev_row, curr_row)
  }
  return(list(line = df, ribbon = ci_df_step))
}

roc_train <- roc(train$medv, cd_all$cd_score[cd_all$Dataset=="Training"], quiet = TRUE)
roc_int   <- roc(int$medv,   cd_all$cd_score[cd_all$Dataset=="Internal"], quiet = TRUE)
roc_ext1  <- roc(ext1$medv,  cd_all$cd_score[cd_all$Dataset=="External1"], quiet = TRUE)
roc_ext2  <- roc(ext2$medv,  cd_all$cd_score[cd_all$Dataset=="External2"], quiet = TRUE)

data_train <- get_roc_data_with_ci(roc_train, "Training"); data_int <- get_roc_data_with_ci(roc_int, "Internal")
data_ext1 <- get_roc_data_with_ci(roc_ext1, "External1"); data_ext2 <- get_roc_data_with_ci(roc_ext2, "External2")

df_lines <- rbind(data_train$line, data_int$line, data_ext1$line, data_ext2$line)
df_ribbons <- rbind(data_train$ribbon, data_int$ribbon, data_ext1$ribbon, data_ext2$ribbon)
legend_labels <- c(unique(data_train$line$Label), unique(data_int$line$Label), unique(data_ext1$line$Label), unique(data_ext2$line$Label))

p_roc <- ggplot() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey60", size = 0.6) +
  geom_ribbon(data = df_ribbons, aes(x = FPR, ymin = Lower, ymax = Upper, fill = Dataset), alpha = 0.15, inherit.aes = FALSE) +
  geom_step(data = df_lines, aes(x = FPR, y = TPR, color = Dataset), size = 1.2) +
  scale_color_manual(values = my_colors, labels = legend_labels, name = NULL) +
  scale_fill_manual(values = my_colors, guide = "none") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(x = "False Positive Rate (1 - Specificity)", y = "True Positive Rate (Sensitivity)") +
  theme_classic(base_size = 14) +
  theme(axis.line = element_line(size = 0.8), axis.ticks = element_line(size = 0.8),
        axis.text = element_text(color = "black", size = 12), axis.title = element_text(face = "bold", size = 14),
        legend.position = c(0.65, 0.2), legend.text = element_text(size = 11),
        legend.key.width = unit(1.5, "cm"), legend.background = element_rect(fill = "transparent", color = NA),
        aspect.ratio = 1)
ggsave("7_ROC_Curves.pdf", p_roc, width = 6, height = 6, dpi = 300)

# (2) 绘制校准曲线 (带 Brier Score)
df_calib <- cd_all
df_calib$Cohort <- df_calib$Dataset
df_calib$prob <- df_calib$cd_score
df_calib$label <- df_calib$TrueLabel

calib_labels <- c(
  "Training"  = sprintf("Training (Brier = %.3f)", brier_df$Brier_Score[1]),
  "Internal"  = sprintf("Internal (Brier = %.3f)", brier_df$Brier_Score[2]),
  "External1" = sprintf("External1 (Brier = %.3f)", brier_df$Brier_Score[3]),
  "External2" = sprintf("External2 (Brier = %.3f)", brier_df$Brier_Score[4])
)

p_calib <- ggplot(df_calib, aes(x = prob, y = label, color = Cohort)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey60", size = 0.8) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, size = 1.2) +
  geom_rug(alpha = 0.3, length = unit(0.05, "npc")) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(x = "Predicted Probability", y = "Observed Proportion", title = "Calibration Curves") +
  scale_color_manual(values = my_colors, labels = calib_labels) +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        axis.line = element_line(size = 0.8), axis.ticks = element_line(size = 0.8),
        axis.text = element_text(color = "black", size = 12), axis.title = element_text(face = "bold", size = 14),
        legend.position = c(0.25, 0.8), legend.background = element_rect(fill = "transparent", color = NA),
        legend.title = element_blank(), aspect.ratio = 1)
ggsave("8_Calibration_Curves.pdf", p_calib, width = 6, height = 6, dpi = 300)

cat("全流程已完成！所有表格与顶刊级图片已保存至当前目录。\n")