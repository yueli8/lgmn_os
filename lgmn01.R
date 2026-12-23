setwd("~/lgmn_clinical")
library(survival)
library(survminer)
library(ggplot2)

# ============================================================
# 0. 全局字体与字号统一
# ============================================================
FONT_FAMILY <- "sans"   # 可改为 "Arial"（Windows/macOS 通用）
ANNOT_SIZE  <- 4.2      # 三行标注统一字号

theme_set(
  theme_classic(base_size = 13, base_family = FONT_FAMILY) +
    theme(
      plot.title   = element_text(size = 15, face = "bold", family = FONT_FAMILY),
      axis.title   = element_text(size = 13, family = FONT_FAMILY),
      axis.text    = element_text(size = 11, family = FONT_FAMILY),
      legend.title = element_text(size = 12, family = FONT_FAMILY),
      legend.text  = element_text(size = 11, family = FONT_FAMILY)
    )
)

# ============================================================
# 1. 读取数据（严格按：条码 生存状态 lgmn os）
# ============================================================
df <- read.delim("tmp.txt",
                 header = TRUE,
                 sep = "\t",
                 check.names = FALSE,
                 na.strings = c("", "NA", "."),
                 stringsAsFactors = FALSE)

if (ncol(df) < 4) stop("列数不足4列，请检查 tmp.txt 是否为制表符分隔")

df_core <- df[, 1:4]
colnames(df_core) <- c("条码", "生存状态", "lgmn", "os")

if (ncol(df) > 4) {
  df_extra <- df[, 5:ncol(df), drop = FALSE]
  colnames(df_extra) <- paste0("cov", 1:ncol(df_extra))
  df <- cbind(df_core, df_extra)
} else {
  df <- df_core
}

# ============================================================
# 2. 数据清洗
# ============================================================
df$条码     <- trimws(as.character(df$条码))
df$生存状态 <- toupper(trimws(as.character(df$生存状态)))
df$lgmn     <- suppressWarnings(as.numeric(df$lgmn))
df$os       <- suppressWarnings(as.numeric(df$os))

df$status <- ifelse(df$生存状态 == "DEATH", 1,
                    ifelse(df$生存状态 == "SURVIVAL", 0, NA))

keep_cols <- c("条码", "生存状态", "lgmn", "os", "status")
df_clean  <- df[complete.cases(df[, keep_cols]), ]

if (ncol(df_clean) > 5) {
  for (j in 6:ncol(df_clean)) {
    v <- suppressWarnings(as.numeric(df_clean[[j]]))
    if (sum(!is.na(v)) > 0.8 * nrow(df_clean)) {
      df_clean[[j]] <- v
    } else {
      df_clean[[j]] <- as.factor(df_clean[[j]])
    }
  }
}

cat("总行数:", nrow(df), " | 有效完整例数:", nrow(df_clean), "\n")
cat("死亡:", sum(df_clean$status == 1), " | 删失:", sum(df_clean$status == 0), "\n")
cat("最小天数:", min(df_clean$os), " | 最大天数:", max(df_clean$os), "\n\n")

# ============================================================
# 3. 中位数 cutoff 分组
# ============================================================
cutoff_median <- median(df_clean$lgmn, na.rm = TRUE)
cat("lgmn 中位数 cutoff =", cutoff_median, "\n")

df_clean$lgmn_group <- factor(
  ifelse(df_clean$lgmn >= cutoff_median, "High", "Low"),
  levels = c("Low", "High")
)
print(table(df_clean$lgmn_group))

# ============================================================
# 4. Log-rank 与分组 Cox 回归
# ============================================================
km_fit <- survfit(Surv(os, status) ~ lgmn_group, data = df_clean)
lr_res <- survdiff(Surv(os, status) ~ lgmn_group, data = df_clean)

# 计算 Log-rank p 值
lr_p <- 1 - pchisq(lr_res$chisq, df = length(lr_res$n) - 1)

cox_group <- coxph(Surv(os, status) ~ lgmn_group, data = df_clean)
hr_summary <- summary(cox_group)

hr   <- hr_summary$conf.int[1, "exp(coef)"]
hr_l <- hr_summary$conf.int[1, "lower .95"]
hr_u <- hr_summary$conf.int[1, "upper .95"]

cat("\n--- Log-rank 检验 ---\n")
print(lr_res)
cat(sprintf("Log-rank p = %.4g\n", lr_p))

cat("\n--- 单因素分组 Cox 回归（High vs Low）---\n")
print(hr_summary)

# 拼成统一格式的三行文本（按普通字符精确保留，避免字体差异）
p_label_text  <- sprintf("p = %.2f", lr_p)
hr_label_text <- sprintf("HR = %.3f (95%% CI: %.3f-%.3f)", hr, hr_l, hr_u)
cut_text      <- sprintf("Cutoff (median) = %g", cutoff_median)

# ============================================================
# 5. KM 曲线（关闭自带 pval，三行文字统一字体/字号绘制）
# ============================================================
max_os <- max(df_clean$os)

p2 <- ggsurvplot(
  km_fit, data = df_clean,
  pval = FALSE,                        # 关闭自带 p，避免字体/字号不一致
  conf.int = TRUE,
  risk.table = TRUE,
  palette = c("blue", "red"),
  legend.title = "lgmn分组",
  legend.labs = c("Low", "High"),
  xlab = "生存时间(天)",
  ylab = "生存概率",
  title = "Kaplan-Meier 生存曲线",
  xlim = c(0, max_os),
  break.time.by = 250,
  risk.table.height = 0.25,
  font.family = FONT_FAMILY,
  fontsize = 4
)

# 三行文字使用完全相同的 family 和 size，等距排列
x_pos <- max_os * 0.03

p2$plot <- p2$plot +
  annotate("text", x = x_pos, y = 0.20, label = p_label_text,
           hjust = 0, size = ANNOT_SIZE, family = FONT_FAMILY, color = "black") +
  annotate("text", x = x_pos, y = 0.13, label = hr_label_text,
           hjust = 0, size = ANNOT_SIZE, family = FONT_FAMILY, color = "black") +
  annotate("text", x = x_pos, y = 0.06, label = cut_text,
           hjust = 0, size = ANNOT_SIZE, family = FONT_FAMILY, color = "black")

# 统一风险表字体
p2$table <- p2$table +
  theme(text = element_text(family = FONT_FAMILY))

print(p2)

# ============================================================
# 6. 多因素 Cox 回归分析
# ============================================================
cat("\n--- 多因素 Cox 回归 ---\n")

if (ncol(df_clean) > 5) {
  cov_names <- colnames(df_clean)[6:ncol(df_clean)]
  formula_multi <- as.formula(
    paste("Surv(os, status) ~ lgmn_group +", paste(cov_names, collapse = " + "))
  )
  cox_multi <- coxph(formula_multi, data = df_clean)
} else {
  cox_multi <- coxph(Surv(os, status) ~ lgmn_group + lgmn, data = df_clean)
  cat("提示：tmp.txt 仅有4列，无额外临床协变量；当前多因素模型为 lgmn_group + lgmn。\n")
}

print(summary(cox_multi))

multi_sum <- summary(cox_multi)
multi_table <- data.frame(
  Variable = rownames(multi_sum$conf.int),
  HR       = multi_sum$conf.int[, "exp(coef)"],
  CI_lower = multi_sum$conf.int[, "lower .95"],
  CI_upper = multi_sum$conf.int[, "upper .95"],
  p_value  = multi_sum$coefficients[, "Pr(>|z|)"],
  row.names = NULL
)
cat("\n--- 多因素 Cox 结果表 ---\n")
print(multi_table)

write.csv(multi_table, "cox_multivariate_results.csv", row.names = FALSE)