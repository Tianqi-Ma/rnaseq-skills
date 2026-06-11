# 代码模板：三类分析单位

这些是骨架，不是终稿。按用户的实际数据结构 / 列名调整，保留 🚨 标记供用户核对。

## 目录

- [0. 公共准备：临床表 + 去重 + 生存对象](#0-公共准备)
- [1. 基因签名 (ssGSEA)](#1-基因签名-ssgsea)
- [2. 单基因（批量 + FDR）](#2-单基因批量--fdr)
- [3. 免疫去卷积分数](#3-免疫去卷积分数)
- [4. 统一下游：KM + log-rank + 多变量 Cox](#4-统一下游)

---

## 0. 公共准备

```r
suppressPackageStartupMessages({
  library(survival); library(survminer)
  library(dplyr); library(tibble)
})

# 🚨 改成你的实际列名与编码
TIME_COL  <- "OS.time"    # 生存时间
EVENT_COL <- "OS.event"   # 事件：确认是 0/1（0=删失,1=事件）；若是 1/2 需 -1
PID_COL   <- "Patient.ID" # 去重键

# per-patient 去重：保留随访最长的样本（按需改规则）
clin_dedup <- clin %>%
  group_by(.data[[PID_COL]]) %>%
  slice_max(.data[[TIME_COL]], n = 1, with_ties = FALSE) %>%
  ungroup()

# 表达 / 分数矩阵列名与 clin_dedup 样本对齐
common <- intersect(colnames(expr_mat), clin_dedup$Sample.ID)  # 🚨 样本 ID 列名
expr_mat   <- expr_mat[, common, drop = FALSE]
clin_dedup <- clin_dedup %>% filter(Sample.ID %in% common)
```

---

## 1. 基因签名 (ssGSEA)

```r
library(GSVA)

# signatures: named list，每个元素是一组基因符号
# expr_mat: 行=基因, 列=样本（log2 normalized，如 logCPM / log2TPM）
ssgsea_par <- ssgseaParam(expr = as.matrix(expr_mat), geneSets = signatures)
score_mat  <- gsva(ssgsea_par)   # 行=签名, 列=样本

# 转成长表，每个签名一列分数，准备进生存
score_df <- as.data.frame(t(score_mat)) %>%
  rownames_to_column("Sample.ID")
df <- clin_dedup %>% inner_join(score_df, by = "Sample.ID")
# 之后对每个签名列调用第 4 节的生存函数（批量见下）
```

## 2. 单基因（批量 + FDR）

```r
genes <- intersect(candidate_genes, rownames(expr_mat))  # 🚨 候选基因向量
expr_t <- as.data.frame(t(expr_mat[genes, , drop = FALSE])) %>%
  rownames_to_column("Sample.ID")
df <- clin_dedup %>% inner_join(expr_t, by = "Sample.ID")

# 批量单变量 log-rank（中位数分组），收集 p 值后 FDR 校正
res <- lapply(genes, function(g) {
  d <- df %>% mutate(grp = ifelse(.data[[g]] > median(.data[[g]], na.rm = TRUE),
                                  "High", "Low"))
  sd <- survdiff(Surv(d[[TIME_COL]], d[[EVENT_COL]]) ~ grp, data = d)
  p  <- 1 - pchisq(sd$chisq, df = length(sd$n) - 1)
  data.frame(feature = g, p.value = p)
}) %>% bind_rows()

res$q.value <- p.adjust(res$p.value, method = "BH")   # 🚨 批量必须校正
res <- res %>% arrange(q.value)
```

## 3. 免疫去卷积分数

```r
# decon_mat: 行=细胞类型, 列=样本（quanTIseq / CIBERSORT / IOBR 输出）
# 与签名分数同构，直接复用第 1 节的 join 逻辑
decon_df <- as.data.frame(t(decon_mat)) %>% rownames_to_column("Sample.ID")
df <- clin_dedup %>% inner_join(decon_df, by = "Sample.ID")
# 注意：CIBERSORT 比例多含 0 与右偏，中位数分组通常比均值稳健
```

---

## 4. 统一下游

对任一连续特征 `feat`（签名分数 / 基因表达 / 细胞比例）：

```r
# ---- 主结果：中位数分组 KM + log-rank ----
plot_km <- function(df, feat, time = TIME_COL, event = EVENT_COL) {
  d <- df %>% mutate(group = factor(
    ifelse(.data[[feat]] > median(.data[[feat]], na.rm = TRUE), "High", "Low"),
    levels = c("Low", "High")))
  fit <- survfit(Surv(d[[time]], d[[event]]) ~ group, data = d)
  ggsurvplot(fit, data = d, pval = TRUE, risk.table = TRUE,
             title = feat, legend.labs = c("Low", "High"))
}

# ---- 敏感性：surv_cutpoint 最优切点 ----
# 🚨 最优切点膨胀假阳性，仅作稳健性参考，须外部验证
cut <- surv_cutpoint(df, time = TIME_COL, event = EVENT_COL, variables = feat)
df$group_opt <- surv_categorize(cut)[[feat]]

# ---- 多变量 Cox + forest：证明独立预后价值 ----
# 🚨 协变量改成你的实际列名；分类变量 relevel 设好参照
cox_mv <- coxph(as.formula(paste0(
  "Surv(", TIME_COL, ", ", EVENT_COL, ") ~ ", feat, " + Age + Stage + Sex")),
  data = df)
summary(cox_mv)
ggforest(cox_mv, data = df)
```
