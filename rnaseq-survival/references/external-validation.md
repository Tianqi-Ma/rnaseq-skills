# 外部验证骨架

任何 biomarker 声称都需在独立队列复现方向与显著性。这是 IF 10-20 期刊的硬要求，不是可选项。把验证逻辑提前写好，用户拿到数据只需填路径。

## 默认验证队列（ESCC）

| 队列 | 来源 | 说明 |
|---|---|---|
| **TCGA-ESCA** | GDC / `TCGAbiolinks`、`UCSCXenaTools`、cBioPortal | 含 ESCC + EAC 亚型，**注意按组织学亚型过滤出 ESCC**（`primary_diagnosis` / `histology`）。临床里有 OS。 |
| **GSE53625** | GEO，Li et al. 中国人 ESCC 队列 | n≈179 配对肿瘤/癌旁，Agilent 芯片，含 OS 随访。ESCC 专属，是 ESCC 转录组研究最常引的外部验证集。 |

非 ESCC 项目（如其它癌种）让用户指明对应的外部队列；逻辑骨架不变。

## 验证逻辑：重跑同一模型，比对方向与显著性

关键是**用发现队列里完全相同的定义**（同样的签名、同样的分组方式、同样的协变量），在外部队列重跑，看 HR 方向是否一致、是否仍显著。

```r
# ============ 外部验证骨架 ============
# 🚨 替换为你的外部队列路径 / 加载方式
# 表达矩阵 ext_expr（行=基因, 列=样本，做与发现队列一致的归一化）
# 临床表 ext_clin（含 OS.time / OS.event）

# 1. 在外部队列重建同一特征
#    - 签名：用同一 gene set 跑 ssGSEA
#    - 单基因：直接取表达
#    - 注意基因 ID 映射（symbol vs probe vs Ensembl）要先统一
ext_score <- gsva(ssgseaParam(as.matrix(ext_expr), signatures))  # 若是签名

# 2. 用与发现队列相同的分组规则（中位数）
ext_df <- ext_clin %>%
  mutate(group = factor(ifelse(score > median(score, na.rm = TRUE), "High", "Low"),
                        levels = c("Low", "High")))

# 3. 重跑 KM + log-rank
fit_ext <- survfit(Surv(OS.time, OS.event) ~ group, data = ext_df)
ggsurvplot(fit_ext, data = ext_df, pval = TRUE, risk.table = TRUE,
           title = "External validation (TCGA-ESCA / GSE53625)")

# 4. 重跑多变量 Cox，比对 HR 方向与显著性
# 🚨 外部队列协变量列名可能不同，需重新映射
cox_ext <- coxph(Surv(OS.time, OS.event) ~ score + Age + Stage, data = ext_df)
summary(cox_ext)

# 5. 判定：方向一致 + 外部 p<0.05 → 稳健；方向反转或不显著 → 慎报
```

## 常见坑

- **基因 ID 体系不一致**：发现队列可能是 symbol，TCGA 是 Ensembl，GSE53625 是 Agilent probe。跑签名前必须先统一映射，否则 ssGSEA 静默丢基因。
- **归一化不可比**：芯片（GSE53625）与 RNA-seq（TCGA）量纲不同，不能直接合并；分别在各自队列内部做分组（中位数是组内相对，天然可比）。
- **亚型混入**：TCGA-ESCA 含腺癌，务必先按组织学过滤 ESCC。
- **随访单位**：天 / 月 / 年要对齐，否则 HR 数值不可比（不影响显著性但影响解释）。
