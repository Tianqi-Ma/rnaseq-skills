---
name: rnaseq-survival
description: 生成可发表级别的 RNA-seq 生存/biomarker 关联分析 R/Rmd 代码——对基因签名 (ssGSEA)、单基因、免疫去卷积分数做 OS/EFS/PFS 关联。当用户要求"做生存分析"、"跑 KM / log-rank"、"这个签名/基因和 OS 有没有关系"、"批量筛生存相关的通路/基因"、"Cox 模型"、"survminer / surv_cutpoint"、"forest 图"、"biomarker 和预后"、"ssGSEA 打分关联生存"时触发。即使用户只说"看看 X 和生存的关系"也应触发。默认按 Roche 翻译研究的发表标准产出：BH/FDR 校正、多变量 Cox、外部验证占位 (TCGA-ESCA/GSE53625)、per-patient 去重、中位数分组 + surv_cutpoint 敏感性分析。
---

# RNA-seq 生存 / Biomarker 关联分析

## 核心目标

把用户的"X 和生存有没有关系"转化为一段**可直接在用户 R 环境里运行、可发表级别**的分析代码。用户是 Roche 翻译研究科学家，产出会进 IF 10-20 的期刊，所以代码默认要先发制人地满足审稿人最常见的质疑——这是这个 skill 和"通用生存分析代码"的根本区别。

你产出的是**代码**（R 脚本或 Rmd 代码块），由用户自己在环境里跑。不要假设当前会话能跑 Rscript，也不要替用户执行；专注于给出正确、稳健、注释清晰的代码。

## 触发场景

- "做生存分析"、"跑 KM / log-rank / Cox"
- "这个签名 / 基因 / 细胞类型分数和 OS（或 EFS / PFS）有没有关系"
- "批量筛一遍哪些通路 / 基因和预后相关"
- "画 KM 曲线 / forest 图"、"surv_cutpoint 找最优切点"
- 用户给出表达矩阵 + 临床表并表达"关联预后"的意图

## 输入约定（通用，不绑定具体项目）

默认假设两个对象，但**先确认实际列名再写死**——临床表的列名是最常见的坑：

1. **表达 / 分数矩阵**：行=特征（基因 / 签名 / 细胞类型），列=样本。可能是 `matrix`、`data.frame`，或装在 `SummarizedExperiment` / `MultiAssayExperiment` 里。
2. **临床表**：行=样本或患者，含生存终点的**时间列 + 事件列**成对出现（如 `OS.time` / `OS.event`，`EFS.time` / `EFS.status`）。事件编码确认是 0/1 还是 1/2。

写代码前，如果列名 / 编码 / 矩阵类型不明确，用一两句话问清，或在代码顶部用显眼的 `# 🚨 改这里` 标出需要用户核对的变量。宁可标注也不要静默猜测。

## 三类分析单位

skill 覆盖三种被关联到生存的"特征"。识别用户要做哪一类（可同时多类），核心代码模板见 `references/code-templates.md`，按需读取。

| 分析单位 | 典型输入 | 关联方式 |
|---|---|---|
| **基因签名 (ssGSEA)** | 签名列表（gene sets）+ 表达矩阵 | 先 `GSVA::gsva(method="ssgsea")` 打分，再把分数当连续变量做生存 |
| **单基因** | 候选基因向量（如 panel）| 直接取表达值做生存，**批量**时务必 FDR 校正 |
| **免疫去卷积分数** | quanTIseq / CIBERSORT / MFP / IOBR 输出的细胞比例 | 把比例当连续变量做生存 |

三者下游的生存关联逻辑是**统一**的：连续变量 → 分组 → KM + log-rank（单变量）+ 多变量 Cox。差别只在前端怎么得到那个连续变量。

## 非协商默认项

这四件事**默认全部包含**，因为它们是用户每次都要的、且是审稿人必查的。除非用户明确说不要，否则不要省略。每一项都在代码里用注释说明*为什么*这么做，方便用户在 methods 里复述。

### 1. per-patient 去重

一个患者可能有多个样本（原发 / 转移 / 多区域），重复计入会虚高统计效力、违反独立性假设。默认按患者去重，保留每位患者的代表性样本：

```r
# 🚨 按患者去重：避免同一患者多样本重复计入（违反独立性）
# 确认去重键 (Patient.ID) 和保留规则符合你的设计
clin_dedup <- clin %>%
  group_by(Patient.ID) %>%
  slice_max(OS.time, n = 1, with_ties = FALSE) %>%  # 保留随访最长的样本
  ungroup()
```

去重规则（保留随访最长 / 原发 / 最高表达）取决于研究问题——在注释里点明默认选择，让用户决定是否改。

### 2. 分组：中位数为主，surv_cutpoint 作敏感性

连续变量切高 / 低组是 KM 最容易被审稿人攻击的点。**默认用中位数**（预先指定、不依赖结局、可复现）作主结果；`surv_cutpoint` 的"最优切点"仅作敏感性分析，并提醒它的多重检验 / 过拟合风险，结果需在外部队列复现才可信。

```r
# 主分组：中位数（预先指定，避免数据驱动的切点偏倚）
df$group <- factor(ifelse(df$score > median(df$score), "High", "Low"),
                   levels = c("Low", "High"))

# 敏感性分析：surv_cutpoint 最优切点
# 🚨 最优切点会膨胀假阳性，仅作稳健性参考，必须外部验证
cut <- survminer::surv_cutpoint(df, time = "OS.time", event = "OS.event",
                                variables = "score")
df$group_opt <- survminer::surv_categorize(cut)$score
```

### 3. 多重检验校正 (BH/FDR)

批量筛多个签名 / 基因时，**默认对 log-rank / 单变量 Cox 的 p 值做 BH 校正**，输出按 q 值排序。单个预先指定的候选不强制，但要在注释里说明为何不校正。

```r
results$q.value <- p.adjust(results$p.value, method = "BH")
results <- results %>% arrange(q.value)
```

### 4. 多变量 Cox + forest 图

单变量 log-rank 不足以支撑 biomarker 声称——必须证明独立于已知预后因素（分期、年龄、性别等）。**默认在单变量之外生成一个多变量 Cox 骨架**，把候选与常见协变量一起放入，并画 forest 图。协变量列名用户必须核对：

```r
# 🚨 协变量按你的临床表实际列名改；分类变量设好参照水平
cox_mv <- coxph(Surv(OS.time, OS.event) ~ score + Age + Stage + Sex, data = df)
survminer::ggforest(cox_mv, data = df)
```

## 外部验证占位

任何 biomarker 声称都需要在独立队列复现，对 ESCC 默认指向 **TCGA-ESCA** 和 **GSE53625**。即使用户当下没有这些数据，也**默认在代码末尾附一段外部验证骨架**（加载 → 重跑同一生存模型 → 比对方向与显著性），用 `# 🚨 替换为你的外部队列路径` 标出。完整骨架见 `references/external-validation.md`。

这样做的理由：把验证逻辑提前写好，用户拿到外部数据时只需填路径，降低"做了发现却没验证"的返工。

## 输出风格

匹配用户的代码习惯（见其它 EC002 脚本）：

- **双语注释**：中文解释 + 英文变量名 / 函数名
- **🚨 emoji 标记** QC 检查点和需要用户核对 / 修改的地方（列名、编码、协变量、去重键、外部路径）
- 代码分块清晰，每块顶部一句话说明意图
- 用 `survival` + `survminer` 作默认生存栈，`GSVA` 作 ssGSEA，`limma`/`IOBR` 生态兼容
- 关键统计选择（分组方式、校正方法、协变量）在注释里写明*为什么*，让用户能直接搬进 manuscript 的 methods

## 自检清单

产出代码前过一遍——缺哪条就补哪条，或显式告诉用户你为什么略过：

- [ ] 时间列 / 事件列名和编码已确认或用 🚨 标出
- [ ] per-patient 去重已包含（或说明数据本就是 per-patient）
- [ ] 中位数分组为主结果，最优切点仅敏感性
- [ ] 批量筛查有 BH/FDR 校正并按 q 排序
- [ ] 有多变量 Cox + forest 骨架，协变量已 🚨 标注
- [ ] 末尾有外部验证占位
- [ ] 注释双语 + 关键统计选择写明理由

## 参考文件

- `references/code-templates.md` — 三类分析单位的完整 R 代码模板（ssGSEA / 单基因批量 / 去卷积），含批量循环 + KM 绘图
- `references/external-validation.md` — TCGA-ESCA / GSE53625 外部验证代码骨架与数据来源说明
