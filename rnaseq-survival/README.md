# rnaseq-survival

A [Claude Code](https://claude.com/claude-code) skill that generates publication-grade R/Rmd code for RNA-seq survival / biomarker association analysis.

给定 表达/分数矩阵 + 临床表（含 OS/EFS/PFS 时间与事件列），生成可直接运行的 R 代码，把基因签名 (ssGSEA)、单基因、免疫去卷积分数关联到生存终点。

## 它做什么

覆盖三类分析单位，下游统一为「连续变量 → 分组 → KM + log-rank（单变量）+ 多变量 Cox」：

| 分析单位 | 输入 | 关联方式 |
|---|---|---|
| 基因签名 (ssGSEA) | gene sets + 表达矩阵 | `GSVA::gsva` 打分后做生存 |
| 单基因 | 候选基因向量 | 直接取表达值，批量时 FDR 校正 |
| 免疫去卷积分数 | quanTIseq / CIBERSORT / IOBR 细胞比例 | 比例当连续变量做生存 |

## 非协商默认项

按翻译研究的发表标准（IF 10-20 期刊审稿人必查），产出代码默认包含：

- **per-patient 去重**（`slice_max`，避免同一患者多样本违反独立性）
- **分组**：中位数为主结果 + `surv_cutpoint` 最优切点仅作敏感性分析
- **多重检验校正**（BH/FDR，批量筛查按 q 值排序）
- **多变量 Cox + forest**（证明独立于分期/年龄/性别等已知预后因素）
- **外部验证占位**（ESCC 默认指向 TCGA-ESCA / GSE53625）

## 触发

在 Claude Code 里说「做生存分析」「跑 KM / log-rank」「这个签名/基因和 OS 有没有关系」「批量筛生存相关的通路/基因」「Cox 模型」「forest 图」等即自动触发。

## 结构

```
rnaseq-survival/
├── SKILL.md                          # 主入口：工作流 + 非协商默认项 + 自检清单
├── references/
│   ├── code-templates.md             # 三类分析单位的完整 R 模板
│   └── external-validation.md        # TCGA-ESCA / GSE53625 验证骨架
└── evals/
    └── evals.json                    # 测试 prompt
```

## 安装

把整个 `rnaseq-survival/` 目录放到 `~/.claude/skills/` 下即可。
