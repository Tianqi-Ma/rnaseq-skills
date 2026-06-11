# rnaseq-skills

一组用于 RNA-seq 分析的 [Claude Code](https://claude.com/claude-code) skills。

每个 skill 把一类常见的 RNA-seq 分析工作流固化成可复用的能力——按翻译研究的发表标准产出可直接运行的 R/Rmd 代码。

## Skills

| Skill | 作用 | 触发 |
|---|---|---|
| [rnaseq-survival](./rnaseq-survival) | 生存 / biomarker 关联分析：对基因签名 (ssGSEA)、单基因、免疫去卷积分数做 OS/EFS/PFS 关联，默认含 FDR 校正、多变量 Cox、外部验证占位、per-patient 去重 | "做生存分析"、"跑 KM / log-rank"、"这个签名和 OS 有没有关系" |

<!-- 新增 skill 时在上表加一行,并把目录放到仓库根下 -->

## 安装

把需要的 skill 子目录拷到 `~/.claude/skills/` 下即可，例如：

```bash
cp -r rnaseq-survival ~/.claude/skills/
```

Claude Code 会自动发现并按其 `description` 触发。

## 结构约定

```
rnaseq-skills/
├── README.md              # 本文件:所有 skill 的索引
└── <skill-name>/          # 一个 skill 一个目录
    ├── SKILL.md           # 必需:入口 + frontmatter(name/description)
    ├── README.md          # 可选:该 skill 的说明
    ├── references/        # 可选:按需加载的深度文档
    └── evals/             # 可选:测试 prompt 与断言
```

## 开发

新 skill 建议用 `/skill-creator` 起草并跑评估，定稿后拷贝到本仓库、在上面的索引表加一行。
