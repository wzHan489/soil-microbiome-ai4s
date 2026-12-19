# 土壤微生物组诊断与修复监测 AI4S 项目

面向土壤修复与生态监测的端到端 AI4S 数据分析项目：先建立可复用自定义 SKILL，再调用该 SKILL 完成公开土壤 16S 数据的预处理、统计建模、可视化与证据分级报告。

## 研究问题

盐渍化背景下的湿地土壤微生物群落如何变化？哪些多样性、类群和环境关联指标适合作为后续土壤修复监测的候选信号？

数据来自 microeco 官方教程公开的中国湿地土壤 16S 数据集，对应研究：

> An J, Liu C, Wang Q, Yao M, Rui J, Zhang S, Li X. **Soil bacterial community structure in Chinese wetlands.** *Geoderma* 337 (2019): 290–299. <https://doi.org/10.1016/j.geoderma.2018.09.035>

该数据不是重金属修复处理实验。项目因此严格区分“微生物生态诊断”与“污染物去除/修复效果”证据。

## 项目结构

```text
.
|-- analysis/
|   `-- results/                 # CSV、JSON、SVG、PNG 与质量检查
|-- data/
|   |-- raw/                     # 固定版本的官方公开 RData 文件
|   `-- PROVENANCE.md
|-- docs/                        # GitHub Pages 静态网站
|-- skills/
|   `-- soil-remediation-microbiome-diagnostics/
|       |-- SKILL.md             # 项目内自定义工作流
|       |-- references/          # 统计方法与证据规则
|       `-- scripts/run_diagnostics.py
|-- workflow/
|   `-- INVOCATION.md            # 工作流调用记录
|-- analysis_config.json
`-- requirements.txt
```

## 一键复现

建议 Python 3.12：

```powershell
python -m pip install -r requirements.txt
python skills/soil-remediation-microbiome-diagnostics/scripts/run_diagnostics.py
```

脚本会重新生成全部结果和网页数据。固定随机种子为 `20261219`，置换次数为 `999`。

## 核心结果

- 90 个样本（IW、CW、TW 各 30 个），13,628 个原始 OTU；过滤后保留 2,046 个 OTU。
- Observed richness 在生境组间显著不同（Kruskal-Wallis p = 0.0017，BH-FDR = 0.0070）；Shannon、Simpson、Pielou 未达到显著。
- Bray-Curtis PERMANOVA：R² = 0.231，p = 0.001；PERMDISP 也显著（p = 0.007），说明组内离散度不同。
- 13 个门、73 个属通过 BH-FDR；Pedobacter、Sulfurovum、Marinicella、Bryobacter 等是候选监测类群。
- Temperature、pH、Conductivity 等环境距离与群落周转显著相关；db-RDA 解释 41.4% 的群落变异。

## 关键限制

- 盐度由生境组完全决定（IW 非盐、CW/TW 盐），不能将盐度效应与生境效应独立拆分。
- TOC 与 TN 高度共线（Spearman ρ = 0.955）。
- 本研究为观察性关联分析，不能据此声称微生物去除污染物或修复处理产生因果效果。

## GitHub Pages

网站位于 `docs/`，不依赖服务端。仓库已包含 `.github/workflows/pages.yml`。在 GitHub 仓库的 **Settings → Pages** 中把 Source 设为 **GitHub Actions**，推送到 `main` 后会自动发布。

本地预览：

```powershell
python -m http.server 8000 --directory docs
```

然后访问 <http://localhost:8000/>。
