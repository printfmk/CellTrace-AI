# 数据来源与第三方组件

本公开版使用公开研究输入。样本关系、聚类与实验设计核查用于提出复核线索，不能单独证明污染、身份或因果关系。请按原研究和数据提供方的要求使用、引用数据。

## 研究数据

- [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/) 提供公开系列、样本和表达表。浏览器示例的来源与校验值见 `browser/catalog.json`。桌面示例见完整包的 `Phase2/inputs/geo`。公开副本删除了登记中的联系人字段，修改过的清单保留上游文件的 SHA-256 与筛选后文件的 SHA-256。表达矩阵数值未因这项筛选改变。
- 遗传观测示例与测序资料的来源、参考和范围见完整包内的 `Phase2/inputs/genetics`、`Phase2/inputs/rna` 和 `Phase2/reference`。这些示例不构成其他实验样本的身份标签。
- 文献核查模块的数据来源包括 [gustavolac/mc38id](https://github.com/gustavolac/mc38id)（MIT）和 Jared Wilder 的 [mc38-at-least-four-unrelated-tumors](https://github.com/jaredwilder/mc38-at-least-four-unrelated-tumors)（[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)）。公开信息经字段提取、表格整合和索引后用于核查。原始声明分别保留在 `Phase1/02_Data/raw/costa/LICENSE` 和 `Phase1/02_Data/raw/wilder/LICENSE`，另见 `Phase1/01_Literature/References.tsv`。

## 软件组件

浏览器运行环境使用 Pyodide。来源和许可见 `browser/licenses.txt`。Windows 发行包内的 CPython 及 Python 依赖许可见 `runtime/LICENSE.txt`、`runtime/components.json` 和相应的包目录。上述许可分别适用于各自的内容。
