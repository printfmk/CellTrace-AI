# 数据字典与转换规则

表格为 UTF-8 TSV，首行为字段名。空字段表示缺值或未核定。显式 UNKNOWN 表示无法判定，NOT_REPORTED 表示特定范围未检出，NA 表示不适用。接口另保留 UNAVAILABLE 与 NEGATED，分别表示无法访问和明确否定。本次主表没有用未命中替代明确否定。来源 stock 中 Unknown 为旧表原字面值。

## 主表 samples / Evidence_Map.tsv

|字段|解释|
|---|---|
|dataset、bioproject、srp|GEO 系列、BioProject、SRA 研究编号。样本映射的 BioProject 取自所属 ENA run。|
|sample_id、gsm、biosample、srx、srr|工作样本键为 GSM。BioSample、SRA 实验号和测序号逐级追踪。一个样本多个 run 用分号分开。同一 GSM 不按测序重复增行。|
|series_n、selected_n、scope|系列公开 GSM 总数、入选数和全系列或选定子集。查询更细的键不会改变研究的入选分母。|
|doi、pmid、pmcid、paper_basis|研究级经核对论文标识及关联依据，空缺保留。不依赖分号列表对齐，原关系见 Paper_Links.tsv。|
|title、cell_raw、cell_norm、cell_basis、species、rrid|ENA 原标题、原始细胞标签、规范名、标签明示或旧样本表支持、物种和原始 RRID。仅对 MC-38 与 MC38 大小写等同名表示进行合并。MC38.7 与 MC38-P 保留为不同名称。没有把 Cellosaurus 字典号填为论文报告的 RRID。|
|stock、lab、derivation、culture|既有样本表来源、机构、亚系或证据层次、培养说明。空缺不跨行传播。论文级来源未逐管核实。|
|group、condition、condition_raw|本次可核实的首要因素、第二因素和可得原始说明。单因素时第二项取 ALL。非重点复核项目未形成可比较分组时 group 留空。|
|source、basis、url、geo_locator、ena_locator|记录类型、匹配依据、GEO 链接和本次快照的文件位置。行号含表头从 1 起算。matrix 文件的 col 从标签列为 1 计数。|
|column、cdx2_tpm、expression_locator|发布表达矩阵的列名、Cdx2 表达值原始数字文本和归档位置。其他研究未作相同计算时留空。|
|identity、identity_state、level|可比类别、外部判断状态和最强证据所在层级。EXTERNAL、UNRESOLVED、DISCORDANT、UNKNOWN 依次表示可比外部判断、判断不足、类别矛盾、无直接证据。|
|raw_call、method、evidence_runs、evidence_detail|原判断、外部仓库、直接匹配的 run 及合并展示文本。精确方法和行号的关系以 Run_Evidence.tsv 为准。|
|evidence_url、evidence_urls、other_runs_same_biosample、note|首条来源链接、完整链接串、同一 BioSample 其他有记录的测序提示、语境和局限。多 run 的单测序查询另有 sample_runs 标明样本完整清单。|

## 外部逐 run 表 calls / Run_Evidence.tsv

srr 按历史接口统称 SRA/ENA/DDBJ 测序编号，包括 SRR、ERR 和 DRR。bioproject 为外部表给定项目。method=costa 指 mc38id 突变标记面板，method=wilder 指已发表突变与补充判据。cohort 取 main、outside、second 或 marker。前者为各自主要表，其余依次代表 Costa 表 6、Wilder 二次检查和 Trp53 位点补表。scope 记录材料或来源表角色。detail 保存原始样本标题或原作者说明。locator 为存档路径和行号，version 为仓库提交哈希。dependency 指向共享测序编号。registered_call、post_registration 分别保留登记判断与登记后补充标识。uncertainty 区分外部分类、未判明和仅有位点。raw_call 保存原文，identity 为用于跨表比较的词汇。

|Wilder 原始词汇|对照标签|
|---|---|
|published MC38|MC38-A|
|KRAS G12C tumor|MC38-B|
|KRAS G13R tumor|MC38-C|
|APC Q186* tumor|MC38-D|
|CT26 (BALB/c colon tumor)|CT26|
|B16-F10 melanoma|B16F10|

Costa 明确标签按同名类别保留。外部对照另容纳 4T1 和 MCA205。相同大类基于来源论文所列代表性变异对齐，不能从 A、B、C、D 推断唯一正宗原株。低比例、覆盖不足、无检出、混合、未确认或仅有单个位点都不单独用于确立 identity。存在多个互斥可比类别时留空。外部方法间的相符不产生额外生物学重复。level=SRR 表示至少一条同号外部记录，仍需查看 identity。若只有 BioSample、BioProject 或名称相似，则不赋可比类别。

## 选择与核对

* `cohort.py` 先从用户内部 Stage5 样本表取 MC38 列，补 Run_Audit 中具有 MC38 标题的额外样本。Stage7 补 GSE267071 的两类处理，核对发布 CSV 表头与 GEO 样本标题的实际编号，包含 ECM 第 6 列与缺失的第 2 号位置。未将 CT26 或 HT29 列纳入 MC38 入口。
* GSE195710 取系列全部成员，按 GEO 标题中的实验组与 treatment 原文构成两个因素。GSE206443 补全 MC38.7 的 NS、IFNb、IFNg 三组。GSE290134 只核对预选 MC38-P 三列，按 Entrez 12591 和 Cdx2 双键从 TAR 子文件读取，再与 Stage5 数值和行号交叉复核。GSE251810 与 GSE280105 使用完整公开样本标题分组。上述代码只确定队列与分组，不含任何项目的预定分型答案。
* 对每个 GEO 成员检查 ENA sample_alias 与项目，含样本 SOFT 或矩阵时另要求标题、BioSample 和 SRX 均吻合。旧表的 BioSample、实验编号、已记录的测序清单必须通过交叉检查。GSE309508 的三个 ENA 别名缺少 GSM，改从样本 SOFT 的 BioSample 和 SRX 双键精确查找，并核对标题与研究成员资格。
* 选列完成后才与外部 run 表连接。项目级与同号测序分别计算，不用研究级分类回填样本。参与选择的旧表仅供交叉核验，不能作为独立真值。
