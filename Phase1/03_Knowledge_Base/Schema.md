# 数据库与证据图

## 入口

从 CellTrace_AI 根目录使用 Python 3.10+ 标准库，推荐与快照相同的 Python 3.13。普通运行只需 celltrace.db 和 Python 模块。数据库构建前先结束使用该库的服务，避免 Windows 文件占用。不要用 -O 禁用构建校验。

~~~powershell
python -B 03_Knowledge_Base/check_db.py
python -B 03_Knowledge_Base/replay.py
python -B 03_Knowledge_Base/build.py
python -B -c "import sys; sys.path.insert(0,'03_Knowledge_Base'); from knowledge import query; print(query('SRR14121718'))"
~~~

check_db.py 在冻结数据库上测试所有样本入口和逐 run 证据。replay.py 在独立临时目录从快照重新生成，并对比 15 项产物 SHA-256，不占用在用数据库写锁。同平台、同 Python 和 SQLite 下可逐字节复验。跨 SQLite 版本的物理数据库布局可能变化，此时优先核对表内容与 TSV。build.py 从本地清单核查原始哈希、独立选择样本、生成外部判定、精确关联、检查重叠、创建 SQLite 与导出图表。数据库由内存构建，经完整性校验及 VACUUM INTO 后原子替换。构建会更新专用衍生物，不触碰旧项目。

knowledge.query(accession) 参数为字符串，去掉两端空白，比对完全一致的编号，返回 list[dict]。支持 GSE、BioProject、GSM、BioSample、SRP、SRX、SRR、PMID、PMCID 和 DOI。空或未知编号得到 []。只返回研究队列中入选的样本。单测序请求只使用该 run 的外部证据。同一 BioSample 的其他测序可显示为关联线索。按 GSM 或项目查询保留所有关联测序，以 evidence_runs 列表示覆盖的子集。底层使用 SQLite URI mode=ro、query_only 与参数化检索。

## 关系模型

|对象|粒度与连接|
|---|---|
|series|一条 GEO Series，含标题、设计原文、公开 GSM 列表。GSE309508 的系列层未给 BioProject，使用样本的 BioSample 与 SRX 关联 ENA。|
|samples|一个入选的 dataset + gsm，有独立唯一索引。原始声明与扩展字段见 [数据字典](Data_Dictionary.md)。|
|lookup|accession + sample_row 联合主键，展开多值编号。sample_row 引用 samples 的 SQLite rowid，数据库只读使用，更新时整体重建。|
|archive_runs|一个 ENA run，srr 唯一索引。包含入选及未入选测序，不按项目赋予身份。|
|calls|一条来源表记录，locator 标明仓库文件及行号。srr 允许重复，保留方法、版本与依赖。|
|sample_calls|只读视图。按 lookup.accession = calls.srr 并要求 bioproject 同号，返回逐 run 关系。无直接证据的样本不在此视图中。|
|papers|一个 GSE 与一个已核查文献标识的研究级连接。各行保留核查依据，关联不细化到论文中未定位的实验。|
|candidate_links|两份外部研究中的项目到 PMID 映射行。多对多，未经本地核查的不填进 samples。|
|aliases|一个 Cellosaurus 规范名或别名及 ICLAC 整字符串检索状态。|
|costa_studies、wilder_studies|Costa 表 1 和 Wilder 最终表原字段。原表分别描述研究级和代表 run 判断。|
|project_overlap、run_overlap|主表按项目的交叉表和含补充表的逐 run 对照，注意后者含 marker 限定记录。|
|sources|一个原始输入，含 URL、版本、SHA-256、大小和获取日期。|

字段均按文本保存，以免丢失编号、空值与读段分母。来源文件中的未报告值不补真值。显式的多值编号以分号分隔。需要无歧义的多对多关联时使用关系表，不能依靠多列分号列表的相对次序。

## 只读核查示例

~~~sql
SELECT dataset, COUNT(*) AS selected,
       SUM(level='SRR') AS direct,
       SUM(identity<>'') AS usable
FROM samples GROUP BY dataset ORDER BY dataset;

SELECT gsm, srr, method, raw_call, identity, dependency, evidence_url
FROM sample_calls WHERE dataset='GSE195710' ORDER BY gsm,method;

SELECT s.gsm, a.srr, c.method, c.raw_call
FROM samples s JOIN lookup l ON s.rowid=l.sample_row
JOIN archive_runs a ON a.srr=l.accession
LEFT JOIN calls c ON a.srr=c.srr AND a.bioproject=c.bioproject
WHERE s.dataset='GSE171274' ORDER BY s.gsm,a.srr;
~~~

## 图与证据强度

[Evidence_Graph.json](../05_Evidence_Integration/Evidence_Graph.json) 为可重建的 JSON 节点与有向边。节点 id 唯一，节点种类 type，边由 source、relation、target 构成。GEO 公开成员关系与入选样本映射分别编码。GSM 经 mapped_run 到测序，外部记录经 depends_on_run 指向同一测序。两种方法的判断节点可不同，同一 run 的潜在生物学依赖只出现一次。研究级文章边为 study_level_reference，分组边为 in_group，命名边为 labelled。图中的同名节点不产生身份传播。候选文献未进入核对后的研究引用边。图包含外部仓库和更大的原始样本范围，节点总数不等于入选样本数。
