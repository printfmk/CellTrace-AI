# CellTrace AI

**在本机核对 GEO 样本、检查表达结构、追溯文献证据。** 适用于 Windows 10 / 11 x64，界面为中文。

[**下载 Windows 免安装版 v2.1.2**](https://github.com/printfmk/CellTrace-AI/releases/download/v2.1.2/CellTrace_AI_Win64_v2.1.2.zip) · [最新发行版](https://github.com/printfmk/CellTrace-AI/releases/latest) · [校验值](https://github.com/printfmk/CellTrace-AI/releases/download/v2.1.2/SHA256SUMS.txt) · [更新日志 · v1.0 至 v2.1.2](CHANGELOG.md)

## 启动

1. 在 Releases 中选择 **CellTrace_AI_Win64_v2.1.2.zip**。GitHub 自动生成的 Source code 压缩包仅供开发使用。
2. 完整解压到独立、可写的短路径，例如 `D:\CellTrace`。双击 `CellTrace_AI\Start_CellTrace.cmd`。程序已包含 Python、科学计算库和浏览器运行环境。
3. 保留启动窗口，在 Edge 或 Chrome 中打开窗口显示的本机网址。如果端口被占用，程序会自动另选端口。
4. 完成后先下载报告，再回到启动窗口按 **Ctrl+C**。可双击 `Check_Files.cmd` 检查解压文件是否完好。

## 首次试用

在 **GEO 分析** 中输入 `GSE157994`，点击「核对样本」。确认 14 条登记后运行分析。饮食信息记录在 condition 字段中，PCA 图例应显示 Control Diet 8 条、High Fat Diet 6 条。这些数字是样本登记数量。

| 入口 | 适合的任务 | 可试用的输入 |
| --- | --- | --- |
| GEO 分析 | 通过编号查询公开数据，核对矩阵列与 GSM，查看 PCA 和实验分组 | GSE60450、GSE52778 |
| 桌面计算 | 本地矩阵、样本表、遗传观测和部分逐样本归档 | GSE200855、内置小鼠 DNA 示例 |
| 文献核查 | 对照公开项目、文字、XML 或带文字层的 PDF，检查证据与缺口 | GSE195710 |

## 数据边界

- 内置项目可离线使用。查询新项目需要访问 NCBI。GEO 工作台适用于可逐列核对的 bulk RNA-seq，表达文件上限为 25 MiB，支持 2 至 96 个样本。桌面计算默认查本地缓存，联网需勾选授权，单批最多 256 个样本。
- GEO 标准登记缺失时，程序可核对公开系列与样本登记。若只找到 BigWig 轨道且没有可核实的基因表达矩阵，可以导出已匹配的样本表。只有登记信息时会暂停表达分析。
- PCA、相关性和遗传相似性可提示需要复核的样本。单凭距离或分组差异不能确认细胞系身份、污染或因果关系。请结合独立遗传证据、批次与实验设计复核。
- 服务只在本机回环地址监听。联网查询会将公开编号和文件请求发送给相应数据库。桌面报告及其输入可能保存在 `Phase2/runs`，浏览器导出的结果包也可能包含原始输入。分享前请检查隐私，分发程序请使用原始发行包。

## 从源码验证

`app/` 是本机启动服务，`browser/` 是浏览器界面与计算代码，`Phase2/` 包含独立分析、GEO 解析和测试，`Phase1/` 负责文献核查。完整的运行环境和示例数据随发行包提供。源码仓库保留可读代码及配置。

准备 Python 3.10 以上版本并下载对应的 Windows 发行包，在仓库根目录运行以下 PowerShell 命令。构建脚本先校验发行包的 SHA-256，再将依赖、示例和当前源码组装到一个全新目录。

```powershell
python tools/assemble.py "D:\Downloads\CellTrace_AI_Win64_v2.1.2.zip" "D:\CellTrace-build"
Set-Location "D:\CellTrace-build\CellTrace_AI"
.\Check_Files.cmd
.\runtime\python.exe -I -B -X utf8 -m unittest discover -s Phase2/tests -p "test_*.py"
.\Start_CellTrace.cmd
```

[数据来源与第三方组件](NOTICE.md) · [提交问题](https://github.com/printfmk/CellTrace-AI/issues)

反馈问题时请写明版本、入口、公开 GSE 编号和复现步骤。请勿在公开 Issue 中上传敏感样本、个人信息或未经授权的文档。
