# PlasTrace 安装与使用步骤

适用于 Linux x86_64 上的 PlasTrace 0.1.0（内部构建 `install-check-12`）。示例路径可按本机或集群的目录设置替换。首次安装准备工具和一个默认数据库，之后通过同一个 `PlasTrace` 入口提交分析。

## 1. 准备软件包和官方数据库

1. 打开仓库中的 [PlasTrace 0.1.0 完整安装包](../installers/PlasTrace-0.1.0.tar.gz)，点击下载原始文件的按钮（Download raw file）。同时下载 [SHA256 校验文件](../installers/PlasTrace-0.1.0.tar.gz.sha256)。当前安装包对应内部构建 `install-check-12`。
2. 按分析对象选择一个数据库。在可联网的机器打开下表的 Zenodo 记录，从 Files 下载对应归档并记下该文件公示的 MD5。将软件包和数据库归档放在运行服务器的可访问位置。服务器已有同一归档时，直接使用原文件。已有解压索引时，使用第 2.2 节。
3. General 归档约 29.8 GB，解压后的索引约 50.3 GB。为归档、解压索引、工具环境、缓存和分析结果分别预留空间。其他库的归档大小以各自 Zenodo 记录为准。

下表以随包的 plasmidCC 1.0.1 下载地址和安装器登记为准。General 与六个专用库也列在 gplasCC 论文的 Data availability 中。大肠杆菌条目沿用上游软件链接的既有 Centrifuge 索引。 [gplasCC 论文](https://doi.org/10.1093/nargab/lqag028) · [上游大肠杆菌库下载说明](https://gitlab.com/mmb-umcu/plasmid-ec-allspecies/-/tree/1.3.1?ref_type=tags#database-downloads)

| `--database` 值 | 官方 Zenodo 记录 | 原始归档下载 | 解压后的索引名前缀 |
|---|---|---|---|
| `General`（默认，通用库） | [7431957](https://zenodo.org/records/7431957) | [general_plasmid_db.tar.gz](https://zenodo.org/record/7431957/files/general_plasmid_db.tar.gz) | `general_plasmid_db` |
| `Escherichia_coli`（大肠杆菌） | [1311641](https://zenodo.org/records/1311641) | [chromosome_plasmid_db.tar.gz](https://zenodo.org/record/1311641/files/chromosome_plasmid_db.tar.gz) | `chromosome_plasmid_db` |
| `Klebsiella_pneumoniae`（肺炎克雷伯菌） | [7194565](https://zenodo.org/records/7194565) | [K_pneumoniae_plasmid_db.tar.gz](https://zenodo.org/record/7194565/files/K_pneumoniae_plasmid_db.tar.gz) | `K_pneumoniae_plasmid_db` |
| `Acinetobacter_baumannii`（鲍曼不动杆菌） | [7326823](https://zenodo.org/records/7326823) | [A_baumannii_plasmid_db.tar.gz](https://zenodo.org/record/7326823/files/A_baumannii_plasmid_db.tar.gz) | `A_baumannii_plasmid_db` |
| `Staphylococcus_aureus`（金黄色葡萄球菌） | [7133406](https://zenodo.org/records/7133406) | [S_aureus_plasmid_db.tar.gz](https://zenodo.org/record/7133406/files/S_aureus_plasmid_db.tar.gz) | `S_aureus_plasmid_db` |
| `Salmonella_enterica`（肠沙门菌） | [7133407](https://zenodo.org/records/7133407) | [S_enterica_plasmid_db.tar.gz](https://zenodo.org/record/7133407/files/S_enterica_plasmid_db.tar.gz) | `S_enterica_plasmid_db` |
| `Enterococcus_faecium`（屎肠球菌） | [10472051](https://zenodo.org/records/10472051) | [E_faecium_centrifuge_db.tar.gz](https://zenodo.org/records/10472051/files/E_faecium_centrifuge_db.tar.gz) | `E_faecium_c_plasmid_db` |
| `Enterococcus_faecalis`（粪肠球菌） | [10471306](https://zenodo.org/records/10471306) | [E_faecalis_centrifuge_db.tar.gz](https://zenodo.org/records/10471306/files/E_faecalis_centrifuge_db.tar.gz) | `E_faecalis_c_plasmid_db` |

## 2. 运行一次安装器

将下载的文件放在下例的 `$HOME/plastrace-install-media`，或将路径改为文件实际所在目录。在站点允许执行安装的 Linux 环境中解压软件包。安装目标用独立目录，与解压的软件目录分开。

```bash
PT_MEDIA="$HOME/plastrace-install-media"
PT_PREFIX="$HOME/software/PlasTrace"
cd "$PT_MEDIA"
tar -xzf PlasTrace-0.1.0.tar.gz
cd PlasTrace-0.1.0
```

从 `installers/PlasTrace-0.1.0.tar.gz` 解压得到的独立目录运行安装器。冻结第 12 包会核验目录内的完整文件清单，GitHub 仓库还包含额外文档和版本管理文件，因此安装步骤使用上面的完整安装压缩包。可在解压前于归档所在目录执行 `sha256sum -c PlasTrace-0.1.0.tar.gz.sha256` 核验下载文件。

在解压目录中选择以下一种数据库准备方式。首次安装所需的工具及依赖仍需通过包管理源取得。必要时可用 `--channel-base` 和 `--pip-index-url` 选择站点可达的 Conda 与 Python 镜像。安装器使用已有的 Conda、Mamba 或 Micromamba，也可以通过 `--manager` 指定。如果没有这些工具，安装器会从 Micromamba 官方来源引导安装。

### 2.1 使用已下载的原始归档（推荐）

把原始归档保持为 `.tar.gz`，将其路径和对应的官方 MD5 一起交给安装器。以下是 General 示例。换用专用库时，将 `--database`、归档路径和 MD5 一同替换。

```bash
bash install.sh --prefix "$PT_PREFIX" \
  --database General \
  --database-archive "$PT_MEDIA/general_plasmid_db.tar.gz" \
  --archive-md5 1194df632d748d00210b0f7201ae199b
```

安装器校验归档并将索引解包到 `<安装目录>/databases/<库名>/indexes/`。同时给出归档和 MD5 时，数据库准备这一步无需访问 Zenodo。只传 `--database-archive` 时，安装器仍会向 Zenodo 请求校验元数据。

### 2.2 复用已有的三份索引

如果已由管理员准备索引，或已校验官方归档并自行解压，提供三份索引的共同前缀。将示例里的 `/shared/databases/` 路径改为实际位置。三份 `.1.cf`、`.2.cf`、`.3.cf` 文件应在分析节点上可读，前缀中省略后缀。

```bash
bash install.sh --prefix "$PT_PREFIX" \
  --database General \
  --database-prefix /shared/databases/General/general_plasmid_db
```

同样可以使用第 1 节的任一专用库，将 `--database` 和前缀一起替换。这条路径直接引用现有索引。使用现成索引时，请保留数据库记录号和文件校验记录，便于追溯来源。

### 2.3 在可访问 Zenodo 的服务器上自动准备数据库（可选）

新安装时只给库名，由安装器获取官方元数据，下载、校验并解包所选归档。示例也可替换为任一专用库。

```bash
bash install.sh --prefix "$PT_PREFIX" --database General
```

### 2.4 确认安装

安装器自动准备五个环境并执行八项原生工具版本检查。成功时显示 `PlasTrace 0.1.0 is ready.`，安装记录见 `<安装目录>/installation.json` 和 `<安装目录>/logs/install.log`。

| 安装内容 | 安装目录下的位置 |
|---|---|
| PlasTrace 程序 | `application/releases/0.1.0/` |
| Python 3.12、Snakemake 9.27.0 | `environments/runtime/` |
| Trim Galore 2.3.0 及依赖 | `environments/qc/` |
| Unicycler 0.5.1、SPAdes 4.3.0 及依赖 | `environments/assembly/` |
| Centrifuge、plasmidCC 1.0.1、gplas 1.0.1 及依赖 | `environments/classification/` |
| Mash 2.3 | `environments/mash/` |
| 默认配置、运行配置及固定入口 | `settings.json`、`profiles/default/`、`bin/PlasTrace` |

```bash
PT="$PT_PREFIX/bin/PlasTrace"
"$PT" --version
"$PT" show-config --command dag --split-stages --from reads --check-paths
```

第二条命令查看安装配置及工具和索引路径。以后可直接使用 `bin/PlasTrace`，由启动器选择工具环境。

## 3. 准备输入并运行分析

将双端短读长数据放在一个目录内。平铺文件可用 `sampleA_1.fastq.gz`、`sampleA_2.fastq.gz` 或 `sampleA_R1.fastq.gz`、`sampleA_R2.fastq.gz` 这样的成对命名。文件分散或命名不规则时，改用 `--samplesheet`，提供含 `sample_id`、`read1`、`read2` 三列的 TSV。相对读段路径以样本表所在目录为基准。

在已获得计算资源的 Linux 会话中运行以下命令，并使用新的结果目录。新开终端时，先将 `PT` 指向安装目录内的绝对入口。

```bash
PT="$HOME/software/PlasTrace/bin/PlasTrace"
"$PT" --from reads --input /path/to/fastq --output /path/to/new_run
```

省略样本筛选时，发现的全部样本会进入队列。只处理其中几株时，加 `--select-samples sampleA,sampleB`。默认一次安排整个队列。需要内部自动分批时，加 `--batch --batch-size 10`，最后仍对整个队列统一生成矩阵和报告。

### 使用已准备的其他官方数据库

同一安装可在分析时改用另一个已就绪的官方索引。将匹配的物种值和索引前缀一并传入，使用独立输出目录。下面以粪肠球菌为例。索引可来自共享盘，也可以来自已校验并解压的原始归档。常规分析直接读取配置或命令行指定的索引。

```bash
"$PT" --from reads \
  --input /path/to/efa_fastq --output /path/to/new_efa_run \
  --species Enterococcus_faecalis \
  --database-prefix /shared/databases/Enterococcus_faecalis/E_faecalis_c_plasmid_db
```

`--species` 声明该队列的分类设置，具体使用哪个索引由 `--database-prefix` 或已安装配置决定。一次从 reads 或 GFA 运行使用一个数据库。不同专用库的样本分别运行。若已有有效的 GFA、匹配分类结果或完整候选分箱，可分别用 `--from assembly`、`--from classification`、`--from bins` 开始。后两种起点跳过分类步骤。

## 4. 在本机或不同集群上运行

独立 Linux 主机可以在终端执行第 2 节安装和第 3 节分析命令。共享集群上，按站点要求在允许的节点安装，并为分析申请**同一节点**的 CPU、内存和时限。计算会话已获批时，直接执行同样的分析命令。需要后台运行时，将分析命令写入作业脚本，按本站方式提交。

第 12 包在已获得的单节点资源内用 Snakemake 调度各阶段。新安装的分析配置默认 `--cores 8 --threads 8 --memory-mb 65536`。资源申请应覆盖工作流设置和实际开销。默认调度配置给分类和分箱任务分别预留 61440 MB。调整资源时，确保 `--threads`、`--cores` 和内存预算与获配资源相符，并为对应阶段留出足够内存。

| 执行环境 | 如何启动同一分析命令 |
|---|---|
| 独立 Linux 主机或已获批的交互计算会话 | 直接运行第 3 节命令 |
| SGE | 使用本站作业脚本和 `qsub`，按站点要求填写并行环境、核数、内存、时限及日志参数 |
| Slurm | 使用 `sbatch` 提交脚本，按站点填写 `#SBATCH` 中的单节点、CPU、内存及队列参数 |
| PBS | 使用 `qsub` 提交带有本站 `#PBS` 资源参数的脚本 |
| LSF | 使用 `bsub`，按站点模板设置单节点资源、队列和日志 |

第 12 包已有 SGE 运行记录。其他行说明站点如何启动同一个单节点分析命令。站点的队列名、账户参数、内存计量及日志路径按本地说明填写。 [Slurm sbatch](https://slurm.schedmd.com/sbatch.html) · [PBS 用户指南](https://help.altair.com/2024.1.0/PBS%20Professional/PBSReferenceGuide2024.1.pdf) · [常见集群提交方式](https://training.nextflow.io/latest/config_exec/01_packaging_and_execution/#2-select-an-execution-platform)

后台运行时，可把以下内容保存为 `run-plastrace.sh`。将软件、输入和输出改成计算节点能访问的绝对路径。使用专用库时，将第 3 节的库名和索引前缀一并加到脚本命令里。

```bash
#!/usr/bin/env bash
exec /path/to/PlasTrace/bin/PlasTrace \
  --from reads --input /path/to/fastq --output /path/to/new_run \
  --cores 8 --threads 8 --memory-mb 65536
```

以 Slurm 为例，可以用以下命令提交。这里的 72G 和 24 小时是资源申请示例，按站点和本次数据量调整。在 SGE、PBS 或 LSF 上，沿用同一个脚本主体，按上表申请资源并提交。

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=72G --time=24:00:00 run-plastrace.sh
```

## 5. 查看进度、结果并恢复中断的运行

1. 用本站的调度命令查看作业是否启动。SGE 可用 `qstat -u "$USER"`，Slurm 可用 `squeue -u "$USER"`。
2. 去输出目录读取 `dag.json` 中的 `invocation` 字段，再查看对应目录下的 `snakemake.stderr`。例如首次调用可查看 `logs/invocation-001/snakemake.stderr`。
3. 等顶层 `dag.json` 显示 `status=success` 后，在本机浏览器打开输出目录中的 `results/report.html`。完整易读矩阵见 `results/cluster_isolate_readable.tsv`，原始矩阵见 `results/cluster_isolate_bin_derived.tsv`。矩阵行对应候选质粒簇，列对应样本。
4. 作业中断时，确认原进程已退出，再用原构建、原输入及运行设置、同一输出目录加 `--resume`。PlasTrace 会核验并复用通过检查的已完成阶段。
