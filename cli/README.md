# GeneArbiter

**基于多来源证据的基因组注释仲裁工具 · v0.4.1 · Linux 命令行版**

GeneArbiter 用于整合现有基因组注释与多套候选注释。软件结合 RNA 剪接、长读长转录本和同源蛋白比对等证据，比较不同来源的基因结构，在局部区域选择合适的注释方案，输出统一的 GFF3 注释及新旧 ID 对应表。

发布下载见 [GitHub downloads](https://github.com/wxx7556923/GeneArbiter/tree/main/downloads)。完整 GitHub 仓库中的命令行源码位于 `cli/`。

## 1. 工具解决什么问题

同一基因组经过不同工具预测后，常会出现基因边界、外显子组成、转录本数量和基因拆分/合并方式不一致的情况。GeneArbiter 将这些候选结构及其支持证据组织起来，完成逐区域比较和结果整合。

典型使用场景是：以一套已有注释作为骨架，加入其他工具产生的候选注释，判断哪些旧结构保留、哪些由候选替换，以及哪些区域可以加入新的基因候选。

主要功能包括：

- **多套注释整合**：读取现有注释和 1–3 套候选 GFF3，统一候选结构表示。
- **候选质量检查**：结合基因组序列检查 CDS、阅读框相位、内部终止密码子及剪接位点等。
- **多来源证据融合**：整合短读长剪接、长读长转录本和同源蛋白比对支持。
- **注释集仲裁**：比较单基因、多基因及不同转录本组合，处理替换、拆分、合并和新增候选。
- **两种裁决方式**：支持离线本地规则和远程大语言模型。
- **结果与来源追踪**：导出 GFF3、保留来源信息，并建立旧 ID、候选 ID 与最终 ID 的对应关系。

## 2. 整体流程

```mermaid
flowchart TD
    A[现有注释 GFF3] --> D[输入检查与候选标准化]
    B[候选注释 GFF3] --> D
    D --> E[候选结构与编码质量检查]
    C[参考基因组 FASTA] --> E
    E --> F[构建局部区域和候选注释集]
    G[RNA 剪接 / 长读长 / 蛋白比对证据] --> F
    F --> H[汇总证据并生成决策卡片]
    H --> I[自动处理明确情形]
    H --> J[本地规则或远程模型仲裁]
    I --> K[汇总区域选择结果]
    J --> K
    K --> L[注释导出与 ID 衔接]
    L --> M[GFF3 标准化与结果输出]
```

### 第一步：读取与标准化注释

读取现有注释和候选 GFF3，解析 gene、transcript、exon、CDS 等记录，将候选注释整理为统一的层级结构，便于不同来源之间比较。

现有注释称为 `current/backbone`，用于衔接旧基因 ID；各套候选注释使用独立的来源名称，例如 `ToolA`、`ToolB`。

### 第二步：检查候选质量

提供参考基因组后，检查候选结构的坐标范围、链方向、CDS 与 exon 的包含关系、CDS 长度、内部终止密码子、phase 一致性及剪接位点等，形成候选质量和入选资格信息。

### 第三步：构建局部候选注释集

按照基因组位置和结构关联，将不同来源的模型组织到局部区域，并构建可以相互比较的注释方案。

这里的“注释集”指同一区域内需要共同考虑的一组基因或转录本。例如，某个区域在旧注释中是一个基因，在候选注释中可能是两个基因，软件会将两种方案作为整体比较。

### 第四步：汇总证据

为每个区域整理候选结构、编码质量、RNA 剪接、长读长和同源蛋白支持，形成证据卡片；进一步提取主要结构差异和支持信息，生成用于裁决的决策卡片。

### 第五步：执行仲裁

明确情形由规则自动处理，其余卡片进入所选裁决后端：

| 方式 | 工作方式 |
| --- | --- |
| 本地规则 `local_rule` | 根据卡片中的候选比较、支持信息和推荐规则选择，无需联网 |
| 远程模型 | 将决策卡片提交给配置的大语言模型，从卡片列出的候选注释集中选择 |

软件校验返回的候选 ID 和结果字段，再将自动决策及后端裁决汇总为区域选择表。入选的基因结构来自输入注释。

### 第六步：导出注释与衔接 ID

根据区域选择结果整合注释，处理旧结构保留、一对一替换、拆分、合并及新增候选的命名关系。一对一替换默认尽量复用旧 gene ID，其他变化通过 ID 映射表追踪。

最后统一 GFF3 层级、ID、Parent 和父子记录范围，生成结构注释、来源追踪注释及新旧 ID 对应表。配置模式还可增加导出策略，对新增候选应用多工具一致性或剪接支持等筛选条件。

## 3. 输入数据

### 基础输入

| 数据 | 格式 | 说明 |
| --- | --- | --- |
| 现有注释 | GFF3，1 套 | 作为注释骨架和旧 ID 来源，通过 `--current` 指定 |
| 候选注释 | GFF3，1–3 套 | 每套使用唯一来源名，通过 `--candidate NAME=PATH` 指定 |
| 参考基因组 | FASTA，推荐提供 | 用于候选 CDS 序列和编码质量检查，通过 `--genome` 指定 |
| 支持证据 | TSV、GFF3/GTF 或目录，可选 | 通过 `--evidence TYPE=PATH` 指定，可重复添加 |

注释和坐标证据使用同一参考基因组版本，染色体名称保持一致。未提供基因组时，程序跳过候选 CDS 序列和编码质量检查。

### 支持的核心证据

| 类型 | 参数名称 | 输入内容 |
| --- | --- | --- |
| 短读长剪接连接 | `splice_junctions` | 剪接位置、支持 reads 数及样本信息 TSV |
| 转录本剪接支持 | `model_junction_support` | 按转录本汇总的剪接支持 TSV |
| 同源蛋白比对 | `protein_gff` | miniprot/Spaln 类蛋白比对 GFF3/GTF |
| 长读长转录本支持 | `long_read_support_dir` | 按来源组织的模型及区域支持表目录 |

短读长证据可通过软件自带的 `extract-short-read` 整理。长读长目录按来源名组织，子目录内放置 `long_read_model_support_by_model.tsv`、`long_read_set_support_by_locus.tsv` 中的一种或两种表，来源名和模型 ID 与注释对应。

## 4. 安装

环境要求：Linux、Python ≥3.10；Python 依赖为 `PyYAML>=6,<7`。

进入包含 `pyproject.toml` 的源码目录；若下载的是完整 GitHub 仓库，先进入 `cli/`，然后执行：

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install .
genearbiter --version
genearbiter --help
```

也可在源码目录使用 `python3 -m genearbiter` 调用程序。

## 5. 使用方法

### 5.1 整理短读长证据

已有 STAR `SJ.out.tab` 时，先整理为软件使用的证据表。`samples.tsv` 至少包含 `sample_id` 列，示例见 [样本表](tests/fixtures/sample_manifest.tsv)。

```bash
genearbiter extract-short-read \
  --sample-manifest samples.tsv \
  --gff current=old_annotation.gff3 \
  --gff ToolA=tool_a.gff3 \
  --gff ToolB=tool_b.gff3 \
  --sj-out sample1=sample1.SJ.out.tab \
  --sj-out sample2=sample2.SJ.out.tab \
  --out-dir evidence/short_read

genearbiter validate-evidence \
  --strict \
  --evidence-dir evidence/short_read
```

输出 `sample_manifest.tsv`、`merged_splice_junctions.tsv` 和 `junction_support_by_model.tsv`。默认支持阈值为 3 条 reads、至少 1 个样本，可通过 `--min-junction-read-count` 和 `--min-sample-support-count` 调整。完整演示见 [短读长示例](examples/short_read/README.md)。

### 5.2 运行注释整合

替换以下示例中的文件路径，并指定一个尚不存在的输出目录：

```bash
genearbiter run-files \
  --current old_annotation.gff3 \
  --candidate ToolA=tool_a.gff3 \
  --candidate ToolB=tool_b.gff3 \
  --genome genome.fa \
  --evidence splice_junctions=evidence/short_read/merged_splice_junctions.tsv \
  --evidence model_junction_support=evidence/short_read/junction_support_by_model.tsv \
  --profile local_rule \
  --out-dir results/my_species
```

按数据情况添加其他证据：

```text
--evidence protein_gff=protein_alignment.gff3
--evidence long_read_support_dir=long_read_support
```

没有的证据省略对应参数。`run-files` 自动生成本次配置，并依次完成候选处理、证据汇总、仲裁和结果导出。

### 5.3 使用远程模型

将 `--profile local_rule` 替换为远程 profile。v0.4.1 提供 `deepseek_flash`、`deepseek_v4_flash`、`deepseek_flash_thinking` 和 `deepseek_pro` 配置。

API key 从环境变量读取，可在终端输入：

```bash
read -r -s -p '请输入 API key: ' DEEPSEEK_API_KEY
export DEEPSEEK_API_KEY
```

然后运行 `run-files`，选择所需 profile 和新的输出目录。配置文件模式中，对应设置为 `api.profile` 和 `api.api_key_env`。

### 5.4 配置文件模式

需要固定参数、设置导出策略或按步骤执行时，使用 JSON/YAML 配置：

```bash
genearbiter validate-config --strict --config configs/example.json
genearbiter plan --config configs/example.json
genearbiter run --config configs/example.json
```

使用前将 [示例配置](configs/example.json) 的输入、运行目录和参数替换为自己的数据。`project.root` 相对于配置文件所在目录解析，输入和输出的相对路径再以 `project.root` 为基准。

主要配置包括 `gffs`、`evidence`、`api`、`outputs`、`preprocess`、`scoring`、`export`、`policy_export` 和 `release_gff_qc`。其中 `policy_export` 控制额外导出筛选。自 v0.4.1 起，启用该步骤时，待验证的替换提案必须有 `strong` 证据才会进入策略导出，否则保留原有注释。`run-files` 默认不启用这一层。

## 6. 输出结果

`run-files` 默认将结果组织为：

```text
results/my_species/
├── genearbiter.config.json     # 本次运行配置
├── results/
│   ├── annotation.clean.gff3   # 下游分析使用的结构注释
│   ├── annotation.trace.gff3   # 带来源追踪信息的注释
│   ├── id_mapping.tsv.gz      # 新旧 ID 和候选来源映射
│   └── run_summary.txt        # 运行摘要
└── work/                      # 各步骤中间结果和日志
```

| 文件 | 用途 |
| --- | --- |
| `annotation.clean.gff3` | 用于后续序列提取、表达分析等常规注释处理 |
| `annotation.trace.gff3` | 结构和 ID 与 clean 版一致，附带 gene/transcript 的精简来源信息 |
| `id_mapping.tsv.gz` | 查询发生变化的旧 ID、入选候选来源 ID 与最终 ID 的对应关系；原样保留的旧 ID 不重复列出 |
| `run_summary.txt` | 查看裁决方式、编码质控开关、输出位置及映射记录数等 |
| `genearbiter.config.json` | 查看本次实际使用的输入和参数 |

工作目录保存标准化候选、候选质量表、区域与模型表、证据卡片、裁决记录、区域选择表、导出中间结果和日志。区域选择表位于 `work/04_final_calls/<strategy>/final_annotation_calls.tsv`，默认 `<strategy>` 为 `genearbiter_default`。

配置模式的结果位于 `outputs.run_dir`，具体文件路径在执行完成后输出。

## 7. 软件模块

| 模块 | 主要职责 |
| --- | --- |
| [`cli.py`](genearbiter/cli.py) | 命令解析、配置读取、流程调度和结果收集 |
| [`gff_normalize.py`](genearbiter/gff_normalize.py) | 候选 GFF 标准化 |
| [`short_read.py`](genearbiter/short_read.py) / [`evidence_validation.py`](genearbiter/evidence_validation.py) | 短读长证据整理及证据格式检查 |
| [`candidates/`](genearbiter/candidates/) | 候选结构、编码质量和入选资格检查 |
| [`build_arbitration_cards.py`](genearbiter/common/build_arbitration_cards.py) | 局部区域、候选注释集与完整证据卡片构建 |
| [`decision_card_core.py`](genearbiter/common/decision_card_core.py) | 候选比较、决策卡片与自动决策 |
| [`run_decisions.py`](genearbiter/common/run_decisions.py) | 本地规则及远程模型裁决 |
| [`build_final_calls.py`](genearbiter/common/build_final_calls.py) | 区域选择结果汇总 |
| [`export_proposal_gff.py`](genearbiter/common/export_proposal_gff.py) / [`export_policy_gff.py`](genearbiter/common/export_policy_gff.py) | 注释导出与策略筛选 |
| [`reconcile_ids.py`](genearbiter/common/reconcile_ids.py) / [`release_gff.py`](genearbiter/common/release_gff.py) | ID 衔接、GFF3 整理和最终输出 |
