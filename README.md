# genome-wf

细菌基因组泛基因组分析一站式流水线：从原始基因组 FASTA 到物种分化时间、基因家族扩张收缩、功能富集与论文级图表，两个入口脚本 + 一个网页平台完成全部流程。

## 功能总览

| 入口 | 功能 |
|---|---|
| `genome_wf.py` | 主流程：质检 (CheckM2/barrnap/tRNAscan-SE) → 基因预测 (Prodigal) → ANI/AAI (FastANI+CompareM) → 功能注释 (EggNOG / RGI / antiSMASH) → OrthoFinder 直系同源 → MAFFT 比对 → IQ-TREE 建树 → MCMCtree 分化时间 → CAFE5 基因家族扩张收缩 |
| `analysis_wf.py` | 下游分析总成：论文补充表 (TableS1-S5)、CAFE5 枝级扩张收缩表、节点年龄汇总、ARG 矩阵与机制分类、功能富集、软件版本清单，以及 chronograms / expansion-contraction / rho 敏感性等 R 出图模块 |
| `webapp/` | Streamlit 网页平台：表单配置并运行上述两个脚本，实时日志、模块可用性检查、结果在线预览与打包下载 |

## 环境要求

- Linux / macOS / WSL2，推荐 8 核以上
- conda（miniforge/miniconda/mamba 均可）
- Python ≥ 3.9（运行入口脚本）

## 快速开始

```bash
# 1. 创建 5 个 conda 环境（mamba 约 5-15 分钟，conda 约 20-40 分钟，视网速而定；
#    脚本会自动优先使用 mamba，未安装时自动装进 base 环境）
bash install.sh

# 2. 自检环境与工具
conda run -n genome_wf python setup/check_install.py

# 3.（可选）下载 EggNOG / CARD 数据库
conda run -n genome_wf python setup/download_databases.py --db-root ~/databases
```

主流程一条命令跑完（含下游分析）：

```bash
python genome_wf.py -i genomes/ -o results/ -t 16 --run-analysis
```

常用参数：

```bash
# 化石校准与外群均在 calibration.tsv 中指定，止步于建树
python genome_wf.py -i genomes/ -o results/ \
    --calibration-file calibration.tsv \
    --stop-at 8
```

输入文件模板见 `templates/` 目录，可直接复制修改使用：

- `calibration_template.tsv` — 分子钟校准与外群配置（Tab 分隔三列：Type/Targets/Calibration；outgroup 行同时替代 `--outgroup` 参数；年龄单位为 100 Myr）
- `metadata_template.csv` — CAFE5/BAMM 代表基因组配置（Genome,Is_Rep 两列；仅做分化时间分析时无需提供）

下游分析可单独运行任意模块：

```bash
# 查看当前结果目录下哪些模块可运行
python analysis_wf.py -r results/ --list

# 运行全部可运行模块
python analysis_wf.py -r results/ --all

# 只跑节点年龄与 CAFE5 枝级表
python analysis_wf.py -r results/ -m mcmctree_node_ages -m cafe_branch_table \
    --name Photobacterium --outgroup "^Shewanella |^Vibrio "
```

网页平台：

```bash
streamlit run webapp/app.py
```

## 冒烟测试

`test/tiny_dataset/` 提供确定性合成基因组生成器（5 个 ~377 kb 人工基因组，不含任何真实数据），一键验证安装与主流程：

```bash
bash test/run_smoke_test.sh        # quick：自检 + 质检 + ANI
bash test/run_smoke_test.sh full   # 完整跑到 IQ-TREE 建树
```

在 Linux/WSL 环境 full 模式实测通过（6/6），对应工具版本见 `setup/software_versions_smoke_test.json`。

## 目录结构

```
├── genome_wf.py            # 主流程
├── analysis_wf.py          # 下游分析总成（模块调度器）
├── *_cli.R                 # 参数化 R 出图/汇总脚本（由 analysis_wf 桥接调用）
├── envs/                   # 5 个 conda 环境定义 (genome_wf/ov/egg/rgi/antismash)
├── templates/              # 输入文件模板（校准/外群、代表基因组）
├── cloud_platform/         # 在线多用户任务平台（FastAPI 服务端 + Worker 执行端 + 网页）
├── setup/                  # 安装自检、数据库下载、版本清单、代谢基因集配置 (metabolism_gene_sets.json)
├── test/                   # 合成数据冒烟测试
└── webapp/                 # Streamlit 网页平台
```

其余根目录脚本为流水线内部组件或独立小工具（CAzy/COG/KEGG 统计、BGC 统计、系统发育图等），均可单独调用 `--help` 查看。

## 引用

如本工具对您的研究有帮助，欢迎引用本仓库。论文方法学描述素材可参考 `genome_wf.py` 各步骤 docstring 与运行日志（自动记录软件版本与参数）。

## License

[MIT](LICENSE)
