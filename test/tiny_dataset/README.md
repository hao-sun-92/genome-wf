# tiny_dataset — 冒烟测试数据集

本目录为 genome_wf / analysis_wf 的端到端冒烟测试提供输入数据。
**全部为合成序列**，不携带任何真实（未发表）数据，可安全进入公开仓库。

## 内容

| 文件 | 说明 |
|---|---|
| `make_synthetic_genomes.py` | 生成 5 个合成基因组（SYN1-SYN4 物种组 + SYN_OUT 外群，各约 350 kb） |
| `genomes/` | 生成的 FASTA（运行生成脚本后出现，不随仓库分发，可随时再生成） |
| `metadata.csv` | 代表基因组元数据（Genome, Is_Rep 两列，全 1 表示全部参与分析） |
| `calibration.tsv` | 分子钟校准示例（outgroup / mrca / root，宽松先验，仅供 full 模式） |

## 设计要点

- 基因组由 ~220 个共享基因家族 + 每基因组独有基因 + 随机 spacer 构成
- 家族内碱基替换率随"演化距离"增大（物种组 3% → 组间 6% → 外群 12%）
- 基因带典型细菌结构（ATG 起始、终止密码子、AGGAGG RBS），Prodigal 可正常预测
- 家族跨基因组共享，保证 OrthoFinder / fastANI / MAFFT / IQ-TREE 有可用信号

## 用法

生成基因组（确定性，seed=42 可复现）：

```bash
python test/tiny_dataset/make_synthetic_genomes.py --outdir test/tiny_dataset/genomes
```

一键冒烟（需已按 install.sh 装好 conda 环境）：

```bash
bash test/run_smoke_test.sh          # quick: 自检 + Step 1-3 + 结果断言
bash test/run_smoke_test.sh full     # full: quick + OrthoFinder/MAFFT/IQ-TREE
```

Windows 下对应 `test\run_smoke_test.bat`。

用真实数据跑全链（数据不出本机）：

```bash
python genome_wf.py -i <真实基因组目录> -o <输出目录> --metadata <metadata.csv> --run-analysis
```
