> **⚠️ 研究软件——不是医学检测。** DeepCatch **未经**临床验证，**不是**医疗器械，**未获** FDA 批准，**不适用于**生产环境。仅供方法学研究——不是临床检测，不用于患者。

---

# 🧬 DeepCatch — 开放数据 cfDNA 方法学基准

> ⚠️ **简体中文翻译 / Simplified Chinese Translation**
> 本文档是 [README.md](README.md) 的简体中文译版。**如与英文原版存在任何不一致，以英文原版为准。**
> 翻译者注：技术术语（API、AUC、OOF、LLR、CADD、AlphaMissense、BAM、FASTQ、cfDNA、ctDNA 等）保留英文原文。

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-green.svg)](https://www.python.org/)
![Tests](https://img.shields.io/badge/Tests-1218%20collected-blue)
[![Real-data CI](https://img.shields.io/badge/Real_data_CI-see%20results%2F-lightgrey)](results/)
[![Model Card](https://img.shields.io/badge/Model_Card-MODEL.md-blue)](MODEL.md)
[![Docs](https://img.shields.io/badge/Docs-rollroyces.github.io-blue)](https://rollroyces.github.io/deepcatch/)
[![Ultra-Early Readiness](https://img.shields.io/badge/Ultra--Early-Status-yellow)](ULTRA_EARLY_READINESS.md)

**DeepCatch 是一个用于从游离 DNA（cfDNA）做多癌种早期检测（MCED）的开源研究框架**——cfDNA 是细胞释放到血液里的短 DNA 片段。它读的是这些片段**怎么被切开、落在基因组的什么位置**（片段组学），再加一个突变 panel 通道和一个甲基化通道，然后只用公开数据回答一个问题：**把模型换到一个它从没见过的研究上，癌症信号还在不在？**

**目前的诚实答案：在研究内部很强，跨研究只部分成立，在临床上尚未被证明。**

| 测了什么 | 结果（AUC） | 说人话 |
|---|---:|---|
| 癌症 vs 健康，627 份公开血浆样本，交叉验证 | **0.9684** | 在它自己用来训练的数据里，模型把癌症样本排在健康样本前面的概率约 97% |
| 一个从未训练过的全基因组研究（n=31） | **0.9444** | 信号确实能迁移到新研究 |
| 第二个从未训练过的全基因组研究（n=52） | **0.708** | ……但迁移得并不均匀 |
| 留一研究外推：用 121 样本的研究训练，在 506 样本的研究上测试 | **0.6805** | 只从一个小研究学，迁移到另一个就弱得多；反方向（506 → 121）强得多，所以这个数字取决于你从哪个研究学——两个方向都在 [`docs/CROSS_STUDY_LOSO.md`](docs/CROSS_STUDY_LOSO.md) |
| 标签打乱——"到底有没有信号"的对照 | **0.4460** | 把标签打乱后什么都不剩，所以 0.9684 不是流水线造出来的假象 |

**它不是什么：** 临床检测、筛查测试，或已验证的产品。这里没有任何一项跑在临床血浆上——每个数字都来自公开研究数据（FinaleDB、TCGA、GEO），并且都能追溯到一个已提交的 JSON artifact。

**论文：** [`paper.md`](paper.md)（JOSS 格式）· [`paper/METHODS_PAPER.md`](paper/METHODS_PAPER.md)（长文方法学论文）· [`paper/paper.tex](paper/paper.tex)（预印本源文件，由 CI 编译）——投稿指南见 [`paper/README.md`](paper/README.md)。

---

## 从这里开始

| 你是…… | 去哪 |
|---|---|
| 第一次来，想要五分钟版本 | [它做什么](#它做什么) → [数字说明](#数字说明) → [已被排除的可能](#已被排除的可能) |
| 要核查这些论断的评审 | [头条结果](#头条结果) · [`docs/CROSS_STUDY_BENCHMARK.md`](docs/CROSS_STUDY_BENCHMARK.md) · [`docs/EXTERNAL_VALIDATION.md`](docs/EXTERNAL_VALIDATION.md) · [`MODEL.md`](MODEL.md) · [`REVIEWERS.md`](REVIEWERS.md) |
| 想把它跑起来 | [安装](#安装) → [快速上手](#快速上手) → [`USAGE.md`](USAGE.md) |
| 有血浆样本的湿实验／临床团队 | [招募血浆队列](#招募血浆队列) |
| 找论文或引用信息 | [`paper.md`](paper.md) · [`CITATION.cff`](CITATION.cff) · [许可与引用](#许可与引用) |
| 来看代码 | [仓库结构](#仓库结构) · [`docs/MODULE_REFERENCE.md`](docs/MODULE_REFERENCE.md) · [运行测试](#运行测试) |

---

## 它做什么

| 通道 | 测的是什么 | 我们知道什么 |
|---|---|---|
| **片段组学**（主通道） | cfDNA 片段怎么被切开、落在基因组哪里：5 Mb / 100 kb 分箱比值与覆盖度（DELFI）、片段长度分布（FSD-196）、核小体定位、4-mer 末端基序 | 627 份公开样本上合并 **AUC 0.9684**；两个从未训练过的研究上 **0.9444** 与 **0.708**；留一研究外推 **0.6805** |
| **突变 panel** | 5,738 个真实 TCGA-LUAD 突变，按 CADD 预测的有害性取 Top-20，以对数似然比打分 | 0.1% ctDNA 下 **AUC 0.921**——这是*体外* spike-in 稀释，不是临床血浆 |
| **甲基化** | 用 FinaleMe 从公开片段文件解码每 CpG 甲基化 | 提取路径端到端跑通，且该通道**被实测为零结果**——见[已被排除的可能](#已被排除的可能) |
| **融合** | 把各通道合起来 | 正则化晚期融合达到 **0.9825**，贝叶斯模型平均 **0.9650**；神经编码器做不到（0.554，对比线性基线 0.910） |
| **纵向追踪** | 在系列抽血上做贝叶斯卡尔曼滤波——提案中 CET 流水线的 "Stage 2" | 只有架构：合成数据，也没有可评估它的系列临床采样 |
| **组织来源** | cfSort 风格、29 种组织的解卷积 | 只有合成图谱 |

**架构层面的提案是两阶段 CET 流水线**（Capture → Enhance → Triage）：Stage 1 融合各模态，Stage 2 跨抽血追踪同一患者，Triage 把后验与阈值比较。Stage 1 现在跑在真实数据上；Stage 2 没有。细节见 [`docs/V3_DESIGN.md`](docs/V3_DESIGN.md)。

<details>
<summary>技术细节：每个通道做什么，带开关与文件路径</summary>

- **多模态片段组学**——DELFI（5Mb / 100kb 分箱比值）、MFS、核小体定位、FSD 直方图、THEMIS 4-mer 末端基序频次——融合成每样本约 70 维的特征向量。
- **跨研究癌症检测**——在开放数据 cfDNA（FinaleDB 出版物 6 + 8，n=627 样本，覆盖 8 种癌症 + 健康）上做 5 种子 × 5 折的合并 OOF；`scripts/cross_study_finallydb.py` 带 `--gc-correction`（默认开启）和 `--include-motifs` 开关。
- **在从未训练过的公开数据上做外部验证**——在 FinaleDB 出版物 6+8（n=627）上训练，在从公开 API + S3 抓取的出版物 1/7/9 上测试（无需 IRB）：出版物 7（WGS，n=31）上 **AUC 0.9444** [0.8731, 1.0]，出版物 1（WGS，n=52）上 0.708，在同时含两类样本的出版物上合并为 0.7385；全外显子组出版物只部分迁移（乳腺癌 0.6938，前列腺癌 0.7127）——这既是研究迁移，也是检测平台迁移。
- **诚实的混杂对照**——真实混杂对照（癌症=研究 A，健康=研究 B）在按研究 z-score harmonization 下塌缩到约 0.50；置换标签零假设是 0.446，而在这一配对设计下它*实测*的零假设是 0.4063 ± 0.1143（不是 0.5），因此该对照要对着实测零假设读，而不是对着随机。
- **突变知情检测 panel**——TCGA 导出的 LUAD panel，含 CADD-PHRED 打分的 Top-K=20 选择；在合成 cfDNA 稀释（spike-in，不是临床血浆）上 0.1% ctDNA 时 AUC 0.92。
- **肿瘤盲 + 突变融合**——片段组学 + 突变通道的朴素平均在 627 队列上达到 AUC 0.988（一个 what-if 配对——突变通道是校准到 AUC 0.92 的，并未配对）。
- **在这个样本量下真正有效的晚期融合**——神经编码器在诚实的配对队列上只有 0.554，而 LR 基线是 0.910；正则化晚期融合在同样的折上达到 **0.9825 ± 0.0094**，贝叶斯模型平均达到 **0.9650 ± 0.0089**（`src/foundation/regularized_fusion.py`）。
- **纵向贝叶斯卡尔曼**——仅有架构（合成数据，未经血浆验证）；CET 流水线（Capture → Enhance → Triage）为系列季度采样而设计。
- **在真实公开数据上做甲基化提取——并且是一个被实测出来的零结果**——FinaleMe 在 FinaleDB 片段文件上端到端运行（片段 → BAM → 每 CpG 矩阵 → WGBS prior → HMM 解码）。在 31 个真实样本（出版物 7，18 例结直肠癌 / 13 例肝移植）上，解码 β 汇总达到 LOO AUC 0.9444——*恰好*等于覆盖 CpG 计数本身的 AUC，也等于每 CpG 观测数本身的 AUC；在两组都有覆盖的 103,863 个位点上，每个位点只用覆盖它的样本检验，癌症与对照的中位差恰好为 0.0（置换 p = 1.0）。公开文库在约 300 bp 处做了大小选择，每 CpG 只给出 1.09 个观测，因此 FinaleMe 读取的消化特征并不存在。提取路径是通的；**该通道不是一个经过验证的特征**——见 [`docs/METHYLATION_PIPELINE.md`](docs/METHYLATION_PIPELINE.md)。

</details>

---

## 数字说明

**怎么读下面这些数字**

- **AUC**——0.5 相当于掷硬币，1.0 是完全分开。AUC 0.9684 的意思是：随机取一份癌症样本和一份健康样本，模型把癌症那份排在前面的概率是 96.8%。
- **sens@99% spec**——"99% 特异度下的灵敏度"：100 个健康人里有 1 个被误报，这个数字是在那种设定下能抓住多少癌症。筛查类检测靠的是这个数，不是 AUC。
- **n=627**——来自两个公开研究（FinaleDB 出版物 6 和 8）的 627 份血浆样本，8 种癌症加健康对照。
- **"合并 OOF"**——5 种子 × 5 折合并的折外预测：每份样本都由没见过它的模型打分，但这些样本仍然来自同样那两个研究。

### 头条结果

| 设置 | 合并 AUC | 合并 sens@99% spec | 说明 |
|---|---:|---:|---|
| **基线**（5 通道，无 GC，无基序） | 0.9770 ± 0.0013 | 0.785 | 旧数字；被 GC 噪声抬高 |
| **+ GC / mappability 校正**（`--gc-correction`，默认） | **0.9684 ± 0.0027** | 0.700 | 诚实的基线；移除已知的批次代理 |
| **+ 4-mer 末端基序**（`--include-motifs`） | **0.9761 ± 0.0030** | — | 比 GC 校正基线高 +0.0077；去掉 GC 轴代理后提升更大 |
| **置换标签零假设对照** | **0.4460** | 0.0 | 批次与折身份的零假设地板（<0.55 为通过） |
| **真实混杂对照**（癌症=A、健康=B，已 harmonize） | **0.484** | — | 塌缩到随机——信号确实是癌症 vs 健康 |
| **真实混杂，不做 harmonization** | 0.999 | — | 批次效应上限（负对照） |
| **外部验证**（训练 6+8 → 测试留出出版物 7，WGS） | **0.9444** [0.8731, 1.0] | 0.8731 | n=31，从未训练过——[`docs/EXTERNAL_VALIDATION.md`](docs/EXTERNAL_VALIDATION.md) |
| *外部，第二个 WGS 出版物*（训练 6+8 → 测试出版物 1） | *0.708* [0.5148, 0.9012] | 0.5148 | n=52，43 癌症 / 9 对照，13 种癌 |
| *外部，全外显子出版物*（训练 6+8 → 测试出版物 9） | *0.6938 / 0.7127* | — | 仅癌症队列；检测平台迁移（WES≠WGS）削弱了迁移 |

全部数字来自 [`results/cross_study_finallydb*.json`](results/)，可由 [`scripts/cross_study_finallydb.py`](scripts/cross_study_finallydb.py) 复现。另见：[`docs/CROSS_STUDY_BENCHMARK.md`](docs/CROSS_STUDY_BENCHMARK.md)、[`docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md`](docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md)、[`docs/CROSS_STUDY_BENCHMARK_with_motifs.md`](docs/CROSS_STUDY_BENCHMARK_with_motifs.md)。

> **诚实的范围**：在训练模型的同一个队列上做开放数据的跨出版物 OOF。**不是**外部验证队列。**不是**临床血浆。**不用于**临床决策。

**三件事让这个基准不同于单队列 AUC**

- **带两个独立混杂对照*和*一个真实外部队列。** [`docs/CROSS_STUDY_BENCHMARK.md`](docs/CROSS_STUDY_BENCHMARK.md) 表明合并的 0.97 AUC 在按研究 harmonization 之后依然成立（真实混杂 AUC 0.50 vs 不做 harmonization 的 0.999）——信号是癌症，不是批次。[`docs/EXTERNAL_VALIDATION.md`](docs/EXTERNAL_VALIDATION.md) 走得更远：模型训练于出版物 6+8，测试于它从未见过的出版物，在一个留出的全基因组出版物上达到 **0.9444** [0.8731, 1.0]，在第二个上为 0.708 [0.5148, 0.9012]——而且同样重要的是，在留出的全外显子出版物上*失败*（在训练阈值上灵敏度 0.6569），这是任何内部交叉验证都无法显示的。
- **GC 轴的发现（提交 c782efc）。** 旧版基线 0.9770 被 GC / mappability 噪声抬高约 0.009；加上 `--gc-correction`（现为默认）后得到诚实的 0.9684 ± 0.003。[`docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md`](docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md) 和 `ablation.cast` 有完整讲解。
- **一个 shell 脚本即可复现，而且脚本会自我校验。** `paper/REPRODUCE.sh` 重新生成 §3 的每一个 artifact，然后*证明*重新生成的数字与已提交的一致（`scripts/reproduce_check.py` 逐个数字比对，而不是逐个文件比对）。消融 artifact 已作为 `results/cross_study_finallydb_*.json` 提交。驱动脚本需要哪些数据、如何指向你自己的特征缓存，见 [`paper/REPRODUCE.md`](paper/REPRODUCE.md)。

**两个主研究之外。** **另外五个公开血浆队列**已用本仓库自己的协议、每个队列各配一个混杂对照完成评分：一个 ccRCC 队列（排序可以迁移）、一个带分级肿瘤负荷的结直肠队列（分数跟随肿瘤负荷）、一个遗传性癌症筛查队列（null 说的是数据、不是模型）、一个末端基序队列（研究结构压过了类别效应），以及一个治疗反应队列（队列的结构是采集中心、不是治疗反应）。见 [`docs/PUBLIC_DATA_SOURCES.md`](docs/PUBLIC_DATA_SOURCES.md) §6。逐出版物的就绪状态（FinaleDB API/S3）在 [`docs/PUBLICATION_READINESS.md`](docs/PUBLICATION_READINESS.md)。

---

## 已被排除的可能

一个基准的价值，取决于它试过要打破什么。下面是对照与失败，说人话版。

| 检查 | 结果 | 意味着什么 |
|---|---:|---|
| **标签打乱** | AUC **0.4460** | 把癌症／健康标签打乱，分数就塌了。流水线没有在制造信号。 |
| **真实混杂对照**（癌症全来自研究 A，健康全来自研究 B） | harmonize 后 AUC **0.484**；不做 harmonization 是 **0.999** | 做了 harmonization，模型分不清两个研究，所以 0.9684 是癌症 vs 健康、不是批次。0.999 是单靠批次就能给出的分数。 |
| **配对融合设计上的实测零假设** | **0.4063 ± 0.1143** | 在这个设计上零假设低于 0.5，所以对照要对着实测零假设读，而不是对着随机。 |
| **留出的全外显子研究** | 训练阈值下灵敏度 **0.6569** | 检测平台一变（WES ≠ WGS），迁移就失败。内部交叉验证永远显示不出这一点。 |
| **甲基化通道** | LOO AUC **0.9444**——与覆盖度基线完全相同；**103,863** 个位点上中位差 **0.0**（p = 1.0） | 这个通道测的是建库方式，不是癌症。提取路径是通的；特征不成立。 |
| **遗传性癌症筛查队列**（99 份血浆） | 跨队列 AUC **0.4506**；在该队列*内部*拟合的模型只到 **0.5465** | 低负荷筛查队列在这些通道里根本没有类别信号。这是在说数据。 |
| **无亚硫酸氢盐（FRAGMA 式）消融** | 三种融合模式都是 **0.9444**；深度匹配后被覆盖 CpG 计数是 **0.5000**，承载分离度的是观测深度 **0.9444** | 由断裂推断的通道复现了显式通道的分数——因为在这个队列上两者都是建库检测器。 |
| **神经基础编码器** | **0.554**，对比逻辑回归基线 **0.910** | 在这个样本量下深度编码器会过拟合。它没就绪；围绕它的融合层就绪了。 |

---

## 论文里的图

下面两张图就是论文里的那两张：按印刷尺寸绘制——8 号字、300 DPI——并且是从已提交的 artifact 读出来的。图里没有一个数字是手画的，两张图也都能在不重跑验证的情况下重绘。

**图 1——突变 panel 对 ctDNA 肿瘤分数的响应。** 20 个真实 TCGA-LUAD 病人（5 个种子，种子间的均值 ± 标准差）上，检测 AUC 随肿瘤分数的变化。panel LLR 在 TF ≥ 1% 时完全分开，在 0.1% 时仍保持 AUC 0.921；变异检测者要到 10% 才饱和；而单看检出的变异数始终停在接近随机的位置（0.55–0.73）。

![Detection AUC against ctDNA tumour fraction](results/real_tcga_performance.png)

**图 2——开放数据队列上的跨研究片段组学通道**（FinaleDB 出版物 6+8，有特征的样本 n=627，已做 GC 校正）。(a) 合并的 out-of-fold AUC，逐种子画出：GC 校正后的 harmonise 流水线（0.9684）对照同一条流水线不做 GC 校正的结果（0.9567）；点是各个种子，柱子是其均值。(b) 三个固定特异度水平上的合并敏感度。(c) 同样三条曲线，按最大的五种癌症拆开。

![Cross-study fragmentomics performance on the open-data cohort](docs/figures/paper_crossstudy.png)

```bash
python3 real_tcga_validation.py --plot-only   # → results/real_tcga_performance.png
python3 scripts/plot_figures.py               # → docs/figures/*.png
```

---

## 招募血浆队列

**本项目有分析流水线，但没有临床血浆。** 这里发布的一切都跑在公开数据上（FinaleDB、TCGA、GEO），因此无法说明真实筛查人群上的表现。如果你做 cfDNA 测序并且有带癌症/对照标签的队列，**你正是本项目需要的合作者**——而分析这一侧已经建好、验证过并且开源。

以下工作已经就绪，所以合作是从一个可用的基线开始，而不是从零开始：

| 组成 | 状态 |
|---|---|
| 5 通道 DELFI 特征提取器（5 Mb / 100 kb 比值 + 覆盖度，FSD-196） | 就绪，自包含（`src/fragmentomics/finale_features.py`） |
| 带按研究 harmonization 与两个混杂对照的跨研究基准 | 就绪（`scripts/cross_study_finallydb.py`） |
| 留一研究外推测量 | 就绪（`scripts/cross_study_loso.py`） |
| 公开外部队列抓取器（无需 IRB、无需数据使用协议） | 就绪（`scripts/fetch_external_cohort.py`） |
| 带 CADD / AlphaMissense 加权的突变 panel LLR | 就绪（真实 TCGA-LUAD，0.1% ctDNA 下 AUC 0.921） |
| 正则化晚期融合 / 贝叶斯模型平均 | 就绪（`src/foundation/regularized_fusion.py`） |

**合作者提供**：队列（血浆 + 标签 + 分期），以及临床解读。**我们提供**：特征提取、harmonization、统计协议（DeLong CI、sens@spec 网格、筛查流行率下的 PPV、留一队列外推）以及代码。

**一件把请求变得更精确的实测结果。** 我们已经给一个真实的遗传性癌症筛查队列打了分（99 份血浆，Zenodo 10.5281/zenodo.15109495），发现它的癌症/对照标签在这五个通道里**根本没有类别信号**（跨队列 AUC 0.4506，CI95 [0.3343, 0.5669]）：在该队列**内部**拟合并交叉验证的模型只到 AUC 0.5465，CI95 [0.4319, 0.6612]（`results/external_cohort_zenodo_phts.json`）。depositor 论文里的效应确实在，但只出现在肿瘤负荷最高的那个臂（short/long ratio，AUC 0.6455，CI95 [0.5008, 0.7901]）。所以**低负荷的筛查队列不是本项目需要的**——需要的是带有**分级肿瘤负荷**的队列，因为信号跟随的正是那个轴。我们现在给每一个队列都加上同一个对照（队列内部拟合的模型），这样 null 才能被读成「这份数据没有信号」，而不是「我们的模型迁移不过去」。

按"解锁最多"排序的有用范围：

1. **带肿瘤负荷轴的血浆**——每份样本的 ctDNA 浓度／肿瘤分数，或分期。这才是让队列有信息量的东西；低负荷人群里的二元癌/非癌标签不行。
2. **非配对血浆，癌症 + 非癌症**（任何癌种）——足以用与公开队列相同的外部验证协议跑一遍。
3. **系列抽血**（同一患者随时间多次采样）——这正是纵向 Stage-2 追踪器目前完全无法评估的东西。
4. **Stage I 与晚期标签**——分期拆解已经实现，只等数据。
5. **配对肿瘤组织**——可用肿瘤特异的片段组学，而不是与肿瘤无关的片段组学。

全部内容采用 MIT 许可，仓库里每一个数字都可以追溯到一个已提交的 JSON artifact，因此合作者可以在决定之前把整套分析从头到尾审一遍。贡献模式见 [`TEAM.md`](TEAM.md) §2，环境设定、测试与导入队列的步骤见 [`CONTRIBUTING.md`](CONTRIBUTING.md)，验证计划见 [`docs/PRODUCTION_ROADMAP.md`](docs/PRODUCTION_ROADMAP.md)。

**如何联系**：开一个 *External cohort validation (collaboration)* issue——模板只索取队列元数据，因此患者数据永远不需要离开你的机构。关于分析本身的问题更适合发在 [Discussions](https://github.com/rollroyces/deepcatch/discussions)。代码贡献请遵循 [`CONTRIBUTING.md`](CONTRIBUTING.md) 与 [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md)。

---

## Demo（3 段真实浏览器录屏）

三段真实的 GUI 演示，用浏览器自动化录制——每一帧都是用 `browser_exec` 拍下的真实截图（真实 Chromium 驱动真实的公开站点、真实的 JupyterLab 实例和真实的 FastAPI 服务）。不需要终端回放，不依赖 JS，没有编造的幻灯片。Notebook 演示内联渲染已提交的 `docs/figures/` 图；webapp 演示展示 `POST /predict` 的实时 FastAPI Swagger UI 及其返回的 JSON。

> **Demo 不变式：**你在录屏里（以及下方头条表格里）看到的每一个数字，都可以由 `scripts/` 和已提交的 JSON 重现。没有编造的数字。没有临床解读。

| # | 录屏 | 展示了什么 | 观看 |
|---|---|---|---|
| 1 | GitHub + 文档站导览（约 21 秒） | 真实 Chromium 驱动 `github.com/rollroyces/deepcatch` 与已部署的文档站 | [▶ WebM](docs/demo/install_demo.webm) · [MP4](docs/demo/install_demo.mp4) · [GIF](docs/demo/install_demo.gif) |
| 2 | 带内联图的 Notebook 分析（约 24 秒） | `notebooks/deepcatch_quickstart.ipynb` 跑在 `src/fragmentomics` 上，在 JupyterLab 中实时录制 | [▶ WebM](docs/demo/notebook_demo.webm) · [MP4](docs/demo/notebook_demo.mp4) · [GIF](docs/demo/notebook_demo.gif) |
| 3 | Web 应用 + Swagger UI（约 18 秒） | 真实的 `uvicorn api.main:app` 服务：在 Swagger UI 里执行 `POST /predict` 并显示返回的 JSON | [▶ WebM](docs/demo/webapp_demo.webm) · [MP4](docs/demo/webapp_demo.mp4) · [GIF](docs/demo/webapp_demo.gif) |

> **三段视频全部是真实 `browser_exec` 截图（真实 Chromium 实例）的合成**——不是编造的幻灯片演示。原始的终端 asciicast 保留在 [`docs/demo/terminal/`](docs/demo/terminal/) 中供参考。

<details>
<summary>每段录屏逐帧的内容</summary>

**1. GitHub + 文档站导览（约 21 秒）**

`browser_exec` 访问了 `github.com/rollroyces/deepcatch` 和 `rollroyces.github.io/deepcatch/`，并截取了仓库首页、README 安装章节、文件列表、语言统计和已部署的文档首页。编译为 WebM。

[![Watch the GitHub + docs walkthrough (~21s)](docs/demo/install_demo_thumb.png)](docs/demo/install_demo.webm)

**2. 带内联图的 Notebook 分析（约 24 秒）**

新的 `notebooks/deepcatch_quickstart.ipynb` 跑在已安装的 `deepcatch.fragmentomics` 包上——片段长度合成、FSI 计算、5-mer 末端基序频次，以及四张已提交的基准图。在 `127.0.0.1:8889` 的 JupyterLab 中实时录制。

[![Watch the Jupyter notebook walkthrough (~24s)](docs/demo/notebook_demo_thumb.png)](docs/demo/notebook_demo.webm)

**3. Web 应用 + Swagger UI（约 18 秒）**

真实的 `uvicorn api.main:app` 服务跑在 `127.0.0.1:8000`。录屏展示了 Swagger UI 展开的 `/predict` 操作、"Try it out" → 可编辑的 JSON body → "Execute" → 服务端返回的实际结果（经典 MDS + 神经概率 + Integrated-Gradients 顶部基序）。

[![Watch the FastAPI Swagger UI walkthrough (~18s)](docs/demo/webapp_demo_thumb.png)](docs/demo/webapp_demo.webm)

</details>

---

## 架构

5 通道片段组学流水线，从测序读段到交叉验证分数：

```mermaid
flowchart LR
    BAM[("BAM / FASTQ<br/>(FinaleDB WGS)")]
    subgraph S1["5-channel profile"]
        M1["5Mb ratio<br/>(DELFI 631 bins)"]
        M2["5Mb coverage"]
        M3["100kb ratio"]
        M4["100kb counts"]
        M5["FSD 5bp histogram<br/>(196 bins)"]
    end
    subgraph S2["Optional channels"]
        M6["256-dim 4-mer motifs<br/>(--include-motifs)"]
        M7["GC / mappability correction<br/>(--gc-correction, default)"]
    end
    subgraph S3["Classifier"]
        LR["LogisticRegression<br/>PCA n=200<br/>per-publication z-score harmonization"]
        OOF["5-seed × 5-fold pooled OOF"]
    end
    BAM --> S1
    S1 --> M6
    S1 --> M7
    S1 --> LR
    LR --> OOF
    classDef mod fill:#fff8c5,stroke:#bf8700
    classDef clf fill:#dafbe1,stroke:#1a7f37
    class M1,M2,M3,M4,M5,M6,M7 mod
    class LR,OOF clf
```

**两阶段 CET**（Capture → Enhance → Triage）是架构层面的提案：Stage 1 通过 Transformer 融合各模态；Stage 2 在系列采样上施加贝叶斯卡尔曼滤波；Triage 把后验与 τ 比较。Stage-1 融合层现在跑在真实数据上（晚期融合与贝叶斯模型平均，见论文 §3.1.1），甲基化 β 值也能从真实公开片段文件推算——但 `src/longitudinal/` 里的 CET Stage-2 追踪器**在合成数据上仍只有架构**（见 [`docs/V3_DESIGN.md`](docs/V3_DESIGN.md)），而且没有可用的系列临床采样来评估它。

---

## 安装

DeepCatch 是**两个仓库加一个数据步骤**。头条数字所用的特征缓存放在**配套的
pipeline 仓库**里，而这个缓存在*两个仓库中都没有*——它是从公开的 FinaleDB API
重建出来的，所以不必手动下载任何东西，也不需要任何凭证。

```bash
# 1. 配套 pipeline —— 先做这个。DeepCatch 的脚本会 import 它的特征读取器与
#    按研究 harmonizer，特征缓存也在这里构建。
git clone https://github.com/rollroyces/cfdna-fragmentomics-pipeline
cd cfdna-fragmentomics-pipeline
python3.11 -m venv .venv && source .venv/bin/activate   # Windows 请用 WSL2
pip install -e .

# 2. 生成特征缓存（627 个样本约 600 MB；原始下载约 100 GB，处理完即删除）。
#    这是唯一耗时的步骤。
python run_cross_study.py --parallel 8 --max-mb 500

# 3. 然后是 DeepCatch 本体。
cd ../deepcatch
python3.11 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"   # 可编辑安装 + CLI 入口；[dev] 额外带上 pytest
```

`dev` extra 会加入 `pytest`（以及 `pytest-cov`、`mypy`）；只装运行时的话用
`pip install -e .`。**下面的测试命令需要这个 extra**——基础安装不含
`pytest`，只装运行时后执行 `pytest -q` 会得到 `No module named pytest`。

两个仓库并排放着，所有脚本与复现 driver 就能自动找到缓存、标签与 sister
pipeline，无需再做任何配置。完整顺序（含各平台注意事项）见
[`USAGE.md`](USAGE.md)，一键复现见 [`paper/REPRODUCE.md`](paper/REPRODUCE.md)，
每个数字所来自的公开档案见
[`docs/PUBLIC_DATA_SOURCES.md`](docs/PUBLIC_DATA_SOURCES.md)。每个通道需要什么
输入数据，见 [`docs/DATA_REQUIREMENTS.md`](docs/DATA_REQUIREMENTS.md)。

**依赖**：运行时安装已带上 NumPy、SciPy、scikit-learn、pandas、matplotlib、
seaborn、requests 与 tqdm——不必手动再装。`statsmodels` 是**选装**：它提供
库内 GC 校正的 LOWESS 平滑，缺少时该校正会退回二次多项式回归。已发表的
cross-study 数字不依赖它：它们的 GC 校正通道是随仓库发布的 artifact
（`scripts/gc_correction.py`），不是运行时算出来的平滑。

**可选**——深度学习（GNN、foundation、组织解卷积）、BAM/FASTQ：
```bash
pip install "torch>=2.0.0" torch-geometric pysam
```

**Docker**（跑的是 bioinformatics validation suite，不是 pipeline——
pipeline 直接在 repo 里跑）：
```bash
docker build -t deepcatch:latest .
# 掛載你自己的目錄：validation suite 會寫入 /app/results，
# 若掛載 repo 的 results/，這次執行就會覆蓋已發布的 artifact。
mkdir -p /tmp/deepcatch-docker-results
docker run --rm -v /tmp/deepcatch-docker-results:/app/results deepcatch:latest
```

**导入库：** 安装的发行包名是 `deepcatch`，其模块以仓库路径导入——
`from src.fragmentomics import ...`；CLI 入口（`deepcatch-tumornaive`、
`deepcatch-fusion`、`deepcatch-decisioncurve`）会作为命令安装。在仓库内部
通常是把 `src/` 放进 `sys.path` 后以 `fragmentomics`、`foundation`、
`methylation_gnn` 等名字导入。

验证安装：
```bash
env -u PYTHONPATH ./.venv/bin/python -m pytest test/test_publication_readiness.py -m "not slow" -q
# → 16 passed
```

---

## 快速上手

### A. 5 通道片段组学（CPU，<2 分钟）

```python
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score

# 5-channel feature matrix — see scripts/cross_study_finallydb.py for the loader
X = np.load("features_5channel.npy")           # shape (n_samples, ~63246)
y = np.load("labels.npy")                       # 1 = cancer, 0 = healthy
X = X[:, X.std(0) > 1e-8][:, :200]              # top-200 variance bins

aucs = []
for tr, te in StratifiedKFold(5, shuffle=True, random_state=42).split(X, y):
    sc = StandardScaler().fit(X[tr])
    clf = LogisticRegression(max_iter=2000).fit(sc.transform(X[tr]), y[tr])
    p = clf.predict_proba(sc.transform(X[te]))[:, 1]
    aucs.append(roc_auc_score(y[te], p))
print(f"AUC {np.mean(aucs):.4f} ± {np.std(aucs):.4f}")
```

### B. 跨研究基准 CLI（头条数字）

需要安装步骤第 2 步生成的特征缓存。

```bash
# Production run (5 seeds × 5 folds, ~5 min on 627 samples)
env -u PYTHONPATH ./.venv/bin/python scripts/cross_study_finallydb.py \
    --publications 6 8 --seeds 42 13 7 99 1234 \
    --include-motifs \
    --out-json results/cross_study_finallydb.json \
    --out-md    docs/CROSS_STUDY_BENCHMARK.md

# Sanity check (shuffled-label null)
env -u PYTHONPATH ./.venv/bin/python scripts/cross_study_finallydb_shuffled_control.py --seeds 3

# Ablations — cache alternate settings
env -u PYTHONPATH ./.venv/bin/python scripts/cross_study_finallydb.py \
    --publications 6 8 --seeds 5 --gc-correction \
    --out-json results/cross_study_finallydb_gc_corrected.json
```

### C. 基础模型 + 多模态融合

```python
from src.foundation import FoundationDownstream

modalities = {
    "frag_basic":    np.load("frag_basic.npy"),    # (N, 4)
    "frag_enhanced": np.load("frag_enhanced.npy"), # (N, 44)
    "cnv":           np.load("cnv.npy"),           # (N, 6)
    "sero":          np.load("sero.npy"),          # (N, 4)
    "gnn":           np.load("gnn.npy"),           # (N, 1)
    "tissue":        np.load("tissue.npy"),        # (N, 24)
}
y = np.load("labels.npy")
fusion = FoundationDownstream(pretrained=False)
fusion.fit(modalities, y, n_epochs=50, batch_size=32)
proba = fusion.predict_proba(modalities)   # shape (N, 2)
```

### D. 肿瘤盲 + 突变知情融合

肿瘤盲 + 融合结果见 [`docs/FUSION_ISOTONIC.md`](docs/FUSION_ISOTONIC.md)，`scripts/cross_study_finallydb.py --include-motifs` 可复现跨研究基准。头条结果：片段组学 + 校准突变通道的朴素平均在 627 队列、10 种子上达到 AUC **0.9884 ± 0.0010**（配对 t 检验 p < 0.0001）。突变通道是校准出来的，并非配对——这是诚实的 what-if 实验。

### E. 复现全部内容

```bash
bash paper/REPRODUCE.sh    # re-runs every §3 artifact, regenerates all docs/*.md
bash paper/REPRODUCE.sh --quick   # 3 seeds, scratch output, the repo is untouched
```

---

## 研究组件

主基准之外还有三块工作。这里各给一段摘要，完整写法在链接里。

### 无亚硫酸氢盐的消融实验（FRAGMA 式）

**想法：** 被甲基化的 CpG 会受到制造 cfDNA 片段的核酸酶保护，所以片段末端带着甲基化留下的痕迹——可以代替亚硫酸氢盐实验来读。

**实测结果：** 在本仓库自己的 31 样本 FinaleMe 队列上，三种融合模式（全多模态、无亚硫酸氢盐、无甲基化基线）的 AUROC 都是 **0.9444**，而这个数字是建库方式的混杂因素，不是肿瘤信号。所以这个消融实验测的是由断裂推断的通道与显式通道的**等价性**，而不是精度。完整写法：[`docs/FRAGMA_ABLATION.md`](docs/FRAGMA_ABLATION.md)。

<details>
<summary>完整细节：流水线、工程基准与局限</summary>

被甲基化的 CpG 会受到制造 cfDNA 片段的核酸酶保护，所以*未*甲基化的 CpG 会被切开，而*已*甲基化的 CpG 切得较少。片段末端因此携带了甲基化留下的信号——而这个信号可以代替亚硫酸氢盐实验来读取，这正是转化意义上的要点：亚硫酸氢盐步骤是对整个样本的化学转化，有它自己的成本与失败模式，而低深度 WGS 恰恰是成本最先被感受到的地方。

`src/fragma_ablation/` 把这个想法变成一条流水线：它统计每个 CpG 胞嘧啶周围 11-nt 窗口内的片段 5' 端，通过保留完整片段来模拟更低的测序深度，并训练一个小型编码器，从断裂谱与局部序列预测 CpG 的甲基化。随后 runner 把三种融合模式互相比较——**全多模态**（显式亚硫酸氢盐甲基化）、**无亚硫酸氢盐**（由断裂推断甲基化）与**无甲基化基线**——在四个模拟深度上、用两种编码器、在**按患者分组**的折下完成，且每种模式都在同一批折外样本上评分，因此模式之间的比较是配对的。

提取器可以读 gzipped BED/TSV 片段文件、Parquet 片段表，或装着片段 reads 的 BAM。BAM 会把每个片段的**两端**都算进去，而文字文件每个片段只列一行、只计算那一行记录的那一端——两者是不同的测量，两条读取路径之间有互相校验，而不是假定它们一致（[`docs/FRAGMA_ABLATION.md`](docs/FRAGMA_ABLATION.md) §3b）。

**工程基准**（在本机、用本仓库自己的文件实测；耗时、吞吐与峰值 RSS 都写进输出文件，数字可以被核对）：

| 队列 | 文件 | build | 染色体 | 片段数 | 耗时 | 吞吐 | 峰值 RSS |
|---|---|---|---|---|---|---|---|
| SAUNA | `SeCT-20_hg38.frag.tsv.bgz` | hg38 | chr21 | 191,846,237 | 41.9 s | 4.58 M frag/s | 845 MiB |
| PHTS | `CCF00016-01-001.hg19.frag.bed.gz` | hg19 | chr21 | 2,833,699 | 2.5 s | 1.13 M frag/s | 690 MiB |

```bash
# the cleavage profiles for one chromosome (.bed.gz, .parquet or .bam)
python3 -m src.fragma_ablation.cleavage_extractor \
  --frag-file <fragments>.bed.gz --reference <genome>.fa \
  --build hg19 --chrom chr21 --out-npz <profiles>.npz

# the depth simulation: whole fragments, seeded, nested across depths
python3 -m src.fragma_ablation.downsample \
  --frag-file <fragments>.bed.gz --out-dir <downsampled>/ \
  --coverage 1.0 0.5 0.2 0.1 --seed 42 --build hg19

# the pipeline's end-to-end check (synthetic; writes nothing to results/)
python3 -m src.fragma_ablation.run_ablation --smoke-test
```

**验证范围与局限。** 这个消融实验*确实跑了*，跑在本仓库自己的 31 样本 FinaleMe 亚硫酸氢盐队列上（18 例结直肠癌、13 例肝移植对照），采用留一法，并在每一折内部交叉拟合由断裂推断的通道。三种融合模式的 AUROC 全部是 **0.9444**——而这个数字是建库方式的混杂因素，不是肿瘤信号。做深度匹配后，被覆盖的 CpG 计数被中和（**0.5000**），真正承载分离度的是观测深度（**0.9444**）；从 1.0x 到 0.1x 的深度扫描在每个深度都重新提取特征，任何一种模式的变动都不超过 0.0085；而那个建库方式与对照相似的样本，在两种编码器下都被每一种模式排错。所以这个消融实验测的是由断裂推断的通道与显式通道的**等价性**，而不是精度：由断裂推断的通道复现了显式通道自己的分数，因为在这个队列上，两者都是建库检测器。

现有队列是公开且异质的——建库方式、深度、癌种与标签判定各不相同——而断裂信号恰恰对这些因素敏感。因此这条流水线在设计上对准的是**在统一处理的临床 cfDNA 数据集上的零泄漏验证**——按患者分组、每种模式用同一批折外样本、通道之间做深度匹配——而它**尚未**在这样的数据集上被验证，因为这里没有。真实血浆 cfDNA 上的临床验证仍然是必需的下一步。

完整写法，包括那两个会让每个数字偏移一个碱基的约定，以及反向链 CpG 索引如何与仓库自己的索引互相校验：[`docs/FRAGMA_ABLATION.md`](docs/FRAGMA_ABLATION.md)。

</details>

### 超早期就绪状态——今天已经就绪的部分

> **结论**：**片段组学跨研究流水线已经就绪**，可以在开放数据队列上发布一个 Stage I vs 晚期的诚实数字（n=627，GC 校正下合并 AUC 0.968 ± 0.003，置换标签零假设 0.446，真实混杂塌缩到 0.484）——而且它现在已经在从未用于训练的出版物上做过外部验证（留出的 WGS 出版物 AUC 0.9444，第二个 0.708，见 [`docs/EXTERNAL_VALIDATION.md`](docs/EXTERNAL_VALIDATION.md)）。**panel-LLR 超低 VAF 检测器已经就绪**，作为 0.1% ctDNA 下的*体外*基准（AUC 0.921，sens@99% 0.49）。**神经基础编码器没有就绪**——0.554 ± 0.005 对 LR 基线 0.910——但**融合层本身就绪**：正则化晚期融合在同样的折上达到 0.9825 ± 0.0094，而就绪检查现在读取那个 artifact，而不是硬编码的数字。
>
> **阅读完整就绪报告：**[`ULTRA_EARLY_READINESS.md`](ULTRA_EARLY_READINESS.md)——每一个论断都绑定到一个 `results/*.json` artifact，没有编造的数字。

单一来源 CLI `python scripts/ultraearly_readiness.py` 从缓存的 JSON artifact 生成 `results/ultraearly_readiness.json` 和 `docs/ULTRA_EARLY_READINESS_AUTO.md`。它给出逐项检查的结论（`ready` / `not_ready` / `gap`），并且拒绝编造 artifact 里没有的东西。

`scripts/per_cancer_sens_at_spec.py` CLI 现在输出：
- **筛查级网格**：sens@95% / 98% / 99% / **99.5% / 99.9%** spec（99.5/99.9 是 NHS-Galleri / CancerSEEK 的筛查特异性目标）
- **Stage I / LATE / UNKNOWN 拆解**，当输入 TSV 带 `stage` 列时（或用 `--include-stage-breakdown` 跑合成冒烟）

5 通道 + 4-mer 的合并片段组学基准加上每癌种 sens@spec 网格，就是今天承载**开放数据 + 合成夹具**超早期信号的东西。**真实血浆验证才是约束条件**，也是 [`NEXT_STEPS.md` §3](./NEXT_STEPS.md) 的第一条。

### 低成本分诊层（研究组件）

> **要点：** 一管血就能跑的分诊闸门，挡在昂贵的确认性检查前面——一抽血常规（美国 Medicare 2026 收费表 $8；**香港公立对符合资格者免费**），可选在同一采血上加一管生化（$10.56）。它**不是**多癌种早检的替代品，也不声称是：文献里 CBC 筛查的结直肠癌 AUC 是 0.77、乳腺癌 0.64。值得做的理由有两个——每个病例便宜两个数量级；以及在 cfDNA 通道**失效**的那个公开队列上（PHTS，迁移 AUC 0.4506），常规血液化学反而比昂贵检查携带更多信号。
>
> **完整说明：** [`docs/TRIAGE_PANEL.md`](docs/TRIAGE_PANEL.md)——架构、面板依据、成本-信息比排序、实测基线；真实队列结果见 [`docs/NHANES_BLOOD_PANEL.md`](docs/NHANES_BLOOD_PANEL.md)。

```bash
# 对带血检数据的队列跑整条通路（每样本一行）。
python -m src.triage.cli --cohort data/<your_blood_panel>.tsv --seeds 5 \
    --out results/triage_report.json

# 单独看成本-信息比排序。
python -c "import json, sys; sys.path.insert(0, '.'); \
from src.triage.cascade import recommend_panel; \
print(json.dumps(recommend_panel()['ranking'], indent=2))"
```

每次预测都带：校准后的概率、**每次拟合都用结局核对的置信度分数**（`confidence_gate`：带逐箱证据的通过/不通过）、conformal 预测集、分布外标志，以及 `review_required` 布尔量。**没抽那一管血时选更浅的模型**，不会用 0 填充后当成真值。

**卡点在数据不在代码：** 本仓库的队列带测序特征和临床标注，但**没有血液化学**，所以特征选择还没法在本项目自己的数据上跑。缺的列契约写在 [`data/TRIAGE_BLOOD_PANEL_REQUEST.md`](data/TRIAGE_BLOOD_PANEL_REQUEST.md)。

---

## 运行测试

```bash
# Fast-path test gate (matches CI badge)
env -u PYTHONPATH ./.venv/bin/python -m pytest \
    test/ src/foundation/test_integration.py \
    -m "not slow" --tb=line -q
# → 988 passed, 32 skipped, 13 deselected (slow real-data smoke)
#   没有 torch 时（即只装 runtime + dev），深度学习模块会被跳过：
#   898 passed, 81 skipped, 2 deselected。

# Full per-module discovery
env -u PYTHONPATH ./.venv/bin/python -m pytest src/ -m "not slow"
# → 228 collected (217 run, 11 deselected as slow)

# Biomedical-review regression tests
env -u PYTHONPATH ./.venv/bin/python -m pytest test/test_biomedical_review_fixes.py -v

# Real-data foundation smoke (TCGA-LUAD panel-LLR; requires validation/tcga/tcga_cache/)
env -u PYTHONPATH ./.venv/bin/python scripts/foundation_real_smoke.py \
    --out results/foundation_real_smoke.json
```

**按套件划分的测试覆盖**（已在 HEAD 处核实）：

| 模块 | 测试数 | 状态 |
|---|---:|---|
| `test/test_publication_readiness.py` | 16 | ✅ 全部通过 |
| `test/test_biomedical_review_fixes.py` | 37 | ✅ 全部通过 |
| `test/test_foundation_smoke.py` | 8 | ✅ 全部通过 |
| `test/test_label_control.py` | 17 | ✅ 全部通过 |
| `test/test_public_tree_has_no_personal_contact.py` | 3 | ✅ 全部通过 |
| `src/foundation/test_integration.py` | 43 | ✅ 全部通过 |
| `test/test_ultrasensitive/` | 8 | ✅ 全部通过 |
| `test/test_methylation/` | 6 | ✅ 全部通过 |
| `test/test_triage_registry.py` | 12 | ✅ 全部通过 |
| `test/test_triage_features.py` | 14 | ✅ 全部通过 |
| `test/test_triage_model.py` | 19 | ✅ 全部通过 |
| `test/test_triage_cascade.py` | 15 | ✅ 全部通过 |
| 完整 `src/` 发现 | 收集 228 | ✅ 跑 217，11 个按 slow 排除 |
| **合并快速路径门禁** | **收集 1033** | **988 通过 + 32 跳过 + 13 排除** |

那 13 个被排除的测试是慢速的真实数据基础模型冒烟和按研究 harmonization 检查；它们在专门的 GitHub Actions 工作流（`foundation-real-smoke`、`validate.yml`）里用真实数据集运行。

`test/test_biomedical_review_fixes.py` 背后的**生物医学评审修复**清单在 [`docs/BIOMEDICAL_REVIEW_FIXES.md`](docs/BIOMEDICAL_REVIEW_FIXES.md)（英文）。

---

## 仓库结构

```
deepcatch/
├── README.md                     # This file
├── LICENSE                       # MIT
├── CITATION.cff                  # Academic citation metadata
├── pyproject.toml                # Editable install + CLI entry points
├── Dockerfile
├── src/                          # Core library
│   ├── fragmentomics/            # DELFI / MFS / nucleosome / THEMIS / FSD
│   ├── methylation_gnn/          # GATv2 graph attention (real beta, synthetic topology)
│   ├── tissue_deconv/            # cfSort-style DNN
│   ├── foundation/               # MultiModalEncoder + FoundationDownstream
│   ├── multimodal_fusion/        # CrossAttention / EarlyLate / GCN (PyTorch)
│   ├── priming/                  # PK/PD priming agents
│   ├── clinical/                 # ClinicalReportGenerator
│   ├── longitudinal/             # Bayesian Kalman (Stage 2)
│   ├── ensemble/                 # MAML meta-learning
│   ├── synthetic_data/           # MultiModalDataGenerator, TissueAtlas
│   ├── variant_calling/          # Bayesian + contrastive DL
│   ├── fragma_ablation/         # CpG cleavage -> methylation (FRAGMA-style)
│   └── preprocessing/            # CHIP filter
├── scripts/                      # CLI entry points (cross_study_finallydb.py, etc.)
├── validation/                   # Statistical validation suite
│   ├── py/                       # Python validation modules (11)
│   ├── tcga/                     # TCGA data loaders + validators
│   └── *.py                      # Bioinformatics-grade modules
├── test/                         # 68 test files (923 fast-path tests)
├── results/                      # Cached JSON + 4 figures + ablation artifacts
├── paper/                        # LaTeX manuscript + REPRODUCE.sh
├── docs/                         # 30+ docs + 4 figures + 3 demo WebM/MP4/GIF (real browser_exec recordings) + terminal asciicasts
└── review/                       # Peer review history
```

`src/` 下每个模块做什么、深入文档在哪：[`docs/MODULE_REFERENCE.md`](docs/MODULE_REFERENCE.md)（英文）。

---

## 文档

| 文档 | 用来做什么 |
|---|---|
| [`MODEL.md`](MODEL.md) | 模型卡：预期用途、训练数据、性能、伦理考量、局限 |
| [`USAGE.md`](USAGE.md) | 30 秒 TL;DR、安装、常用工作流、CLI 参考、故障排查 |
| [`RESULTS.md`](RESULTS.md) | 合并的研究摘要（DeepCatch + cfdna-fragmentomics-pipeline 姊妹仓库） |
| [`REVIEWERS.md`](REVIEWERS.md) | 给专家评审者的评审说明 |
| [`TEAM.md`](TEAM.md) | 参与者、开放角色、治理 |
| [`ULTRA_EARLY_READINESS.md`](ULTRA_EARLY_READINESS.md) | 超早期癌症信号的单一来源就绪文档（每一个论断都绑定到一个 `results/*.json` artifact） |
| [`paper/paper.tex`](paper/paper.tex) | 研究论文（预印本源文件；编译好的 PDF 是 [paper/biorxiv_submission_v2.6.2.pdf](paper/biorxiv_submission_v2.6.2.pdf)） |
| [`paper/REPRODUCE.sh`](paper/REPRODUCE.sh) | 一条命令复现每一个 §3 artifact |
| [`docs/`](docs/) | 30+ 篇深入文档（CADD / CROSS_PLATFORM_BENCHMARK / CROSS_STUDY_BENCHMARK* / FUSION_ISOTONIC / V3_DESIGN 等） |
| [`docs/MODULE_REFERENCE.md`](docs/MODULE_REFERENCE.md) | `src/` 下每个模块做什么、深入文档在哪（英文） |
| [`docs/DATA_REQUIREMENTS.md`](docs/DATA_REQUIREMENTS.md) | 每个通道需要什么数据、来自哪里（英文） |
| [`docs/BIOMEDICAL_REVIEW_FIXES.md`](docs/BIOMEDICAL_REVIEW_FIXES.md) | 9 类生物医学评审修复与对应的 37 项回归测试（英文） |

---

## 近期新增

<details>
<summary>按提交列出的近期新增</summary>

| 提交 | 变更内容 |
|---|---|
| **v2.6.2** (2026-12-03) | **论文里的图现在按印刷尺寸绘制**——主图左半边原本是空白面板，而它的小标却在描述从未画出的曲线；现在画的是 artifact 真正持有的东西：panel LLR、变异检测者、以及单看 call count 的表现——每张图原本按十一英寸绘制再缩到论文里的三、四英寸，10 点的标签印出来只剩 3 点；现在按印刷尺寸绘制、8 号字、300 DPI——跨研究图变成横跨整栏的一张三面板图（取代并排的两张），特异度层级用同一色相的三档深浅取代绿配红——没有一个数字变动：每张图仍从同一批已提交的 artifact 读出，主图由新增的 `real_tcga_validation.py --plot-only` 重绘 · |
| **v2.6.1** (2026-12-03) | **CI 抓到了可复现性修正弄坏的一条无 PyTorch 导入路径**——在没有 PyTorch 的机器上代替 PyTorch 的 stub torch 没有提供 FRAGMA trainer 的 sampler 所继承的 `Sampler`，因此那里 encoder 模块会抛 ImportError，而不装 PyTorch 的 core-tests job 就变红了——现在 stub 会用自己回答 `Sampler[int]`，无 torch 导入测试直接屏蔽 `torch` 导入（正如 CI 的 core job 那样），并断言 FRAGMA encoder 模块能对着该 stub 导入——被这一版取代的版本，其 tag 上 CI 是红的，所以预印本引用的是这一份 archive · |
| **v2.6.0** (2026-12-03) | **消融实验的数字现在可复现，提取器也能读 BAM**——编码器的初始权重现在会被 seed，因此同一条指令跑两次给出相同数字（smoke test 此前两次运行之间会差 0.007 的 AUROC），runner 每个 epoch 只抽一次排列，因此 worker 数量是真的而不是装饰——断裂提取器可以读 gzipped BED/TSV、Parquet 片段表或装着片段 reads 的 BAM，两条读取路径之间有互相校验而不是假定一致——描述这个版本的文件现在描述的就是它：FRAGMA 页面回报消融实验实际量到的数字，而不是说它从未被量过，中文 README 也补上了原本缺失的章节——这个套件在 `--disallow-untyped-defs` 下没有 mypy 错误，每一行都符合 PEP-8 的 79 字元 · |
| **v2.5.0** (2026-12-01) | **无亚硫酸氢盐（FRAGMA 式）消融实验在真实的 31 个样本上量过**——31 个 FinaleMe hg19 样本的断裂谱与五通道 fragmentomics 特征全部提取，再做留一法交叉拟合：三种融合模式的 AUROC 都是 **0.9444** · 混杂因素归因修正：做深度匹配后，被覆盖的 CpG 计数被中和（**0.5000**），真正承载分离度的是观测深度（**0.9444**），而由断裂推断的通道与显式通道的分数完全一致 · 从 1.0x 到 0.1x 的深度扫描曲线是平的，每个深度都重新提取特征，因此基线也跟着退化 · 消融实验写进了**两份**手稿，DOI 因此可以涵盖它 · 两个 fragmentomics CLI 现在都通过表头感知的解析器读取标签文件，其中一个此前根本跑不起来 · |
| **v2.4.0** (2026-11-30) | **无亚硫酸氢盐（FRAGMA 式）消融实验端到端建成**——CpG 断裂提取器、种子化的深度降采样器、患者不重叠的切分助手，都在真实队列上量过（SAUNA 的 1.92 亿片段：41.9 秒、458 万片段/秒、峰值 845 MiB）· 手稿首页加上 CC BY 4.0 授权声明 · JOSS 精简版与 PLOS 候选摘要 · CANCER-SEEK 模块移植，其 14 个测试这次真的被收集运行 · 手稿补上筛查队列的零结果、测序深度的混杂对照，以及分级肿瘤负荷队列 · 用本仓库的协议、又各配一个混杂对照，评分了**另外五个公开血浆队列**（ccRCC、带分级肿瘤负荷的队列、筛查队列、末端基序队列、治疗反应队列）· 在 bioRxiv 的署名规则之后，预印本路线改到 arXiv · |
| **v2.3.0** (2026-11-23) | **在留出的公开出版物上做外部验证**（出版物 7 WGS AUC 0.9444，出版物 1 0.708，合并 0.7385）· 留一研究外推（0.6805）· 用正则化晚期融合 + 贝叶斯模型平均取代神经编码器（0.9825 / 0.9650 vs 0.554）· 甲基化路径在真实公开片段上端到端运行，且该通道**被实测为一个零结果**（0.9444 = 覆盖度基线；匹配位点差 0.0，p = 1.0）· CI 从 2 个红色任务修到 8 个全绿 |
| **c782efc** | **GC 校正 + 4-mer 基序 + 置换零假设**跨研究（扩展 `scripts/cross_study_finallydb.py`，3 个新文档 + 4 个缓存 JSON 结果） |
| **eb9948a** | 修复：拒绝从 `synth_*` 文件编造跨平台 AUC |
| **d9fc205** | 安装 hg19 参考 + 跨平台 `data_source='both'`（合成夹具） |
| **506e14a** | 更新 `cross_platform_readiness.json`（仅片段组学的结论） |
| **ca1877c** | FinaleMe 部分安装（2026-09-27）：Java 21、v0.58 JAR、预训练模型 |
| `64c5aeb`-`d5c62ac` | 生物医学评审修复（37/37 回归测试通过） |
| `0ce26db` (Audit-2) | 基础模型冒烟诚实的 3 种子 20 配对数字；配对破坏的置换对照 |
| `0ad0033` | SensAtSpecLoss、BalancedCE、CalibrationLoss（`src/foundation/losses.py`） |
| `ec16e0d` | REAL AlphaMissense 修复（键构造 bug，K=200 时 +0.057 AUC） |

完整历史：`git log --oneline`。v2.6.2 的变更：[`CHANGELOG.md`](CHANGELOG.md)。按提交的说明：[`docs/`](docs/)。

</details>

---

## 许可与引用

**许可**：MIT——见 [LICENSE](LICENSE)。

**引用本版本**：[10.5281/zenodo.24788275](https://doi.org/10.5281/zenodo.24788275)——v2.6.2，MIT，2026-12-03 封存。GitHub 的 *Cite this repository* 按钮读的是 [`CITATION.cff`](CITATION.cff)；预印本源文件在 [`paper/`](paper/)。

```bibtex
@software{deepcatch2026,
  title        = {{DeepCatch}: Multi-Modal Longitudinal MCED Framework
                   for Early Cancer Detection from cfDNA},
  author       = {Yu Ching Lam and DeepCatch Contributors},
  year         = {2026},
  version      = {2.6.2},
  doi          = {10.5281/zenodo.24788275},
  url          = {https://github.com/rollroyces/deepcatch},
}
```

*DeepCatch 的每一个论断都可以追溯到 `validation/` 和 `src/` 中的计算。没有编造的数字。不主张任何临床结论。* 🧬

## 支持

DeepCatch 是一个独立、由个人维护的研究项目，没有机构支持。如果这项工作对你的研究或流水线有用，可以通过 [GitHub Sponsors](https://github.com/sponsors/rollroyces) 支持——层级说明见 [`.github/SPONSORS.md`](.github/SPONSORS.md)。赞助用于算力和数据授权；它**不是**使用、复现或扩展代码的前提（MIT 许可）。
