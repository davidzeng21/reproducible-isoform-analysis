# RNA therapeutic target-prioritisation case study

This technical case study connects isoform-level evidence to a hypothetical
GalNAc-siRNA validation path. It is a design exercise, not evidence of
therapeutic-development or practical proteomics experience.

导出前原则：每个 `Page` 保持一页；用图替代长段落；所有数字必须来自已检查结果；
portable demo 只能标为 teaching illustration。

## Page 1｜Scientific question

**问题：** 哪些疾病相关 transcript isoform 在多个队列中可重复、具有机制或 perturbation
支持，并且存在可选择性干预的序列窗口？

**工作假设：** gene-level signal 会掩盖一部分具有不同功能或可靶向性的 isoform。
可靠候选必须同时满足：

- isoform-level evidence，不只是 gene expression；
- independent-cohort replication；
- relevant-cell/tissue evidence；
- perturbation 或因果方向支持；
- sequence-level targetability；
- 可验证的 protein/phenotype 预测。

核心限制：short-read ambiguity、annotation completeness、cohort confounding 和稀疏阳性。

<div style="page-break-after: always;"></div>

## Page 2｜Data and reproducible workflow

```text
cohort metadata
      ↓
FASTQ → FastQC → Salmon → transcript matrix → MultiQC
                         ↓
             versioned annotation + tx2gene
```

Snakemake 管理 rule、wildcard、log、resource 和 per-rule environment。样本表保存 condition、
cohort、replicate/patient grouping。配置更换数据路径，而不是复制规则。

进入分析前的 gates：

- cohort × disease label 是否可识别；
- sample/patient 是否重复；
- read quality、library type 和 mapping/quantification diagnostics；
- annotation/build 是否一致；
- low-expression 和 low-information transcript 过滤规则是否预先定义。

真实运行证据填写：

```text
Run date:
Environment lock:
Samples passed/failed:
Key QC finding:
DAG/log location:
```

<div style="page-break-after: always;"></div>

## Page 3｜Isoform quantification and DTU

**Quantification：** Salmon 估计 transcript NumReads 与 TPM；effective length、sequence bias、
GC bias 和 library type 影响估计。PCA 用于发现 condition、cohort 或 outlier 主导的结构，
但不能证明 batch 已消除。

**DTU：** 对同一 gene 内 transcript proportions 建模：

```text
tximport → expression/proportion filtering → DRIMSeq
         → gene screen + transcript confirmation → stageR
```

结果同时报告：

- gene/transcript stage-wise adjusted p-value；
- `delta transcript proportion`；
- cohort-specific direction 和 heterogeneity；
- annotation、sample size 和 ambiguity 局限。

候选图：每个 sample 的 isoform proportion，而不只画 group mean。

<div style="page-break-after: always;"></div>

## Page 4｜Cross-cohort and ML validation

主评估为 leave-one-cohort-out。所有 preprocessing、feature selection、tuning、calibration
和 threshold selection 仅在 outer training data 内完成。

模型阶梯：

1. clinical/null baseline；
2. elastic-net baseline；
3. 只有在数据量和增量性能支持时才比较 small MLP。

报告 PR-AUC、MCC、calibration、per-cohort uncertainty 和 selection stability。

候选排序整合 expression/DTU、cross-cohort replication、perturbation、liver/cell specificity、
coding/NMD consequence、disease evidence 和 targetability。缺失证据与负证据分开编码。

停止规则：若 cohort 与 label 完全混杂，或外部 cohort 上模型不稳定，则不进入复杂 ANN
优化，先修正数据设计或把结论降级为 exploratory。

<div style="page-break-after: always;"></div>

## Page 5｜Candidate-to-GalNAc validation

```text
replicated isoform
→ unique sequence window
→ siRNA panel + seed/off-target screen
→ GalNAc delivery to hepatocytes
→ isoform-selective knockdown
→ protein/pathway and phenotype
→ dose-response, safety, in-vivo decision
```

进入实验的最低计算证据：

- sequence 和 transcript version 固定；
- 疾病方向在独立队列重复；
- 正常肝脏/关键组织表达风险已检查；
- 至少一个 orthogonal/perturbation 支持；
- off-target 和 normal-isoform 风险可测试。

实验 readouts：target engagement、isoform selectivity、protein/pathway、disease phenotype、
dose-response/toxicity。

决策不是“knockdown 成功即 target 成立”。只有当 target engagement、mechanistic response、
phenotype 和 safety 在合适模型中方向一致，才推进 lead optimisation 或体内验证。
