# 从预测到 GalNAc-siRNA 验证

```mermaid
flowchart LR
    A["Disease-relevant isoform"] --> B["Isoform-specific sequence"]
    B --> C["siRNA candidates"]
    C --> D["Seed and off-target assessment"]
    D --> E["GalNAc hepatocyte delivery"]
    E --> F["On-target transcript knockdown"]
    F --> G["Protein and pathway response"]
    G --> H["Phenotype, dose-response, toxicity"]
    H --> I{"Evidence coherent?"}
    I -- "Yes" --> J["In-vivo validation / lead optimisation"]
    I -- "No" --> K["Revisit target, chemistry, delivery, or model"]
```

## 为什么 isoform-specific targeting 可能更精确

如果疾病相关 isoform 含有健康 isoform 没有的 exon-exon junction 或独特序列，siRNA
可以优先设计到该区域，从而保留 gene 的正常 isoform 功能。前提是独特区域真实存在、
在目标细胞中表达、可被 RISC 访问，并且 reference/annotation 足够准确。

“更精确”不是自动结论。高序列相似度、低丰度、alternative start/end、RNA 二级结构和
跨个体变异都可能降低选择性。

## 避免击中正常 isoform

- 用当前 transcriptome 和 genome build 做全序列匹配；
- 检查 seed-mediated off-target，而不只检查完全匹配；
- 优先考虑疾病 isoform 特有的 junction/region；
- 检查正常肝细胞和其他关键组织的 isoform 表达；
- 用 isoform-specific qPCR/ddPCR 和 orthogonal assay 测量选择性；
- 使用多个独立 siRNA sequence，减少 sequence-specific artifact；
- 设置 scrambled、non-targeting、gene-level positive control 和 rescue。

## GalNAc 解决什么

GalNAc 通过 ASGPR 介导的摄取，主要提升寡核苷酸向 hepatocyte 的递送和细胞内暴露。

GalNAc **不能**自动解决：

- target 是否具有因果性；
- siRNA sequence 是否对目标 isoform 有选择性；
- seed/off-target toxicity；
- endosomal escape 的全部限制；
- non-hepatocyte liver cell 的充分递送；
- knockdown 是否带来有益 phenotype。

## 五类核心 readout

1. **Target engagement**：isoform-specific qPCR/ddPCR、RNA-seq 或 junction assay。
2. **Selectivity**：目标 isoform、正常 isoform、同源 gene 和预测 off-target 的并行测量。
3. **Protein/pathway**：蛋白、下游 pathway marker、必要时 rescue。
4. **Phenotype**：与疾病机制相关的 cellular/functional readout。
5. **Safety and pharmacology**：dose-response、时间曲线、viability、innate immune
   activation、肝毒性指标和体内暴露。

## 体外与体内可能不一致

- 受体表达、cell state 和 cell composition 不同；
- pharmacokinetics、组织暴露与 endosomal escape 不同；
- 体外模型缺少 immune、stromal、hormonal 和 systemic feedback；
- 体内毒性或代偿通路在短期体外实验中不出现；
- 人类特异 transcript 可能没有合适动物 ortholog/isoform。

## Long-read：达到概念熟练即可

| 问题 | Short-read | Long-read |
|---|---|---|
| full-length isoform discovery | 依赖推断，组合不唯一 | 更直接观察完整 molecule |
| novel isoform | 较困难 | 更适合发现 |
| 队列级定量 | 高深度、成本较低，但有 ambiguity | 深度/成本/偏差可能限制稳定性 |
| 主要误差 | multimapping、fragment ambiguity | base error、深度、5′/3′完整性、library bias |

稳健策略可能是：用 long-read 改善 isoform catalogue 和候选结构证据，再用足够深度的
short-read 在更大队列中定量与重复验证。具体选择取决于平台、样本质量、annotation
和目标 transcript 的可区分性。

## Multi-omics 表述边界

可以设计“RNA isoform → protein/pathway → phenotype”的整合逻辑，但在没有亲自处理
proteomics 数据和 QC 之前，只能称为整合方案，不能称为 practical proteomics experience。
