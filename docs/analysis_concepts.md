# Isoform-analysis concepts and project map

## 科学与计算链条

```mermaid
flowchart LR
    A["不同疾病队列"] --> B["metadata、QC 与 harmonisation"]
    B --> C["transcript / isoform quantification"]
    C --> D["differential transcript usage"]
    D --> E["跨队列重复验证"]
    E --> F["perturbation evidence"]
    F --> G["ML target prioritisation"]
    G --> H["isoform-specific siRNA design"]
    H --> I["GalNAc 实验验证"]
```

每一步的输入、决策和失败模式：

| 步骤 | 主要输入 | 关键决策 | 典型失败模式 |
|---|---|---|---|
| metadata/QC | FASTQ、样本表、临床协变量 | 纳排标准、配对/重复关系 | 疾病标签与队列完全混杂 |
| quantification | reference transcriptome、reads | annotation、library type、bias correction | 相似 isoform 无法唯一分配 |
| DTU | transcript counts、gene mapping | 过滤、design、两阶段检验 | 低表达 transcript 产生不稳定比例 |
| cross-cohort | cohort-specific estimates | meta-analysis 或外部验证 | 随机拆分掩盖 domain shift |
| perturbation | knockdown/CRISPR/compound data | 方向一致性、模型相关性 | perturbation 系统与疾病组织不匹配 |
| ML ranking | 多类候选特征 | fold 内特征选择、baseline | `p >> n`、泄漏、校准差 |
| siRNA design | isoform-specific sequence | seed/off-target、可及性 | 同时击中正常 isoform |
| validation | hepatocyte/cell/animal readouts | dose、时间点、对照 | knockdown 不等于表型改善 |

## 五个容易混淆的概念

| 概念 | 检验对象 | 核心问题 | 不能直接推出什么 |
|---|---|---|---|
| Differential gene expression | gene 总丰度 | 一个 gene 的总体表达是否改变？ | 哪个 isoform 驱动变化 |
| Differential transcript expression | 单个 transcript 丰度 | 某 transcript 的绝对丰度是否改变？ | gene 内相对使用是否改变 |
| Differential transcript usage | gene 内 transcript 比例 | isoform composition 是否改变？ | gene 总表达一定改变 |
| Differential exon usage | exon/bin 相对使用 | 某 exon 的覆盖/使用是否改变？ | 完整 full-length isoform 身份 |
| Event-level alternative splicing | exon skipping、A5SS、A3SS、IR 等事件 | 某个局部剪接事件是否改变？ | 所有事件如何组合成同一完整转录本 |

## 三个解释检查

1. **splice junction 不等于 full-length isoform。** 一个 junction 只证明局部连接；
   多个 junction 可能来自不同的完整转录本组合。
2. **DTE 不等于 DTU。** transcript 丰度可随 gene 总表达一起改变，而 gene 内比例不变。
3. **发现不等于稳定定量。** long-read 更适合解析完整结构；short-read 在足够深度和
   合适 annotation 下常用于更稳定的队列级定量，但仍受 ambiguity 影响。

## Explanation checks

- 能否用一个“gene 总量不变、两个 transcript 比例互换”的例子解释 DTU？
- 能否说明短读长为什么无法总是区分高相似度 isoform？
- 能否指出项目链条中至少三个会造成伪阳性的环节？
