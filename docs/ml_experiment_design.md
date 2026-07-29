# Meta-cohort、perturbation 与严谨 ML 设计

## 首先定义预测任务

候选任务可以是“在未见过的疾病队列中，预测可重复、具肝脏相关性且具有干预潜力的
isoform”。训练前必须固定：

- 预测单位：患者、样本、gene、isoform 还是 candidate；
- label 来源和时间点；
- 哪些样本属于同一患者或同一研究；
- 目标是分类、排序还是 effect prediction；
- 最终使用场景和最小可接受性能。

## 外层评估：leave-one-cohort-out

```mermaid
flowchart TD
    A["All cohorts"] --> B1["Fold 1: test cohort A"]
    A --> B2["Fold 2: test cohort B"]
    A --> B3["Fold 3: test cohort C"]
    B1 --> C1["Train only on B+C"]
    B2 --> C2["Train only on A+C"]
    B3 --> C3["Train only on A+B"]
    C1 --> D1["Inner CV: preprocessing, features, tuning"]
    C2 --> D2["Inner CV: preprocessing, features, tuning"]
    C3 --> D3["Inner CV: preprocessing, features, tuning"]
```

外层测试队列在模型和阈值冻结前不可用于：

- normalization 参数估计；
- batch correction 拟合；
- missing-value imputation；
- feature filtering/selection；
- hyperparameter tuning；
- early stopping；
- probability calibration；
- decision-threshold selection。

如果同一患者有多个样本，所有样本必须留在同一 fold。

## 模型阶梯

1. **Null/clinical baseline**：prevalence、age/sex/clinical covariates（若合规且可用）。
2. **Elastic-net logistic/ranking baseline**：处理相关特征、提供稀疏性和可解释权重。
3. **Tree-based sensitivity model**：仅在样本量和非线性假设允许时。
4. **Small MLP**：只有在 baseline 之后、数据量和稳定性证据支持时比较。

选择 MLP 需要证明它在未见 cohort 上提供稳定的增量价值，而不是只在随机 sample split
上提高分数。

## 候选 isoform 特征

| 证据层 | 示例 | 需要保留的 provenance |
|---|---|---|
| Expression/DTU | abundance、delta proportion、FDR | cohort、contrast、annotation version |
| Replication | effect direction、heterogeneity | study、platform、sample size |
| Perturbation | knockdown response、direction consistency | system、dose、time point |
| Specificity | liver/cell-type specificity | tissue atlas、cell annotation |
| Consequence | coding/domain/NMD prediction | transcript and protein version |
| Disease evidence | genetics、pathway、literature | evidence type and date |
| Targetability | unique sequence、off-target burden | design rules and reference build |

不要把不同来源的缺失值简单解释为“没有证据”；可能只是“没有测量”。

## 指标

- **PR-AUC**：阳性稀少时的排序质量；同时报告 prevalence。
- **ROC-AUC**：整体区分度，但类别不平衡时可能显得乐观。
- **MCC**：在固定阈值下兼顾四格表。
- **Calibration slope/intercept 或 Brier score**：概率是否可信。
- **Per-cohort estimates and uncertainty**：是否被单一队列驱动。

必须报告 aggregate 与 cohort-specific 结果。阈值应在 outer training data 内确定。

## 关键风险与对照

| 风险 | 诊断 | 对照/修正 |
|---|---|---|
| cohort 与 disease 混淆 | 按 cohort × label 列联表 | 重新定义问题；不要靠 batch correction“修好”不可识别设计 |
| 患者泄漏 | patient ID 重叠检查 | group-aware split |
| feature leakage | 追踪 fit 的数据范围 | pipeline 在 fold 内 fit |
| `p >> n` | learning curve、selection stability | 降维、regularisation、简化模型 |
| ANN 过拟合 | train-test gap、seed variance | baseline、weight decay、early stopping、重复 outer CV |
| batch correction 抹信号 | biological covariate sensitivity | 训练内拟合、负对照、未校正敏感性分析 |
| 概率不可用 | calibration curve/Brier | fold 内 calibration |

## Perturbation 如何改变排序

perturbation 不应只是一个二元加分项。至少记录：

- 操作方向是否与疾病效应反向；
- system 是否为相关细胞/组织；
- dose 和 time point；
- transcript/gene specificity；
- rescue 或 orthogonal evidence；
- phenotype 是否超越单纯表达变化。

当 perturbation 与观察性数据冲突时，优先调查 assay、context、方向和 target engagement，
不要机械平均分数。

## 何时不该用神经网络

- 样本量小且 feature 远多于样本；
- cohort/label 不可识别；
- linear baseline 已达到同等外部验证性能；
- 不能给出可靠 outer validation；
- 模型输出无法校准或无法支持下游实验决策；
- 使用 ANN 只是因为岗位描述提到 machine learning。
