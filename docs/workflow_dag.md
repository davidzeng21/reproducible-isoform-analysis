# Workflow DAG

这是概念图；真正的 Snakemake DAG 应由 `make dag` 从规则生成。

```mermaid
flowchart LR
    M["config/samples.tsv"] --> T["generate_toy_fastq"]
    R["transcripts.fa"] --> T
    R --> I["salmon_index"]
    T --> Q["FastQC"]
    T --> S["Salmon quant"]
    I --> S
    Q --> U["MultiQC"]
    S --> U
    S --> X["transcript counts / TPM matrices"]
    X --> A["tximport"]
    A --> D["DRIMSeq"]
    D --> G["stageR"]
    A --> P["PCA and isoform proportions"]
```

## Snakemake 与 SLURM 的映射

| Snakemake 概念 | 集群含义 |
|---|---|
| `rule` | 一个可重启的任务类型 |
| wildcard | 样本/队列等任务实例 |
| `threads` | 每个 job 的 CPU 请求 |
| `resources.mem_mb` | 内存请求 |
| input/output | DAG 依赖和完成标记 |
| log | 失败诊断证据 |
| Conda/container | 每个 rule 的软件环境 |
| profile/executor | 将规则实例提交给 SLURM |

在没有集群 profile 前，不要声称已经完成 SLURM 集成。面试中可解释：
资源来自规则，executor/profile 负责翻译为 `sbatch` 参数，Snakemake 依据
input/output 状态只重跑失败或过期节点。
