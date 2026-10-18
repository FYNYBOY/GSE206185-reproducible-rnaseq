# GSE188706: Quantitative RNA-seq Benchmark

## Dataset and analysis

- Nine paired-end MCF-7 RNA-seq libraries; three samples per condition.
- Conditions: Vehicle, G1 100 nM, and G1 1 µM.
- Salmon v2.4.1; GENCODE v25 reference.
- 13,863 genes retained for differential-expression testing.
- Significance: BH-adjusted P < 0.05.
- Gene-level overlap uses FDR < 0.05 and absolute log2FC >= 1.
- Pathway overlap uses Hallmark FDR < 0.05.

## Gene-level benchmark: DESeq2 versus edgeR

| Contrast | Pearson | Spearman | Shared significant genes | Jaccard | Direction agreement |
|---|---:|---:|---:|---:|---:|
| 100 nM vs Vehicle | 0.831 | 0.776 | 0 | N/A | N/A |
| 1 µM vs Vehicle | 0.928 | 0.918 | 558 | 55.3% | 100.0% |
| 1 µM vs 100 nM | 0.942 | 0.933 | 865 | 58.4% | 100.0% |

## Pathway-level benchmark: fgsea versus CAMERA

| Contrast | fgsea significant | CAMERA significant | Shared | Jaccard | Direction agreement |
|---|---:|---:|---:|---:|---:|
| 100 nM vs Vehicle | 10 | 4 | 4 | 40.0% | 100.0% |
| 1 µM vs Vehicle | 34 | 26 | 26 | 76.5% | 100.0% |
| 1 µM vs 100 nM | 33 | 26 | 26 | 78.8% | 100.0% |

## Interpretation and limitations

- Agreement indicates analytical concordance, not superiority.
- Both methods in each comparison use the same biological samples.
- DESeq2 and edgeR use different normalization/modeling choices.
- CAMERA used a fixed inter-gene correlation of 0.01.
- GSE188706 demonstrates workflow portability, not independent validation of the GSE206185 ESR1-specific mechanism.
