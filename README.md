# RNA-seq DESeq2 Analysis: LNCaP Prostate Cancer, TSA vs DMSO

Reanalysis of public RNA-seq data (GEO: GSE82204, Liu et al. 2017) 
investigating trichostatin A (TSA), an HDAC inhibitor, in LNCaP 
prostate cancer cells.

## Dataset
- 6 samples: 3 TSA-treated, 3 DMSO control
- SRR3622811, SRR3622823, SRR3622824 (TSA)
- SRR3622825, SRR3622826, SRR3622827 (DMSO)
- Single-end, reverse-stranded

## Workflow
FastQC -> Trimmomatic -> HISAT2 (GRCh38) -> SAMtools -> 
featureCounts (-s 2, reverse-stranded) -> DESeq2 -> 
GO enrichment (clusterProfiler)

## Key Results
- 16,594 genes tested after filtering (count >=10 in >=3 samples)
- 3,617 significant DEGs (padj < 0.05, |log2FC| > 1)
    - 2,656 upregulated, 961 downregulated in TSA
- Top upregulated: VIM, CYP1A1, DHRS2, PEG10, SYT11
- Top downregulated: SLC22A3, MYNN, UGT2B17, ADRA2A
- GO up: neuron differentiation, axon development, 
  extracellular matrix organization
- GO down: DNA replication, DNA repair
- Validation vs original edgeR results: logFC correlation r = 0.97

## Figures
![PCA](results/figures/PCA_plot.png)
![Volcano](results/figures/volcano_plot.png)
![Heatmap](results/figures/heatmap_top15.png)
![GO Up](results/figures/GO_up_dotplot.png)
![GO Down](results/figures/GO_down_dotplot.png)
![Comparison](results/figures/compare_original_edger.png)

## Repository Structure
- scripts/ - R analysis script
- results/figures/ - QC and DEG plots
- results/tables/ - DEG and GO tables
- data/ - raw data, not included (6.4 GB, see GEO GSE82204)

## Reference
Liu et al. 2017, GEO accession GSE82204