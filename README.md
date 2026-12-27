# RNA-seq Analysis of Neutrophils in Behçet's Disease

## Project Overview

This project investigates gene expression differences between peripheral neutrophils from patients with Behçet's disease (BD) and healthy controls (HC).

The analysis uses publicly available bulk RNA-seq data from the Gene Expression Omnibus (GEO), accession **GSE205867**.

The primary objectives are to:
- Identify differentially expressed genes between BD patients and healthy controls.
- Annotate significant genes.
- Identify enriched Gene Ontology (GO) terms.
- Examine inflammatory response and G protein-coupled receptor (GPCR) signalling genes.
- Explore transcriptional patterns associated with Behçet's disease.

## Dataset

| Attribute | Description |
|---|---|
| GEO accession | GSE205867 |
| Organism | Homo sapiens |
| Sample type | Peripheral blood neutrophils |
| Study design | Bulk RNA sequencing |
| BD samples | 10 |
| Healthy controls | 10 |
| Total samples | 20 |
| Reference genome | GRCh38 / hg38 |
| Quantification | featureCounts |

The dataset contains ten age- and sex-matched BD–HC pairs.

Original study:

Yu et al. (2022). *Transcriptional analysis of neutrophils from patients with Behçet's disease reveals activation and chemotaxis of neutrophils.* Clinical Immunology.

## Methods

### 1. Data Preparation

- Imported the gene count matrix and sample metadata.
- Checked sample identifiers and count matrix consistency.
- Verified non-negative integer count values.
- Matched count matrix columns to sample metadata.
- Applied a low-count filtering threshold of at least 10 reads in at least two samples.

### 2. Differential Expression Analysis

Differential expression analysis was performed using **DESeq2**.

The experimental design was:

`~ Batch + condition`

Batch represents the matched BD–HC pairs and was included to account for pair-level differences.

The comparison was:

`BD vs HC`

Genes with adjusted p-values below 0.05 were considered statistically significant.

### 3. Gene Annotation

Gene identifiers were annotated using:
- `org.Hs.eg.db`
- `AnnotationDbi`

Ensembl identifiers were mapped to gene symbols and gene names.

### 4. Functional Enrichment

GO over-representation analysis was performed using **g:Profiler** through the `gprofiler2` R package.

Separate analyses were performed for upregulated and downregulated genes.

Analysis settings:
- Organism: Homo sapiens
- Sources: GO Biological Process, Molecular Function and Cellular Component
- Background: Genes tested in the differential expression analysis
- Multiple-testing correction: g:SCS

### 5. Visualisation

The project includes:
- Volcano plot
- GO enrichment dot plot
- PCA plots
- Sample distance heatmap

## Results

### Differential Expression

A total of 18,977 genes were tested.

At an adjusted p-value threshold of 0.05:

| Result | Number of genes |
|---|---:|
| Upregulated in BD | 1,960 |
| Downregulated in BD | 928 |
| Total significant | 2,888 |

Of the significant genes, 2,676 had an assigned gene symbol.

### Upregulated Gene Enrichment

Enriched biological processes included:
- Cytoplasmic translation
- Ribosome biogenesis
- rRNA processing
- Protein biosynthesis
- Adaptive immune response

### Downregulated Gene Enrichment

Enriched biological processes included:
- G protein-coupled receptor signalling
- Inflammatory response
- Circulatory system development
- Response to lipid

Several genes associated with inflammatory and chemokine signalling, including **CSF1R, CCR3, CXCL8, CXCL6, CXCL1, CCL3 and CCL4**, showed reduced expression.

These findings describe enrichment among downregulated genes; they do not directly establish reduced pathway activity.

## Repository Structure

```text
RNA-seq-Behcets-Disease/
│
├── data/
│   ├── count_matrix.csv.gz
│   └── sample_info.csv.gz
│
├── results/
│   ├── biological_interpretation.txt
│   ├── differential_expression.csv
│   ├── differential_expression_annotated.csv
│   ├── GO_enrichment_upregulated.csv
│   ├── GO_enrichment_downregulated.csv
│   ├── GO_enrichment_dotplot.png
│   ├── volcano_plot.png
│   ├── inflammatory_response_genes.csv
│   ├── GPCR_signaling_genes.csv
│   ├── key_inflammatory_GPCR_genes.csv
│   ├── PCA_condition_batch.png
│   ├── PCA_plot.png
│   └── sample_distance_heatmap.png
│
├── scripts/
│   └── run_analysis.R
│
└── README.md
```

## Reproducibility

The main analysis script is:

`scripts/run_analysis.R`

The analysis was performed using R 4.6.2.

Required R packages:

- DESeq2
- org.Hs.eg.db
- AnnotationDbi
- gprofiler2
- ggplot2

To execute the workflow:

```r
source("scripts/run_analysis.R")
```

The DESeq2 differential-expression results are provided in `results/differential_expression.csv`. The script loads these precomputed results and performs gene annotation, GO enrichment, and downstream reporting. Reproducing the DESeq2 calculation requires running the DESeq2 analysis separately.
GO enrichment uses the g:Profiler service, so results may vary with updates to its annotation resources.

## Limitations

- The study includes only 20 samples, limiting statistical power.
- Bulk RNA-seq measures average expression across the sampled cell population.
- GO enrichment identifies over-representation and does not directly measure pathway activity.
- Gene annotation may not cover every Ensembl identifier.
- Enrichment results depend on the reference annotation and multiple-testing correction method.
- Findings are observational and do not establish causal mechanisms.
- Independent datasets and experimental validation are needed to confirm the findings.

## Conclusion

This analysis identifies substantial transcriptional differences in peripheral neutrophils from Behçet's disease patients compared with healthy controls.

The results highlight changes in translation-related processes and the expression of genes associated with inflammatory and GPCR signalling.

The findings provide a starting point for further investigation into neutrophil-associated transcriptional changes in Behçet's disease.