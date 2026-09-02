# Bovine Oviduct Single-Cell RNA-seq Workflow

### Single-cell transcriptomic characterization of the bovine oviduct

This repository contains the **single-cell RNA-seq analysis workflow** developed to characterize cellular populations across three anatomical regions of the bovine oviduct: the **infundibulum (INF), ampulla (AMP), and isthmus (IST)**.

The workflow covers quality control, normalization, dimensionality reduction, clustering, cell-type annotation, epithelial-cell extraction, sample integration, epithelial subclustering, marker identification, and generation of the main visualization outputs.

The analysis comprises **15 biological samples**, with five samples from each anatomical region.

---

## Workflow overview

```text
PIPseeker raw count matrices
            │
            ▼
     Seurat object creation
            │
            ▼
       Quality control
            │
            ▼
        SCTransform
            │
            ▼
   Split by oviduct region
      ┌─────┼─────┐
      ▼     ▼     ▼
     INF   AMP   IST
      │     │     │
      └─────┼─────┘
            ▼
 PCA + graph-based clustering
            │
            ▼
           UMAP
            │
            ▼
      Marker detection
            │
            ▼
 Manual cell-type annotation
            │
            ▼
   Epithelial-cell extraction
            │
            ▼
 Merge epithelial populations
            │
            ▼
        SCTransform
            │
            ▼
        PCA + Harmony
    integration by sample
            │
            ▼
   Split by oviduct region
      ┌─────┼─────┐
      ▼     ▼     ▼
     INF   AMP   IST
      │     │     │
      └─────┼─────┘
            ▼
 Epithelial subclustering + UMAP
            │
            ▼
      Marker detection
            │
            ▼
Manual epithelial annotation
            │
            ▼
Final Seurat objects + figures
```

---

## Analysis strategy

Single-cell libraries were generated using **PIPseq IV chemistry (Fluent Biosciences)**.

FASTQ processing was performed using **PIPseeker™ v3.3**, including processing of intrinsic molecular identifiers (IMIs), alignment with STAR to the *Bos taurus* **ARS-UCD2.0** reference genome, and transcript quantification.

The workflow provided in this repository starts from the resulting **raw gene-by-cell count matrices**.

### All-cell analysis

Raw count matrices from the 15 samples are imported into Seurat and merged into a single object. Cells are filtered using the following quality-control criteria:

- `nFeature_RNA`: 200–3000
- `nCount_RNA`: ≥ 200
- mitochondrial reads: < 20%

The complete dataset is normalized using **SCTransform**, while regressing mitochondrial and ribosomal RNA percentages.

Cells are subsequently separated into the three anatomical regions (INF, AMP, and IST). PCA, graph-based clustering, UMAP dimensionality reduction, and marker identification are performed independently for each region.

Cell identities are assigned through manual annotation based on canonical and dataset-informed marker genes.

### Epithelial-cell analysis

Annotated epithelial populations are extracted from each anatomical region and combined for a dedicated epithelial analysis.

The combined epithelial dataset is re-normalized using **SCTransform**, followed by PCA and **Harmony integration using sample identity (`orig.ident`)** to account for sample-associated variation.

Following integration, epithelial cells are separated again by anatomical region and independently subjected to graph-based clustering, UMAP dimensionality reduction, and marker identification.

The resulting epithelial clusters are manually annotated to generate the final epithelial-cell classifications used in the study.

---

## Pipeline organization

The analysis is implemented as four sequential R scripts:

```text
01_qc_clustering_all_cells.R
            │
            ▼
02_celltype_annotation.R
            │
            ▼
03_epithelial_reclustering.R
            │
            ▼
04_epithelial_annotation_figures.R
```

### `01_qc_clustering_all_cells.R`

Imports the PIPseeker count matrices, performs quality control and SCTransform normalization, and generates the initial region-specific clusters, UMAP embeddings, and marker tables.

### `02_celltype_annotation.R`

Applies the manually curated cell-type annotations, generates annotated all-cell visualizations, and extracts epithelial populations for downstream analysis.

### `03_epithelial_reclustering.R`

Cleans and combines the epithelial populations, performs SCTransform normalization and Harmony integration, and generates region-specific epithelial clusters and marker tables.

### `04_epithelial_annotation_figures.R`

Applies the final epithelial annotations and generates the annotated epithelial UMAPs, marker-expression plots, reference tables, and final Seurat objects.

---

## Repository structure

```text
bovine-oviduct-scRNAseq/
│
├── scripts/
│   ├── 01_qc_clustering_all_cells.R
│   ├── 02_celltype_annotation.R
│   ├── 03_epithelial_reclustering.R
│   └── 04_epithelial_annotation_figures.R
│
├── metadata/
│   └── markers.xlsx
│
├── environment/
│   ├── environment.yml
│   ├── install_packages.R
│   ├── installed_R_packages.csv
│   └── sessionInfo.txt
│
├── Matrix/
├── processed_data/
├── results/
├── .gitignore
└── README.md
```

The `Matrix/`, `processed_data/`, and `results/` directories are excluded from version control because they contain large input matrices, intermediate Seurat objects, or generated analysis outputs.

---

## Software

The original analysis was performed using:

- **R 4.4.1**
- **Seurat 5.4.0**
- **Harmony 1.2.4**

Additional R packages used by the workflow include **Matrix, future, future.apply, dplyr, tidyr, ggplot2, ggrepel, patchwork, readxl, and writexl**.

The software environment used for the original analysis is documented in:

- `environment/sessionInfo.txt`
- `environment/installed_R_packages.csv`

A Conda environment definition and R dependency installation script are also provided to facilitate recreation of the analysis environment.

---

## Running the workflow

Create and activate the Conda environment:

```bash
conda env create -f environment/environment.yml
conda activate bovine_oviduct_scrnaseq
```

Install the required R packages:

```bash
Rscript environment/install_packages.R
```

Place the PIPseeker raw count matrices in the expected `Matrix/` directory structure and execute the analysis sequentially:

```bash
Rscript scripts/01_qc_clustering_all_cells.R
Rscript scripts/02_celltype_annotation.R
Rscript scripts/03_epithelial_reclustering.R
Rscript scripts/04_epithelial_annotation_figures.R
```

The complete workflow can be computationally intensive, particularly during SCTransform normalization, dimensionality reduction, clustering, and marker detection.

---

## Marker genes and manual annotation

The marker-gene reference used to support cell-type and epithelial-subtype interpretation is provided in:

```text
metadata/markers.xlsx
```

Final cluster identities were manually curated and are explicitly encoded in the annotation scripts. This preserves the biological annotations used in the study while keeping the annotation procedure transparent and reproducible.

---

## Data and resources

Raw and processed sequencing data will be made available through the **NCBI Gene Expression Omnibus (GEO)**.

The GEO accession number will be added upon deposition.

Large sequencing matrices and intermediate Seurat objects are not tracked directly in this GitHub repository.

---

## Interactive cell atlas

An interactive **Shiny cell atlas** is available for exploration of gene expression across the bovine oviduct single-cell dataset:

https://shiny-public.fgcz.uzh.ch/app/scrna_seq_oviduct_btaurus

The source code for the interactive atlas is maintained separately from the analysis workflow in this repository.

---

## Citation

This repository accompanies a manuscript describing the single-cell transcriptomic characterization of the bovine oviduct.

Publication and citation information will be added upon publication.

---

## Author

**Álvaro López-Valiñas, PhD**  
Bioinformatics · Single-cell genomics · Transcriptomics  
ORCID: 0000-0002-7492-5108
