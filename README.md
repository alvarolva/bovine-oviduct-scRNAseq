# Bovine oviduct single-cell RNA-seq

### Single-cell transcriptomic characterization of the bovine oviduct

This repository contains the reproducible single-cell RNA-seq analysis workflow used to characterize cellular populations across three anatomical regions of the bovine oviduct: the **infundibulum (INF), ampulla (AMP), and isthmus (IST)**.

The dataset comprises **15 biological samples**, with five samples from each anatomical region. Single-cell libraries were generated using **PIPseq IV chemistry (Fluent Biosciences)** and processed with **PIPseeker™ v3.3** against the *Bos taurus* **ARS-UCD2.0** reference genome.

The computational workflow provided here starts from the resulting **gene-by-cell count matrices**.

---

## Workflow

![Bovine oviduct scRNA-seq workflow](docs/workflow.png)

The workflow comprises an all-cell analysis followed by dedicated epithelial-cell extraction, integration, reclustering and annotation.

Scripts `01` and `03` provide the computational re-analysis from the count matrices. Scripts `02` and `04` use reduced historical Seurat objects as canonical checkpoints to reproduce the cluster structure, annotations and downstream manuscript outputs.

Exact dimensionality-reduction and clustering results may vary across software versions and computational environments despite fixed random seeds. The canonical checkpoints therefore provide a stable starting point for reproduction of the manuscript results.

---

## Pipeline

```text
00_download_data.R
        │
        ▼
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

- `00_download_data.R` downloads and verifies the data required to run the workflow.
- `01_qc_clustering_all_cells.R` performs quality control, normalization, dimensionality reduction, clustering and marker identification from the PIPseeker count matrices.
- `02_celltype_annotation.R` reproduces the canonical all-cell clustering, performs manual cell-type annotation and extracts epithelial populations.
- `03_epithelial_reclustering.R` performs epithelial-cell normalization, integration, reclustering and marker identification.
- `04_epithelial_annotation_figures.R` reproduces the canonical epithelial clustering and generates the final annotations and manuscript outputs.

---

## Repository structure

```text
bovine-oviduct-scRNAseq/
├── scripts/          Analysis scripts
├── metadata/         Marker-gene definitions and supporting metadata
├── environment/      Software environment and package information
├── docs/             Workflow documentation
├── results/          Canonical tables and figures
├── processed_data/   Generated and downloaded Seurat objects
└── Matrix/           PIPseeker gene-by-cell count matrices
```

Large input data and Seurat objects are distributed separately through Zenodo and are retrieved automatically by `scripts/00_download_data.R`.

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

Download and verify the required data:

```bash
Rscript scripts/00_download_data.R
```

Run the analysis sequentially:

```bash
Rscript scripts/01_qc_clustering_all_cells.R
Rscript scripts/02_celltype_annotation.R
Rscript scripts/03_epithelial_reclustering.R
Rscript scripts/04_epithelial_annotation_figures.R
```

The workflow was validated using **R 4.4.1**, **Seurat 5.4.0**, **SeuratObject 5.4.0**, **sctransform 0.4.3**, and **Harmony 1.2.4**. Additional environment information is provided in `environment/`.

---

## Data availability

The data required to reproduce the computational workflow are deposited in Zenodo:

- **Canonical Seurat checkpoints:** DOI `10.5281/zenodo.22303476`
- **PIPseeker gene-by-cell count matrices:** DOI `10.5281/zenodo.22304210`

The original sequencing data will be available through the **NCBI Gene Expression Omnibus (GEO)**.

**GEO accession:** pending

FASTQ processing with PIPseeker™ v3.3 is upstream of the computational workflow provided in this repository. The reproducible analysis presented here therefore begins with the PIPseeker gene-by-cell count matrices.

---

## Interactive cell atlas

An interactive browser for exploring gene expression across the bovine oviduct single-cell dataset is available through the Functional Genomics Center Zurich:

https://shiny-public.fgcz.uzh.ch/app/scrna_seq_oviduct_btaurus

---

## Citation

Manuscript in preparation.

---

## Author

**Álvaro López-Valiñas, PhD**  
Bioinformatics · Single-cell genomics · Transcriptomics  
ORCID: 0000-0002-7492-5108