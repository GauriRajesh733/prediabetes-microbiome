# Prediabetes 16S rRNA Microbiome Analysis Pipeline

## Overview

The purpose of this pipeline is to perform unsupervised analysis of 16S rRNA microbiome data to explore prediabetic patient subtypes, differentially abundant taxa, and confounding variables.

The goal of eda.ipynb was to perform a preliminary analysis of the iHMP datasets to determine appropriate preprocessing and normalization steps as well as confounding variables to account for in later analysis.

The goal of exploration.ipynb was to perform PCA analysis or dimensionality reduction before K-Means clustering to identify patient subtypes, Random Forest Biomarker analysis with LOGO cross validation to identify differentially abundant taxa, and UMAP (nonlinear) data visualization to analyze cluster separability as well as grouping along potential confounding variables.

## Dataset

The NIH Human Microbiome Project was a longitudinal study conducted over 10 years in 2 phases (HMP1 and HMP2) that generated 42 terabytes of multi-omics data, with the goal of gaining a better understanding of the impact of the human microbiome on health outcomes (Parks, 2022). The goal of this project is to explore microbiome composition of prediabetic patients using 16S rRNA data from the Integrative Human Microbiome Project (iHMP). All R data files were downloaded from [HMP2Data GitHub Repository](https://github.com/dozmorovlab/HMP2Data/tree/master).

| File              | Description                                 |
| ----------------- | ------------------------------------------- |
| `T2D16S_mtx.rda`  | Taxon abundance data across patient samples |
| `T2D16S_samp.rda` | Patient metadata across samples             |
| `T2D16S_tax.rda`  | Taxonomy details across Greengene IDs       |

## Pipeline

1. Load `.rda` files into Pandas dataframes (`preprocessing.py`).
2. Preprocess dataframes: format taxonomy, clean samples, and filter to feces samples (`preprocessing.py`).
3. Normalize abundance data: filter rare taxa, apply rCLR transformation (`normalization.py`).
4. Dimensionality reduction with PCA to establish upper bound for number of components.
5. K-Means clustering across different combinations of n components and k clusters, evaluated by silhouette scores (`clustering.py`).
6. Random Forest with LOGO cross-validation to identify top differentially abundant taxa.
7. Kruskal-Wallis tests with Benjamini Hochberg FDR correction to validate compositional differences.
8. UMAP visualization of cluster separability.
9. Chi-Squared tests for confounding variables analysis (gender, race).

## Key Findings

### eda.ipynb

1. Microbial composition can differ by body site (confounding variable).
2. Abundance data is highly sparse (97.18% zeros).
3. 77 unique participants across 2208 longitudinal samples.
4. Sequencing depths vary across samples (require normalization).
5. 75.5% caucasian and roughly even gender split in samples (counfounding variables).

### exploration.ipynb

1. PCA revealed 86 components needed to explain 70% of variance.
2. 5 principal components and 2 clusters yielded best silhouette score.
3. 27 out of top 30 taxa identified in RF analysis with LOGO by subject_id had statistically significant difference between clusters.
4. Race and gender had statistically significant different proportions between clusters.

## Project Structure

```
├── eda.ipynb     # Exploratory data analysis and preprocessing
├── exploration.ipynb     # Clustering, biomarker analysis, and validation
├── utils/
│   ├── preprocessing.py     # Data loading, cleaning, body site filtering
│   ├── normalization.py     # Rare taxa filtering and rCLR transformation
│   └── clustering.py     # PCA, K-Means evaluation, data projection
├── data/     # iHMP datasets
├── requirements.txt
└── README.md
```

## Requirements

- Clone the repo
- Install Python 3.10+
- Create virtual environment
- Install dependencies: `python -m pip install -r requirements.txt`
- Run `eda.ipynb` and then `exploration.ipynb`

## References and Methods
The following papers informed the background research methodological choices in this pipeline.


Durazzi, F., Sala, C., Castellani, G., Manfreda, G., Remondini, D., & De Cesare, A. (2021). Comparison between 16S rRNA and shotgun sequencing data for the taxonomic characterization of the gut microbiota. Scientific reports, 11(1), 3030.
<br></br>
Krutkin, D. D., & Kelley, S. T. (2026). Co-occurrence network multicollinearity artefacts using centered log-ratio transformation. bioRxiv, 2026-10.
<br></br>
Kumar, B., Lorusso, E., Fosso, B., & Pesole, G. (2024). A comprehensive overview of microbiome data in the light of machine learning applications: categorization, accessibility, and future directions. Frontiers in microbiology, 15, 1343572.
<br></br>
Li, P., Luo, H., Ji, B., & Nielsen, J. (2022). Machine learning for data integration in human gut microbiome. Microbial Cell Factories, 21(1), 241.
<br></br>
Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi, A., Knight, R., & Zengler, K. (2019). A novel sparse compositional technique reveals microbial perturbations. MSystems, 4(1), 10-1128.
<br></br>
Parks, D. (2022). The Integrative Human Microbiome Project. Microbiomes: Health and the Environment.
<br></br>
Regueira‐Iglesias, A., Balsa‐Castro, C., Blanco‐Pintos, T., & Tomas, I. (2023). Critical review of 16S rRNA gene sequencing workflow in microbiome studies: From primer selection to advanced data analysis. Molecular oral microbiology, 38(5), 347-399.
<br></br>
Swift, D., Cresswell, K., Johnson, R., Stilianoudakis, S., & Wei, X. (2023). A review of normalization and differential abundance methods for microbiome counts data. Wiley Interdisciplinary Reviews: Computational Statistics, 15(1), e1586.
