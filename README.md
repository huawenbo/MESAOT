# MESAOT: Cross-species analysis of sepsis with multireference optimal transport links serglycin to endothelial proteolysis

[![release](https://img.shields.io/badge/release-v1.0.0-orange.svg)](https://img.shields.io/badge/release-v1.0.0-orange.svg)

MESA-OT identifies candidate critical transitions in disease progression and prioritizes genes for investigating the molecular changes at those transitions. It compares shifts in average expression and variation across samples against healthy and disease-stage references. A weighted protein–protein interaction (PPI) network gives biological context to changes in co-expression between genes whose products interact. The analysis is retrospective and uses samples grouped by ordered disease stages.

<img src="assets/Overview.png" alt="Overview" style="zoom: 25%;" />

## Datasets

The six cohorts cover metabolic liver disease, acute lung injury, cancer progression, and sepsis. Sample and group counts refer to the archived MESA-OT inputs and include the reference group.

| Cohort | Species | Expression data | Biological progression studied | Samples | Groups |
| --- | --- | --- | --- | ---: | ---: |
| [GSE48452](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48452) | Human | Liver biopsy microarrays | Liver changes across controls, healthy participants with obesity, steatosis, and steatohepatitis | 73 | 4 |
| [GSE2565](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2565) | Mouse | Lung tissue microarrays | Lung response over the course of experimental acute lung injury | 104 | 10 |
| [GSE154918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154918) | Human | Peripheral blood RNA-seq | Host response across healthy controls, uncomplicated infection, sepsis, and septic shock | 91 | 4 |
| [LUAD](https://portal.gdc.cancer.gov/projects/TCGA-LUAD) | Human | TCGA lung tissue expression | Lung adenocarcinoma across tumor stages, with normal lung tissue as reference | 569 | 8 |
| [COAD](https://portal.gdc.cancer.gov/projects/TCGA-COAD) | Human | TCGA colon tissue expression | Colon adenocarcinoma across tumor stages, with normal colon tissue as reference | 426 | 8 |
| [XJTUSepsis (request access)](mailto:hwb0856@stu.xjtu.edu.cn) | Human | Blood gene expression | Sepsis severity in a hospital cohort grouped by Sequential Organ Failure Assessment (SOFA) score | 155 | 8 |

Access to XJTUSepsis requires authorization from the First Affiliated Hospital of Xi’an Jiaotong University.

## Install

Use Python 3.10 or later and run these commands from the MESA-OT repository root.

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install .
```

## Prepare the inputs

Download the expression and PPI archives and unpack the files under `data/source/` and `PPI/`, respectively. [Expression archive](https://drive.google.com/file/d/1c0SqU3dq22lE5qNlW7wbKG5UqoHKS83_/view) · [PPI archive](https://drive.google.com/file/d/1Gxp5MpbQQ3l4wRtxBOYSaGVxdYS6e7Xy/view)

The example uses the following layout. `--data-root` selects the directory containing `data/` and `PPI/` and defaults to the working directory. For a custom cohort, use its dataset name in the directory and expression filename.

```text
<data-root>/
├── data/source/GSE48452/
│   ├── GSE48452.csv
│   └── group.csv
└── PPI/Human/
    ├── ppi_database.npy
    ├── symbol2id.csv
    └── map_gene_protein.csv
```

- **Expression CSV** has one gene per row, with gene symbols in the first column and samples in the remaining columns.
- **`group.csv`** defines stages with `stage,start,end` columns. Sample ranges are contiguous, zero-based, and end-exclusive. List the healthy reference first, then at least two disease stages in order. Each group needs at least two samples. When an optional `groups.csv` with `sample,stage` columns is present, its stage labels are used with the same sample order and ranges.
- **PPI files** contain a square weighted matrix (`ppi_database.npy`) and two mappings. The first column of `symbol2id.csv` holds gene symbols mapped to `ensembl2` IDs. The `gene_id` column of `map_gene_protein.csv` gives the ID order on both matrix axes.

## Run MESA-OT

### Prepare and score one cohort

With the example inputs in place, run GSE48452 with `--prepare`. Set `--species` (or `-s`) to the name of the PPI subdirectory you want to use.

```bash
mesaot -d GSE48452 --prepare --species Human
```

Preparation averages duplicate gene rows, keeps genes with positive expression in at least 90% of samples, and maps them to the selected PPI database. A mapped gene is retained if it has at least one interaction with another mapped gene at or above `--ppi-level` (default `0.8`). MESA-OT builds this panel in memory and scores it using the full weighted PPI among the retained genes.

### Reproduce the six cohorts

Set `--data-root` to the parent of the extracted `data/` and `PPI/` directories. To reproduce the cohort analyses, use the archived expression inputs and PPI releases and include all groups.

```bash
while read -r cohort species; do
  mesaot -d "$cohort" --data-root /path/to/inputs --prepare --species "$species"
done <<'COHORTS'
GSE48452 Human
GSE2565 Mus
GSE154918 Human
LUAD Human
COAD Human
XJTUSepsis Human
COHORTS
```

### Score an existing aligned panel

Place `<dataset>.csv` and `ppi.npy` or a SciPy sparse `ppi.npz` under `data/process/<dataset>/`. Use the same sample columns as the expression file under `data/source/<dataset>/`, where `group.csv` defines the groups. The PPI must follow the processed gene order on both axes.

```bash
mesaot -d GSE48452
```

For a panel under `data/process_sparse/<dataset>/` with `gene_mapping.csv`, supply `--species` to recover the full weighted PPI from that database. The mapping's `gene` and `global_ppi_row` columns must follow the processed gene order.

## Outputs

By default, results are written to `results/<dataset>/`. Use `-o` to select another directory.

- **`stage_scores.csv`** reports sample counts, aggregate and normalized scores, and candidate transition stages. The aggregate score sums the gene contributions at each stage.
- **`gene_scores.csv`** reports each gene's contribution and rank at each disease stage. The ranking at a candidate transition stage prioritizes genes for follow-up studies of the molecular changes. Exact ties receive the worst rank in the tied group.

For example, the archived GSE154918 analysis flags the sepsis group among the ordered infection-severity groups. Its gene rankings help prioritize which host-response changes to investigate at that stage.

## Method

Each gene is represented by its mean and sample standard deviation at every stage. The marginal score $C_A$ uses a healthy anchor, an equal-stage leave-one-out disease reference, and an adjacent-disease-stage reference weighted by sample residual degrees of freedom. The global directional term and the healthy/global harmonic term each contribute one quarter, and the local directional term contributes one half. Location enters with weight $1/2$ and a bounded cost. $C_\sigma$ uses the same references and sets the location weight to zero.

The PPI contributes $Q$ from the change in healthy-reference correlations when each sample is added separately, and $K$ from stage-level correlation rewiring supported by a gain in correlation strength. The per-gene contribution is

$$
S = C_A\left(1 + \frac{Q}{(n_0+1)^2}\right) + C_\sigma\frac{K}{3\sqrt{3}/4},
$$

where $n_0$ is the healthy sample count. The query response uses the same healthy reference for all samples. The coordination term adds to the dispersion component, and genes without PPI neighbors retain their marginal score.

## Python API

```python
from mesaot import score

contributions = score(values, groups, (rows, cols, weights))
```

`values` is a genes-by-samples array. `groups` holds the sample column indices for each group, with the healthy reference first. The three edge arrays give the PPI row indices, column indices, and weights, with each undirected edge listed once. `contributions` has disease stages in rows and genes in columns.
