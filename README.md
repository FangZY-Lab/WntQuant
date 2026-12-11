# WntQuant

A directional, evidence-graded framework for deriving, purifying, and
consolidating Wnt pathway gene signatures from multi-cohort transcriptomes.

## Highlights

- **Direction-resolved quantification.** WntQuant separates activation genes
  (up-regulated with pathway activity) from inhibition genes (down-regulated),
  producing a context-insensitive yet directionally clear signature rather than
  an undirected gene list.
- **Cross-study differential meta-analysis.** limma, t-test, and Wilcoxon
  frameworks are unified with six p-value integration schemes (Fisher,
  z-transform, logit, Cauchy combination test, sumz, and geometric mean) to
  synthesize evidence across sub-datasets.
- **Directional Evidence Score (DES).** A novel, quantitative confidence score fuses
  directional p-values and fold changes, with KNN imputation and
  quantile/rank-based thresholding, to retain only high-confidence Wnt
  associations.
- **Dual discovery and validation.** The same pipeline both de novo-derives
  signatures and validates external Wnt gene sets through fGSEA, connecting
  data-driven and hypothesis-driven analyses.
- **Redundancy-aware consolidation.** Jaccard, Sørensen-Dice, and hub-based
  similarity coefficients, combined with graph-component detection or
  hierarchical clustering, resolve biological redundancy and return compact,
  interpretable signatures.

## What is WntQuant?

WntQuant derives and refines gene signatures of Wnt pathway activity from
multiple expression datasets. Given samples split into high-Wnt (H) and
low-Wnt (L) groups, it returns two kinds of genes:

- **Activation genes**: higher expression in the high-Wnt group.
- **Inhibition genes**: higher expression in the low-Wnt group.

Unlike conventional single-dataset or undirected approaches, WntQuant
explicitly resolves the direction of each association and removes redundant
gene sets, yielding compact, high-confidence signatures ready for downstream
functional and clinical studies.

## How it works

WntQuant has three steps, each implemented as one function:

1. `Get_Wnt_denovo_genesets` - runs differential analysis (limma, t-test, or
   Wilcoxon test) between the H and L groups and ranks genes into activation
   and inhibition signatures. Sub-datasets that share the same prefix before
   `_` are meta-analyzed together.
2. `Wnt_purification_system` - computes the Directional Evidence Score (DES) to clean
   de novo signatures, or validates external Wnt gene sets using fGSEA.
3. `Merge_Wnt_genesets` - drops gene sets that are too small and merges highly
   similar ones using Jaccard similarity.

## Pipeline overview

```mermaid
flowchart TB

    %% ================= INPUT =================
    subgraph INPUT["Input"]
        EXP["Expression matrices<br/>(genes x samples)"]
        GRP["Group files<br/>(Tag, group)"]
        GHL["group_HL<br/>(H / L mapping)"]
        PRIOR["Prior gene sets"]
        GMT["External gene sets<br/>(GMT, optional)"]
    end

    %% ================= MODULE 1 =================
    subgraph M1["Module 1: Get_Wnt_denovo_genesets"]
        direction TB
        L1["Load data via get()"]
        G1["Group sub-datasets<br/>by prefix"]
        DE["Differential analysis"]
        DE1["limma"]
        DE2["t_test"]
        DE3["wilcox_test"]
        STAT["Per-gene logFC<br/>and P-value"]
        META{"Multiple<br/>sub-datasets?"}
        PCOMB["P-value integration"]
        P1["fisher"]
        P2["z.transform"]
        P3["logit"]
        P4["cct"]
        P5["sumz"]
        P6["geometric_mean"]
        SCR["Gene screening"]
        S1["rank: top_genes"]
        S2["threshold:<br/>gene_Pfilter<br/>+ gene_FCfilter"]
        DIR["Direction assignment"]
        D1["Activation (logFC > 0)"]
        D2["Inhibition (logFC < 0)"]
        OUT1["De novo signatures"]
    end

    %% ================= MODULE 2 =================
    subgraph M2["Module 2: Wnt_purification_system"]
        direction TB
        L2["Load data via get()"]
        DEB["Differential analysis"]
        MAT["P-value and<br/>fold-change matrices"]
        NAF["NA filter (na_ratio)"]
        KNN{"using_KNN?"}
        KNNY["KNN imputation"]
        KNNN["Keep as-is"]
        DSTAT["DES statistics"]
        E1["arithmetic_mean"]
        E2["median"]
        E3["geometric_mean"]
        E4["sumz"]
        DW["Direction weighting"]
        W1["using_FC = TRUE<br/>(log2FC)"]
        W2["using_FC = FALSE<br/>(sign)"]
        DES["Directional Evidence<br/>Score (DES)"]
        PURP{"purpose?"}
        CLEAN["cleaned"]
        VALID["validated"]
        THR["Thresholding"]
        T1["quantile"]
        T2["rank"]
        INTER["Intersect with<br/>input gene sets"]
        FSEA["fGSEA<br/>(min.sz / max.sz)"]
        OUT2A["Purified signatures"]
        OUT2B["fGSEA result"]
    end

    %% ================= MODULE 3 =================
    subgraph M3["Module 3: Merge_Wnt_genesets"]
        direction TB
        IN3["Activation and<br/>inhibition gene sets"]
        FILT["Remove empty / NA<br/>columns"]
        DEL{"delete_GN?"}
        DT["delete_time:<br/>before / after"]
        MIN["min_GN size filter"]
        SIM["Similarity matrix"]
        SJ["Jaccard"]
        SSD["Sorensen-Dice"]
        SHP["Hub-Promoted"]
        SHD["Hub-Depressed"]
        BASIS{"de_redundant_basis?"}
        GRAPH["igraph_component"]
        HC["Hierarchical clustering"]
        H1["ward.D / ward.D2"]
        H2["single / complete"]
        H3["average / mcquitty"]
        H4["median / centroid"]
        UNION["Union merge<br/>(similarity threshold)"]
        OUT3["Joint signatures"]
    end

    %% ================= OUTPUT =================
    subgraph OUT["Output"]
        FINAL["Final non-redundant<br/>Wnt signatures"]
        NET["Jaccard network<br/>(UP / DN)"]
    end

    %% ================= EDGES: Module 1 =================
    EXP --> L1
    GRP --> L1
    GHL --> L1
    L1 --> G1 --> DE
    DE --> DE1
    DE --> DE2
    DE --> DE3
    DE1 --> STAT
    DE2 --> STAT
    DE3 --> STAT
    STAT --> META
    META -->|yes| PCOMB
    META -->|no| SCR
    PCOMB --> P1
    PCOMB --> P2
    PCOMB --> P3
    PCOMB --> P4
    PCOMB --> P5
    PCOMB --> P6
    P1 --> SCR
    P2 --> SCR
    P3 --> SCR
    P4 --> SCR
    P5 --> SCR
    P6 --> SCR
    PRIOR --> SCR
    SCR --> S1
    SCR --> S2
    S1 --> DIR
    S2 --> DIR
    DIR --> D1
    DIR --> D2
    D1 --> OUT1
    D2 --> OUT1

    %% ================= EDGES: Module 2 =================
    EXP --> L2
    GRP --> L2
    GHL --> L2
    L2 --> DEB --> MAT --> NAF --> KNN
    KNN -->|TRUE| KNNY
    KNN -->|FALSE| KNNN
    KNNY --> DSTAT
    KNNN --> DSTAT
    DSTAT --> E1
    DSTAT --> E2
    DSTAT --> E3
    DSTAT --> E4
    E1 --> DES
    E2 --> DES
    E3 --> DES
    E4 --> DES
    DW --> W1
    DW --> W2
    W1 --> DES
    W2 --> DES
    DES --> PURP
    PURP -->|cleaned| CLEAN
    PURP -->|validated| VALID
    CLEAN --> THR
    THR --> T1
    THR --> T2
    T1 --> INTER
    T2 --> INTER
    INTER --> OUT2A
    VALID --> FSEA
    GMT --> FSEA
    FSEA --> OUT2B

    %% ================= EDGES: Module 3 =================
    OUT1 --> IN3
    OUT2A --> IN3
    IN3 --> FILT --> DEL
    DEL -->|TRUE| DT
    DEL -->|FALSE| SIM
    DT --> MIN --> SIM
    SIM --> SJ
    SIM --> SSD
    SIM --> SHP
    SIM --> SHD
    SJ --> BASIS
    SSD --> BASIS
    SHP --> BASIS
    SHD --> BASIS
    BASIS -->|igraph_component| GRAPH
    BASIS -->|agglomeration| HC
    HC --> H1
    HC --> H2
    HC --> H3
    HC --> H4
    H1 --> UNION
    H2 --> UNION
    H3 --> UNION
    H4 --> UNION
    GRAPH --> UNION
    UNION --> OUT3
    OUT3 --> FINAL
    GRAPH --> NET
    NET --> FINAL
```

## Installation

Restart R first so no packages are loaded (on Windows a loaded DLL cannot be
replaced). Then, in a fresh R session, the easiest way to install WntQuant with
all of its CRAN and Bioconductor dependencies is with `pak`:

```r
install.packages("pak")
pak::pkg_install("FangZY-Lab/WntQuant")
```

`pak` automatically installs `limma`, `fgsea`, `impute`, and `survcomp` from
Bioconductor, plus `doBy`, `dplyr`, `igraph`, `magrittr`, `metap`, and
`reshape2` from CRAN.

Alternatively, install the dependencies explicitly, then install WntQuant
without upgrading any existing packages:

```r
install.packages("BiocManager")
BiocManager::install(c("limma", "fgsea", "impute", "survcomp"))
install.packages(c("doBy", "dplyr", "igraph", "magrittr", "metap", "reshape2"))

install.packages("remotes")
remotes::install_github("FangZY-Lab/WntQuant", upgrade = FALSE)
```

Then load it:

```r
library(WntQuant)
```

## Data format

WntQuant reads data from the calling environment via `get()`. Create the data
objects in the same environment where you call the functions (for example, at
the top level or in the same R Markdown chunk). For each dataset you need:

- An expression data frame named `<Dataset>` with genes as rows and samples as
  columns.
- A group data frame named `<Dataset>_G` with a `Tag` column (sample IDs
  matching the expression column names) and a `group` column (group labels).
- A `group_HL` data frame with columns `Accession`, `Group1`, `Group2`,
  `Group1_Status`, and `Group2_Status`, where each status is `"H"` or `"L"`.

Dataset names that share the same prefix before `_` (for example `SimDataC_a`,
`SimDataC_b`, `SimDataC_c`) are grouped and meta-analyzed as one study. Each
study can use its own comparison-group labels in `group_HL`.

`file_paths` is the directory where result files are written when
`export_file = TRUE`.

## Quick start example

This example creates five simulated studies (eight datasets in total) and runs
the full pipeline. `SimDataC` has three sub-datasets and `SimDataE` has two;
both use their own comparison-group labels, while `SimDataA`, `SimDataB`, and
`SimDataD` are single datasets.

```r
library(WntQuant)
set.seed(123)

make_dataset <- function(n_genes = 100, n_h = 30, n_l = 30, seed = 1,
                         group1 = "GroupA", group2 = "GroupB") {
  set.seed(seed)
  n_samples <- n_h + n_l
  samples <- c(paste0("S", seq_len(n_h)), paste0("S", n_h + seq_len(n_l)))

  mat <- matrix(rnorm(n_samples * n_genes), nrow = n_genes, ncol = n_samples)
  # Activation genes: higher in the H group.
  mat[1:10, seq_len(n_h)] <- mat[1:10, seq_len(n_h)] + 2
  # Inhibition genes: higher in the L group.
  mat[11:20, n_h + seq_len(n_l)] <- mat[11:20, n_h + seq_len(n_l)] + 2

  expr <- as.data.frame(mat)
  rownames(expr) <- paste0("GENE", seq_len(n_genes))
  colnames(expr) <- samples

  group <- data.frame(
    Tag = samples,
    group = c(rep(group1, n_h), rep(group2, n_l)),
    stringsAsFactors = FALSE
  )
  list(expr = expr, group = group)
}

dA  <- make_dataset(seed = 11)
dB  <- make_dataset(seed = 22)
dCa <- make_dataset(seed = 31, group1 = "GroupC1", group2 = "GroupC2")
dCb <- make_dataset(seed = 32, group1 = "GroupC1", group2 = "GroupC2")
dCc <- make_dataset(seed = 33, group1 = "GroupC1", group2 = "GroupC2")
dD  <- make_dataset(seed = 44)
dEa <- make_dataset(seed = 51, group1 = "GroupE1", group2 = "GroupE2")
dEb <- make_dataset(seed = 52, group1 = "GroupE1", group2 = "GroupE2")

SimDataA   <- dA$expr;  SimDataA_G   <- dA$group
SimDataB   <- dB$expr;  SimDataB_G   <- dB$group
SimDataC_a <- dCa$expr; SimDataC_a_G <- dCa$group
SimDataC_b <- dCb$expr; SimDataC_b_G <- dCb$group
SimDataC_c <- dCc$expr; SimDataC_c_G <- dCc$group
SimDataD   <- dD$expr;  SimDataD_G   <- dD$group
SimDataE_a <- dEa$expr; SimDataE_a_G <- dEa$group
SimDataE_b <- dEb$expr; SimDataE_b_G <- dEb$group

group_HL <- data.frame(
  Accession = c("SimDataA", "SimDataB", "SimDataC_a", "SimDataC_b", "SimDataC_c",
                "SimDataD", "SimDataE_a", "SimDataE_b"),
  Group1 = c("GroupA", "GroupA", "GroupC1", "GroupC1", "GroupC1",
             "GroupA", "GroupE1", "GroupE1"),
  Group2 = c("GroupB", "GroupB", "GroupC2", "GroupC2", "GroupC2",
             "GroupB", "GroupE2", "GroupE2"),
  Group1_Status = "H",
  Group2_Status = "L",
  stringsAsFactors = FALSE
)

out_dir <- tempdir()

datasets <- c(
  "SimDataA", "SimDataB",
  "SimDataC_a", "SimDataC_b", "SimDataC_c",
  "SimDataD", "SimDataE_a", "SimDataE_b"
)

# 1. Derive direction-resolved de novo signatures.
denovo <- Get_Wnt_denovo_genesets(
  file_paths = out_dir,
  expression_accession_vector = datasets,
  group_HL = group_HL,
  gene_difference_method = "limma",
  alternative = "two.sided",
  threshold_or_rank = "rank",
  top_genes = 30
)

# 2. Refine the signatures with the Directional Evidence Score (DES).
refined <- Wnt_purification_system(
  file_paths = out_dir,
  expression_accession_vector = datasets,
  group_HL = group_HL,
  activation_geneset = denovo$activation,
  inhibition_geneset = denovo$inhibition,
  purpose = "cleaned",
  threshold_type = "quantile",
  quantile_threshold = 0.9
)

# 3. Consolidate biologically redundant signatures.
merged <- Merge_Wnt_genesets(
  file_paths = out_dir,
  activation_geneset = refined$update_activation_geneset,
  inhibition_geneset = refined$update_inhibition_geneset,
  delete_GN = TRUE,
  min_GN = 3
)

str(merged$joint_activation_geneset)
str(merged$joint_inhibition_geneset)
```

If it works, the final activation signature contains the planted activation
genes (`GENE1`-`GENE10`) and the inhibition signature contains the planted
inhibition genes (`GENE11`-`GENE20`).

## Function reference

### `Get_Wnt_denovo_genesets()`

De novo derivation of direction-resolved Wnt activation and inhibition
signatures through cross-study differential meta-analysis.

```r
Get_Wnt_denovo_genesets(
  file_paths,
  expression_accession_vector,
  group_HL,
  gene_difference_method = "limma",
  alternative = "two.sided",
  p_combine_method = "fisher",
  threshold_or_rank = "rank",
  top_genes = 500,
  gene_Pfilter = 0.05,
  gene_FCfilter = 1,
  export_file = FALSE
)
```

| Argument | Description | Default |
| --- | --- | --- |
| `file_paths` | Working directory where result files are written when `export_file = TRUE`. | required |
| `expression_accession_vector` | Character vector of dataset names. Each must exist in the global environment as an expression data frame (genes as rows, samples as columns), with a matching `<Dataset>_G` group data frame. | required |
| `group_HL` | Data frame that maps group labels to Wnt high/low status. Columns: `Accession`, `Group1`, `Group2`, `Group1_Status`, `Group2_Status`, where each status is `"H"` or `"L"`. | required |
| `gene_difference_method` | Differential test used between the H and L groups: `"limma"`, `"t_test"`, or `"wilcox_test"`. | `"limma"` |
| `alternative` | Test direction: `"two.sided"`, `"less"`, or `"greater"`. | `"two.sided"` |
| `p_combine_method` | p-value integration across sub-datasets sharing the same prefix: `"fisher"`, `"z.transform"`, `"logit"`, `"cct"`, `"sumz"`, or `"geometric_mean"`. | `"fisher"` |
| `threshold_or_rank` | Gene selection strategy: `"rank"` keeps the top-ranked genes by p-value, `"threshold"` uses p-value and fold-change cutoffs. | `"rank"` |
| `top_genes` | Number of top-ranked genes retained when `threshold_or_rank = "rank"`. | `500` |
| `gene_Pfilter` | p-value cutoff when `threshold_or_rank = "threshold"`. | `0.05` |
| `gene_FCfilter` | log2 fold-change cutoff when `threshold_or_rank = "threshold"`. | `1` |
| `export_file` | Logical. If `TRUE`, write the activation / inhibition tables to tab-delimited files in `file_paths`. | `FALSE` |

With `alternative = "two.sided"` it returns a list with `activation` and
`inhibition` data frames (one column per dataset prefix, containing ranked gene
IDs). With `alternative = "greater"` or `"less"` only one direction is tested,
so a single data frame is returned instead of a list.

### `Wnt_purification_system()`

Evidence-graded refinement of Wnt signatures using the Directional Evidence
Score (DES), or fGSEA-based validation of external Wnt gene sets.

```r
Wnt_purification_system(
  file_paths,
  expression_accession_vector,
  group_HL,
  gene_difference_method = "limma",
  alternative = "two.sided",
  p_combine_method = "fisher",
  using_FC = FALSE,
  na_ratio = 0.5,
  using_KNN = TRUE,
  statistics = "arithmetic_mean",
  purpose = "cleaned",
  threshold_type = "quantile",
  rank_threshold = 100,
  quantile_threshold = 0.99,
  activation_geneset = NA,
  inhibition_geneset = NA,
  geneSets_gmt = NA,
  min.sz = 1,
  max.sz = 10000,
  export_file = FALSE
)
```

> Note: `activation_geneset = NA` and `inhibition_geneset = NA` are only the
> function defaults. For `purpose = "cleaned"`, you must pass the data frames
> returned by `Get_Wnt_denovo_genesets()` (that is, `denovo$activation` and
> `denovo$inhibition`), as shown in the Quick start example.

| Argument | Description | Default |
| --- | --- | --- |
| `file_paths` | Working directory where result files are written when `export_file = TRUE`. | required |
| `expression_accession_vector` | Character vector of dataset names (same requirement as above). | required |
| `group_HL` | Group-to-H/L mapping (same format as above). | required |
| `gene_difference_method` | Differential test: `"limma"`, `"t_test"`, or `"wilcox_test"`. | `"limma"` |
| `alternative` | Test direction: `"two.sided"`, `"less"`, or `"greater"`. | `"two.sided"` |
| `p_combine_method` | p-value integration method: `"fisher"`, `"z.transform"`, `"logit"`, `"cct"`, `"sumz"`, or `"geometric_mean"`. | `"fisher"` |
| `using_FC` | Logical, used under `alternative = "two.sided"`. If `TRUE`, weight p-values with the actual log2FC; if `FALSE`, weight by `sign(log2FC)`. | `FALSE` |
| `na_ratio` | Maximum allowed missing-value proportion per gene across samples. Genes above this are removed. | `0.5` |
| `using_KNN` | Logical. If `TRUE`, impute missing values with KNN before computing the DES. | `TRUE` |
| `statistics` | DES p-value integration: `"arithmetic_mean"`, `"median"`, `"geometric_mean"`, or `"sumz"`. | `"arithmetic_mean"` |
| `purpose` | `"cleaned"` refines de novo gene sets; `"validated"` evaluates external gene sets with fGSEA. | `"cleaned"` |
| `threshold_type` | Thresholding for selecting high-confidence genes: `"quantile"` or `"rank"`. | `"quantile"` |
| `rank_threshold` | Number of top-ranked genes retained when `threshold_type = "rank"`. | `100` |
| `quantile_threshold` | DES quantile cutoff (0 to 1). Under `"two.sided"`, genes above and below this quantile are kept. | `0.99` |
| `activation_geneset` | Data frame of activation gene sets to clean (required for `purpose = "cleaned"`). | `NA` |
| `inhibition_geneset` | Data frame of inhibition gene sets to clean (required for `purpose = "cleaned"`). | `NA` |
| `geneSets_gmt` | External gene sets for validation; a data frame with `term` and `gene` columns (for example from `clusterProfiler::read.gmt`). Required for `purpose = "validated"`. | `NA` |
| `min.sz` | Minimum gene set size for fGSEA. | `1` |
| `max.sz` | Maximum gene set size for fGSEA. | `10000` |
| `export_file` | Logical. If `TRUE`, write the cleaned tables to `file_paths`. | `FALSE` |

For `purpose = "cleaned"`, returns
`list(update_activation_geneset, update_inhibition_geneset, cleaning_system)`.
For `purpose = "validated"`, returns `list(fGSEA_result, validated_system)`.

### `Merge_Wnt_genesets()`

Network-based consolidation that removes low-content and biologically
redundant Wnt signatures.

```r
Merge_Wnt_genesets(
  file_paths,
  activation_geneset,
  inhibition_geneset,
  delete_GN = TRUE,
  delete_time = "before",
  min_GN = 5,
  integration_method = "Jaccard",
  de_redundant_basis = "igraph_component",
  similarity = 0.3,
  export_file = FALSE
)
```

| Argument | Description | Default |
| --- | --- | --- |
| `file_paths` | Working directory where result files are written when `export_file = TRUE`. | required |
| `activation_geneset` | Data frame of activation gene sets to merge (columns are gene sets). | required |
| `inhibition_geneset` | Data frame of inhibition gene sets to merge. | required |
| `delete_GN` | Logical. If `TRUE`, remove gene sets with too few genes. | `TRUE` |
| `delete_time` | When to filter by size: `"before"` or `"after"` integration. | `"before"` |
| `min_GN` | Minimum number of genes in a gene set; sets below this are removed. | `5` |
| `integration_method` | Similarity coefficient: `"Jaccard"`, `"Sorensen-Dice"`, `"Hub-Promoted"`, or `"Hub-Depressed"`. | `"Jaccard"` |
| `de_redundant_basis` | Redundancy-removal strategy: `"igraph_component"`, or a hierarchical-clustering method such as `"agglomeration_ward.D"`, `"agglomeration_ward.D2"`, `"agglomeration_single"`, `"agglomeration_complete"`, `"agglomeration_average"`, `"agglomeration_mcquitty"`, `"agglomeration_median"`, or `"agglomeration_centroid"`. | `"igraph_component"` |
| `similarity` | Similarity threshold above which gene sets are merged. | `0.3` |
| `export_file` | Logical. If `TRUE`, write the merged tables to `file_paths`. | `FALSE` |

Returns `list(joint_activation_geneset, joint_inhibition_geneset)`; when
`de_redundant_basis = "igraph_component"`, it also returns
`jaccard_network_UP` and `jaccard_network_DN`.

## Notes

1. Data must be accessible in the calling environment and named exactly
   `<Dataset>` and `<Dataset>_G`.
2. Sub-datasets sharing the same prefix (for example `SimDataC_a`,
   `SimDataC_b`, `SimDataC_c`) are meta-analyzed together as one study.
3. `file_paths` is only used for writing result files when `export_file =
   TRUE`.

## Author

Dingkang Zhao (赵定康)

Email: <dingkang.25@intl.zju.edu.cn>
