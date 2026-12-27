# topo

**Evaluating gap and residue topologies in sequence alignments**

`topo` is an R package for clustering and visualizing multiple sequence
alignments based on the structural topology of residues and gaps,
providing concrete, reproducible metrics rather than relying on visual
inspection alone. It generates publication-ready figures that integrate
an optionally bootstrapped UPGMA dendrogram, dynamic cluster
assignments, and a highlighted alignment into a single plot.

## Scientific Context

Traditional substitution-based phylogenetic methods (e.g., Maximum
Likelihood or Bayesian inference) optimize for point-substitution
history and typically treat alignment gaps as missing data or under
simplified indel models. While indispensable for inferring evolutionary
descent, they can obscure large-scale structural rearrangements such as
domain losses, splice isoforms, or lineage-specific insertion/deletion
(indel) architectures.

`topo` is designed as a **complementary** structural analysis step:

- **Choice of metrics
  ([`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md))**:
  Alignments are encoded as binary matrices (`1` = gap, `0` = residue),
  deduplicated into unique patterns, and compared using one of three
  metrics:
  - `"gaps"` (Jaccard distance on gaps): Ignores shared residue
    positions (double-zeros) to isolate shared indel signatures.
  - `"residues"` (Jaccard distance on residues): Ignores shared gap
    blocks to focus on shared occupied domain architecture.
  - `"both"` (normalized Hamming distance): Weights shared gaps and
    shared residues symmetrically across all columns.
- **Dynamic tree cutting
  ([`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md))**:
  Instead of a fixed height threshold—which struggles with unbalanced
  datasets or clades diverging at different rates—`topo` applies the
  hybrid Dynamic Tree Cut algorithm (Langfelder, Zhang, & Horvath,
  2008), detecting nested clusters from branch shape. Topologies labeled
  `"Unassigned"` do not belong to a group of at least `minClusterSize`
  distinct topologies (default `2`).
- **Bootstrap & polytomies
  ([`topodend()`](https://martimdfreitasg.github.io/topo/reference/topodend.md))**:
  Column resampling via
  [`ape::boot.phylo()`](https://rdrr.io/pkg/ape/man/boot.phylo.html)
  reports node support as percentages (`0`–`100%`). Collapsing
  low-support branches below `boot_threshold` redistributes collapsed
  lengths to child edges.

## Installation

Because `topo` relies on the Bioconductor package `ggtree` for
phylogenetic visualization, install `ggtree` via `BiocManager` before
installing `topo` from CRAN:

``` r

# 1. Install BiocManager if you don't have it
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# 2. Install ggtree from Bioconductor
BiocManager::install("ggtree")

# 3. Install topo from CRAN
install.packages("topo")
```

You can also install the development version from GitHub:

``` r

# install.packages("devtools")
devtools::install_github("martimdfreitasg/topo")
```

## Example

The package includes a synthetic dataset (`test.fasta`) to demonstrate
the main visualization function
([`topoplot()`](https://martimdfreitasg.github.io/topo/reference/topoplot.md)).

``` r

library(topo)

# Locate the bundled test dataset
fasta_path <- system.file("extdata", "test.fasta", package = "topo")

# Generate the complete plot
set.seed(12345)
p <- topoplot(
  fasta_path = fasta_path,
  metric = "gaps",                  # "gaps" (Jaccard), "residues" (Jaccard), or "both" (Hamming)
  bootstrap = 100,                  # Number of bootstrap replicates
  boot_threshold = 70,              # Collapses nodes with < 70% bootstrap support into polytomies
  highlight_regions = list(1:100),  # Structural domains to highlight in the matrix
  highlight_colors = c("#cd5cd8")   # Hex colors for highlighted regions
)

p
```

![](reference/figures/README-example-1.png)

### Retrieving Groups

Use
[`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md)
to inspect how original sequences map onto deduplicated topology groups
and dynamic clusters. You can tune how deep on the tree the clusters are
formed with `deepSplit` (`0`–`4`) and `minClusterSize`.

``` r

set.seed(12345)
cluster_data <- topoclust(
  fasta_path = fasta_path,
  metric = "gaps",
  deepSplit = 2,
  minClusterSize = 2
)

head(cluster_data)
#>   Original_Sequence Assigned_Group    Cluster
#> 1           Seq_One        Group 1  Cluster 1
#> 2           Seq_Two        Group 1  Cluster 1
#> 3         Seq_Three      Seq_Three  Cluster 2
#> 4          Seq_Four       Seq_Four  Cluster 1
#> 5          Seq_Five       Seq_Five Unassigned
#> 6           Seq_Six        Seq_Six  Cluster 1
```

## References

- Langfelder, P., Zhang, B., & Horvath, S. (2008). Defining clusters
  from a hierarchical cluster tree: the Dynamic Tree Cut package for R.
  *Bioinformatics*, 24(5), 719–720.
  <https://doi.org/10.1093/bioinformatics/btm563>
- Paradis, E., & Schliep, K. (2019). ape 5.0: an environment for modern
  phylogenetics and evolutionary analyses in R. *Bioinformatics*, 35(3),
  526–528. <https://doi.org/10.1093/bioinformatics/bty633>
- Yu, G., Smith, D. K., Zhu, H., Guan, Y., & Lam, T. T.-Y. (2017).
  ggtree: an R package for visualization and annotation of phylogenetic
  trees with their covariates and other associated data. *Methods in
  Ecology and Evolution*, 8(1), 28–36.
  <https://doi.org/10.1111/2041-210X.12628>

## Citation

If you use `topo` in your research, please cite it:

> de Freitas, M., Stumpo, P., Guerra-Guimarães, L., & Muñoz-Pajares, A.
> J. (2026). topo: Evaluating Gap and Residue Topologies in Sequence
> Alignments \[Software\]. *CRAN: Contributed Packages*.
> <https://doi.org/10.32614/CRAN.package.topo>
