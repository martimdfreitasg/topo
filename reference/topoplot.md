# Plot Combined Topological Dendrogram, Clusters, and Alignment

Wrapper that computes alignment topological distances, dynamic tree-cut
clusters, and an optionally bootstrapped UPGMA dendrogram, then renders
them together with the alignment and optional domain highlights.

## Usage

``` r
topoplot(
  fasta_path = NULL,
  metric = c("gaps", "residues", "both"),
  highlight_regions = NULL,
  highlight_colors = NULL,
  bootstrap = 1,
  boot_threshold = NULL,
  deepSplit = 2,
  minClusterSize = 2
)
```

## Arguments

- fasta_path:

  Path to a FASTA alignment file or an
  [`ape::AAbin`](https://rdrr.io/pkg/ape/man/AAbin.html) /
  [`ape::DNAbin`](https://rdrr.io/pkg/ape/man/DNAbin.html) object.

- metric:

  Distance metric (`"gaps"`, `"residues"`, or `"both"`).

- highlight_regions:

  Optional list of positive integer vectors defining alignment column
  indices to highlight.

- highlight_colors:

  Optional character vector of colors corresponding to
  `highlight_regions`. Defaults to `"Set 2"` from
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html).

- bootstrap:

  Positive integer number of bootstrap replicates. When `1` (default),
  bootstrapping is omitted.

- boot_threshold:

  Optional numeric percentage in `[0, 100]` below which internal nodes
  are collapsed into polytomies.

- deepSplit:

  Cluster splitting sensitivity passed to
  [`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md).
  Default is `2`.

- minClusterSize:

  Minimum cluster size passed to
  [`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md).
  Default is `2`.

## Value

A combined `ggtree`/`ggplot` object.

## Details

Runs
[`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md),
[`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md),
and
[`topodend()`](https://martimdfreitasg.github.io/topo/reference/topodend.md)
once and passes the cached objects through the plotting pipeline to
avoid redundant I/O or distance computations. See
[`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md)
for metric definitions,
[`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md)
for dynamic clustering parameters, and
[`topodend()`](https://martimdfreitasg.github.io/topo/reference/topodend.md)
for bootstrap and polytomy collapsing.

For reproducible bootstrap values and clustering, call
[`set.seed()`](https://rdrr.io/r/base/Random.html) prior to running
`topoplot()`.

## References

Langfelder, P., Zhang, B., & Horvath, S. (2008). Defining clusters from
a hierarchical cluster tree: the Dynamic Tree Cut package for R.
*Bioinformatics*, 24(5), 719–720.
[doi:10.1093/bioinformatics/btm563](https://doi.org/10.1093/bioinformatics/btm563)

Yu, G., Smith, D. K., Zhu, H., Guan, Y., & Lam, T. T.-Y. (2017). ggtree:
an R package for visualization and annotation of phylogenetic trees with
their covariates and other associated data. *Methods in Ecology and
Evolution*, 8(1), 28–36.
[doi:10.1111/2041-210X.12628](https://doi.org/10.1111/2041-210X.12628)

## Examples

``` r
fasta_path = system.file("extdata", "test.fasta", package = "topo")
final_plot = topoplot(fasta_path, metric = "gaps")
final_plot
```
