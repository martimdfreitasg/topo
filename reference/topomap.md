# Plot Alignment and Cluster Ribbon

Visualizes the sequence alignment (residues vs. gaps) alongside its
cluster membership ribbon, ordered according to the UPGMA dendrogram
without drawing the tree branches.

## Usage

``` r
topomap(
  fasta_path = NULL,
  metric = c("gaps", "residues", "both"),
  highlight_regions = NULL,
  highlight_colors = NULL,
  dist_mat = NULL,
  cluster_mapping = NULL,
  deepSplit = 2,
  minClusterSize = 2
)
```

## Arguments

- fasta_path:

  Path to a FASTA alignment file or an
  [`ape::AAbin`](https://rdrr.io/pkg/ape/man/AAbin.html) /
  [`ape::DNAbin`](https://rdrr.io/pkg/ape/man/DNAbin.html) object.
  Optional if `dist_mat` is provided.

- metric:

  Distance metric (`"gaps"`, `"residues"`, or `"both"`).

- highlight_regions:

  Optional list of positive integer vectors defining alignment column
  indices to highlight.

- highlight_colors:

  Optional character vector of colors corresponding to
  `highlight_regions`. Defaults to `"Set 2"` from
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html).

- dist_mat:

  Optional pre-calculated `dist` object from
  [`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md).

- cluster_mapping:

  Optional pre-calculated mapping `data.frame` from
  [`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md).

- deepSplit:

  Cluster splitting sensitivity passed to
  [`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md)
  when `cluster_mapping` is `NULL`. Default is `2`.

- minClusterSize:

  Minimum cluster size passed to
  [`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md)
  when `cluster_mapping` is `NULL`. Default is `2`.

## Value

A `ggtree`/`ggplot` object containing the alignment topology heatmap and
cluster ribbon.

## Details

Residues are drawn in dark gray (`"#333333"`) and gaps in white
(`"#ffffff"`). Optional `highlight_regions` recolor occupied residue
cells within specified alignment column ranges to mark domains or motifs
of interest; if two regions overlap, a warning is issued and the earlier
region takes precedence. Topologies classified as `"Unassigned"` by
[`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md)
are colored neutral gray (`"#BDBDBD"`).

## References

Yu, G., Smith, D. K., Zhu, H., Guan, Y., & Lam, T. T.-Y. (2017). ggtree:
an R package for visualization and annotation of phylogenetic trees with
their covariates and other associated data. *Methods in Ecology and
Evolution*, 8(1), 28–36.
[doi:10.1111/2041-210X.12628](https://doi.org/10.1111/2041-210X.12628)

## Examples

``` r
fasta_path = system.file("extdata", "test.fasta", package = "topo")
map_plot = topomap(fasta_path, metric = "gaps")
map_plot
```
