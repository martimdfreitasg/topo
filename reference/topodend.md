# Plot Topological Distance Dendrogram

Constructs an average-linkage (UPGMA) dendrogram from alignment
topological distances, with optional column-resampling bootstrap support
and polytomy condensation for weakly supported nodes.

## Usage

``` r
topodend(
  fasta_path = NULL,
  topomatrix = NULL,
  metric = c("gaps", "residues", "both"),
  dist_mat = NULL,
  bootstrap = 1,
  show_tiplab = TRUE,
  boot_threshold = NULL
)
```

## Arguments

- fasta_path:

  Path to a FASTA alignment file or an `ape` `AAbin`/`DNAbin` object.

  Optional if `dist_mat` or `topomatrix` is provided.

- topomatrix:

  Optional numeric binary matrix passed to
  [`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md).

- metric:

  Distance metric (`"gaps"`, `"residues"`, or `"both"`). Ignored when
  `dist_mat` carries a `"metric"` attribute from
  [`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md).

- dist_mat:

  Optional pre-calculated `dist` object from
  [`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md).

- bootstrap:

  Positive integer number of bootstrap replicates. When `1` (default),
  bootstrapping is omitted.

- show_tiplab:

  Logical indicating whether to display tip labels on the dendrogram.
  Default is `TRUE`.

- boot_threshold:

  Optional numeric percentage in `[0, 100]`. Internal nodes with
  bootstrap support strictly below this threshold are collapsed into
  polytomies.

## Value

A list with two elements:

- `as_phylo`: The
  [`ape::phylo`](https://rdrr.io/pkg/ape/man/read.tree.html) dendrogram
  (with bootstrap percentage `node.label`s and collapsed edges if
  requested).

- `as_ggtree`: The rendered `ggtree`/`ggplot` object.

## Details

When `bootstrap > 1`, alignment columns are resampled with replacement
via [`ape::boot.phylo()`](https://rdrr.io/pkg/ape/man/boot.phylo.html).
Because
[`ape::boot.phylo()`](https://rdrr.io/pkg/ape/man/boot.phylo.html)
returns raw replicate counts, values are automatically converted to
percentages (`0` to `100`) before labeling internal nodes and comparing
against `boot_threshold`.

When `boot_threshold` is set, internal edges leading to nodes with
bootstrap support strictly below `boot_threshold` are collapsed to
length `0` in root-to-tip (`"cladewise"`) order, and each collapsed
edge's length is redistributed to its immediate child edges. This
preserves the ultrametric tip depth of the UPGMA dendrogram so the
distance scale axis remains exact for all tips and surviving nodes.

For reproducible bootstrap values, call
[`set.seed()`](https://rdrr.io/r/base/Random.html) prior to running
`topodend()`.

## References

Felsenstein, J. (1985). Confidence limits on phylogenies: an approach
using the bootstrap. *Evolution*, 39(4), 783–791.
[doi:10.1111/j.1558-5646.1985.tb00420.x](https://doi.org/10.1111/j.1558-5646.1985.tb00420.x)

Yu, G., Smith, D. K., Zhu, H., Guan, Y., & Lam, T. T.-Y. (2017). ggtree:
an R package for visualization and annotation of phylogenetic trees with
their covariates and other associated data. *Methods in Ecology and
Evolution*, 8(1), 28–36.
[doi:10.1111/2041-210X.12628](https://doi.org/10.1111/2041-210X.12628)

## Examples

``` r
fasta_path = system.file("extdata", "test.fasta", package = "topo")
dend = topodend(fasta_path, metric = "gaps")
dend$as_ggtree
```
