# Extract Dynamic Topological Cluster Assignments

Performs average-linkage (UPGMA) hierarchical clustering on alignment
topological distances and identifies discrete clusters via dynamic tree
cutting.

## Usage

``` r
topoclust(
  fasta_path = NULL,
  metric = c("gaps", "residues", "both"),
  dist_mat = NULL,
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

  Distance metric passed to
  [`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md)
  when `dist_mat` is `NULL`: one of `"gaps"` (default), `"residues"`, or
  `"both"`.

- dist_mat:

  Optional pre-calculated `dist` object from
  [`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md).

- deepSplit:

  Controls cluster splitting sensitivity in
  [`dynamicTreeCut::cutreeDynamic()`](https://rdrr.io/pkg/dynamicTreeCut/man/cutreeDynamic.html).
  Accepts an integer in `0:4` (higher values produce more, smaller
  clusters) or a logical. Default is `2`.

- minClusterSize:

  Minimum number of distinct sequence topologies required to form a
  cluster. Default is `2`.

## Value

A `data.frame` with three columns:

- `Original_Sequence`: Original sequence header from the input.

- `Assigned_Group`: Deduplicated topology group or singleton name.

- `Cluster`: Factor indicating cluster membership (`"Cluster 1"`,
  `"Cluster 2"`, ..., and `"Unassigned"` if present).

## Details

Rather than applying a single static height threshold, which performs
poorly when sequence clades diverge unevenly or have unbalanced sizes,
clusters are made from dendrogram branch shape using
[`dynamicTreeCut::cutreeDynamic()`](https://rdrr.io/pkg/dynamicTreeCut/man/cutreeDynamic.html)
with the hybrid method (`pamStage = TRUE`).

Sequences labeled `"Unassigned"` represent topologies that could not be
grouped into a cluster meeting `minClusterSize` distinct topologies;
this indicates an isolated structural pattern rather than a data error.

To obtain reproducible results if clustering ties occur, call
[`set.seed()`](https://rdrr.io/r/base/Random.html) prior to running
`topoclust()`.

## References

Langfelder, P., Zhang, B., & Horvath, S. (2008). Defining clusters from
a hierarchical cluster tree: the Dynamic Tree Cut package for R.
*Bioinformatics*, 24(5), 719–720.
[doi:10.1093/bioinformatics/btm563](https://doi.org/10.1093/bioinformatics/btm563)

## Examples

``` r
fasta_path = system.file("extdata", "test.fasta", package = "topo")
set.seed(12345)
clusters = topoclust(fasta_path, metric = "gaps")
head(clusters)
#>   Original_Sequence Assigned_Group    Cluster
#> 1           Seq_One        Group 1  Cluster 1
#> 2           Seq_Two        Group 1  Cluster 1
#> 3         Seq_Three      Seq_Three  Cluster 2
#> 4          Seq_Four       Seq_Four  Cluster 1
#> 5          Seq_Five       Seq_Five Unassigned
#> 6           Seq_Six        Seq_Six  Cluster 1
```
