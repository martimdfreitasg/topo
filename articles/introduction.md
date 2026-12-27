# Evaluating Sequence Topology with topo

## Overview and Scientific Context

Traditional phylogenetic inference (e.g., Maximum Likelihood or Bayesian
Inference) relies on amino acid or nucleotide substitution models to
reconstruct evolutionary history. Under most standard models, alignment
gaps are treated as missing data or modeled crudely, which can mask
large-scale structural shifts such as domain deletions, splice variants,
or clade-specific insertion/deletion (indel) architectures. In practice,
these patterns are often assessed qualitatively by visually inspecting
alignments.

`topo` provides a **complementary** structural analysis layer rather
than a replacement for substitution-based phylogenetics. By encoding an
alignment as a binary matrix (`1` = gap, `0` = residue), it quantifies
how sequences cluster by their structural architecture:

- **`"gaps"` (asymmetric Jaccard distance on gaps):** Ignores shared
  residue positions (double-zeros) and measures dissimilarity strictly
  across shared indel patterns. This is the default metric and the focus
  of this tutorial.
- **`"residues"` (asymmetric Jaccard distance on residues):** Ignores
  shared gap blocks and measures dissimilarity across occupied
  positions, which is useful for sparse alignments with lineage-specific
  insertions or partial sequences.
- **`"both"` (normalized Hamming distance):** Treats gap and residue
  matches symmetrically across all alignment columns.

``` r

library(topo)
```

## 1. Calculating Topological Distances

The pipeline begins with
[`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md),
which reads a FASTA alignment (or an
[`ape::AAbin`](https://rdrr.io/pkg/ape/man/AAbin.html) /
[`ape::DNAbin`](https://rdrr.io/pkg/ape/man/DNAbin.html) object),
converts it into a binary matrix, deduplicates sequences sharing the
same topology into representative groups (`"Group 1"`, `"Group 2"`,
etc.), and computes the pairwise distance matrix.

``` r

# Locate the synthetic FASTA alignment bundled with the package
fasta_path <- system.file("extdata", "test.fasta", package = "topo")

# Calculate Jaccard distance based purely on gap topology
gap_matrix <- topodist(fasta_path, metric = "gaps")
```

## 2. Dynamic Structural Clustering

With topological distances computed,
[`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md)
builds an average-linkage (UPGMA) dendrogram and detects clusters via
the hybrid Dynamic Tree Cut algorithm (Langfelder, Zhang, & Horvath,
2008). Unlike static height cutoffs—which often split compact clades or
merge divergent ones in unbalanced datasets—dynamic tree cutting adapts
to local branch structure.

You can tune cluster granularity using `deepSplit` (`0` to `4`, where
higher values yield more, smaller clusters) and `minClusterSize` (the
minimum number of distinct topologies required to form a cluster).
Topologies labeled `"Unassigned"` correspond to the ones that did not
group with at least `minClusterSize` distinct topologies.

``` r

# Set a seed for reproducible tie handling, then extract cluster mappings
set.seed(12345)
clusters <- topoclust(
  fasta_path,
  metric = "gaps",
  deepSplit = 2,
  minClusterSize = 2
)

# View the first few sequence assignments
head(clusters)
#>   Original_Sequence Assigned_Group    Cluster
#> 1           Seq_One        Group 1  Cluster 1
#> 2           Seq_Two        Group 1  Cluster 1
#> 3         Seq_Three      Seq_Three  Cluster 2
#> 4          Seq_Four       Seq_Four  Cluster 1
#> 5          Seq_Five       Seq_Five Unassigned
#> 6           Seq_Six        Seq_Six  Cluster 1
```

## 3. Visualization: Polytomies and Domain Highlighting

The wrapper
[`topoplot()`](https://martimdfreitasg.github.io/topo/reference/topoplot.md)
integrates the distance dendrogram, cluster ribbon, and binary alignment
matrix (a *de facto* multiple sequence alignment) into a single `ggtree`
figure.

### Percentage Bootstrapping and Ultrametric Polytomies

Setting `bootstrap > 1` resamples alignment columns with replacement via
[`ape::boot.phylo()`](https://rdrr.io/pkg/ape/man/boot.phylo.html) and
converts raw replicate counts into support percentages (`0`–`100%`).
When `boot_threshold` is supplied, internal branches with support
strictly below that percentage are collapsed to length `0`, and their
lengths are redistributed to immediate child edges. This eliminates
misleading low-confidence dichotomies while preserving exact root-to-tip
depths so the UPGMA distance scale remains valid across all tips and
surviving nodes.

### Highlighting Functional Domains

Passing a list of column index vectors to `highlight_regions` (with
optional `highlight_colors`) overlays user-chosen regions, such as
signal peptides, transmembrane helices or conserved active sites
directly onto the alignment matrix.

``` r

# Set a seed for reproducible bootstrap support values
set.seed(12345)

p <- topoplot(
  fasta_path = fasta_path,
  metric = "gaps",
  bootstrap = 100,
  boot_threshold = 70,
  highlight_regions = list(1:100, 150:180),
  highlight_colors = c("#cd5cd8", "#42b9f5")
)

p
```

![](introduction_files/figure-html/plot-1.png)

### Interpreting the Plot

- **Dendrogram (Left):** Branch heights correspond to the chosen
  topological distance metric. Multi-furcating nodes indicate collapsed
  branches whose bootstrap support fell below `boot_threshold`.
- **Clusters (Middle):** Assigned clusters from
  [`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md).
  Any `"Unassigned"` topologies are rendered in neutral gray
  (`#BDBDBD`).
- **Alignment (Right):** White blocks represent gaps (indels) and dark
  gray blocks represent residue positions. Colored residues within
  `highlight_regions` correspond to the highlighted residues chosen by
  the user, indicating which sequences retain or lose specific
  functional domains.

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
