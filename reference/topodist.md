# Calculate Alignment Topological Distances

Computes pairwise topological distances between sequences in a multiple
sequence alignment based on binary gap/residue patterns.

## Usage

``` r
topodist(
  fasta_path = NULL,
  topomatrix = NULL,
  metric = c("gaps", "residues", "both")
)
```

## Arguments

- fasta_path:

  Path to a FASTA alignment file, or an
  [`ape::AAbin`](https://rdrr.io/pkg/ape/man/AAbin.html) /
  [`ape::DNAbin`](https://rdrr.io/pkg/ape/man/DNAbin.html) object.
  Optional if `topomatrix` is provided.

- topomatrix:

  Optional numeric binary matrix (`0` = residue, `1` = gap) used
  directly instead of reading `fasta_path` (primarily for internal
  bootstrapping or pre-processed matrices).

- metric:

  Character string specifying the topological distance metric: one of
  `"gaps"` (default), `"residues"`, or `"both"`.

## Value

A [`stats::dist`](https://rdrr.io/r/stats/dist.html) object of pairwise
topological distances among unique sequence topologies, with the
following attributes attached:

- `matrix`: Deduplicated binary matrix (`0` = residue, `1` = gap).

- `metric`: Distance metric used.

- `assigned_groups`: Character vector mapping each input sequence to its
  representative tip/group label.

- `original_names`: Character vector of original sequence headers.

## Details

Each aligned sequence is encoded as a binary vector where gaps (`"-"`)
are represented as `1` and residue positions as `0`. Sequences sharing
the same pattern are collapsed into a single representative topology
before distance computation to avoid redundant calculations and
zero-length clusters; the mapping between original headers and
representative groups is stored in attributes of the returned object.

Three complementary distance metrics are supported:

- `"gaps"`: Asymmetric Jaccard distance computed on gap positions
  (`stats::dist(x, method = "binary")`). Shared residue positions
  (double-zeros) are ignored, focusing on shared insertion/deletion
  (indels).

- `"residues"`: Asymmetric Jaccard distance computed on residue
  positions (`stats::dist(1 - x, method = "binary")`). Shared gap blocks
  are ignored, which is suited to sparse alignments containing
  lineage-specific insertions or partial sequences.

- `"both"`: Normalized Hamming distance
  (`stats::dist(x, method = "manhattan") / ncol(x)`), weighting shared
  gaps and residues across all alignment columns.

## References

Paradis, E., & Schliep, K. (2019). ape 5.0: an environment for modern
phylogenetics and evolutionary analyses in R. *Bioinformatics*, 35(3),
526–528.
[doi:10.1093/bioinformatics/bty633](https://doi.org/10.1093/bioinformatics/bty633)

## Examples

``` r
fasta_path = system.file("extdata", "test.fasta", package = "topo")
gap_dist = topodist(fasta_path, metric = "gaps")
gap_dist
#>             Group 1 Seq_Three  Seq_Four  Seq_Five   Seq_Six
#> Seq_Three 0.7261905                                        
#> Seq_Four  0.4523810 0.7766990                              
#> Seq_Five  0.7472527 0.8486842 0.7909091                    
#> Seq_Six   0.5952381 0.7878788 0.7213115 0.8454545          
#> Seq_Seven 0.8819876 0.5031056 0.7865854 0.9122807 0.8012422
```
