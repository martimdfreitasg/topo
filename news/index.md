# Changelog

## topo 0.1.0

CRAN release: 2026-12-26

- Initial submission.

- [`topodist()`](https://martimdfreitasg.github.io/topo/reference/topodist.md)
  converts a protein alignment into a binary gap/residue matrix and
  computes Jaccard (`"gaps"`, `"residues"`) or normalised Hamming
  (`"both"`) distances. Identical topologies are collapsed into groups.

- [`topoclust()`](https://martimdfreitasg.github.io/topo/reference/topoclust.md)
  clusters sequences with average-linkage (UPGMA) hierarchical
  clustering and dynamic tree cutting.

- [`topodend()`](https://martimdfreitasg.github.io/topo/reference/topodend.md)
  draws the distance dendrogram with a pairwise-distance scale. Optional
  bootstrap support is reported as percentages (0-100), and nodes below
  `boot_threshold` are collapsed into polytomies while keeping all tips
  at the same depth.

- [`topomap()`](https://martimdfreitasg.github.io/topo/reference/topomap.md)
  and
  [`topoplot()`](https://martimdfreitasg.github.io/topo/reference/topoplot.md)
  draw the alignment matrix with a cluster ribbon and optional
  highlighted regions;
  [`topoplot()`](https://martimdfreitasg.github.io/topo/reference/topoplot.md)
  combines it with the dendrogram.

- Alignments are read with
  [`ape::read.FASTA()`](https://rdrr.io/pkg/ape/man/read.dna.html);
  `ape` `AAbin` and `DNAbin` objects are accepted.
