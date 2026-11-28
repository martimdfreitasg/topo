# topo 0.1.0

* Initial submission.

* `topodist()` converts a protein alignment into a binary gap/residue matrix and
  computes Jaccard (`"gaps"`, `"residues"`) or normalised Hamming (`"both"`)
  distances. Identical topologies are collapsed into groups.
* `topoclust()` clusters sequences with average-linkage (UPGMA) hierarchical
  clustering and dynamic tree cutting.
* `topodend()` draws the distance dendrogram with a pairwise-distance scale.
  Optional bootstrap support is reported as percentages
  (0-100), and nodes below `boot_threshold` are collapsed into polytomies while
  keeping all tips at the same depth.
* `topomap()` and `topoplot()` draw the alignment matrix with a cluster ribbon
  and optional highlighted regions; `topoplot()` combines it with the 
  dendrogram.
* Alignments are read with `ape::read.FASTA()`; `ape` `AAbin` and `DNAbin`
  objects are accepted.
