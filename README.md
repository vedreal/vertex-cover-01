# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/vedreal/vertex-cover-01/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/vedreal/vertex-cover-01/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only).

The program reads the batch from the only file in `MAKEFUN_INPUT_DIR`
(falling back to `/input`) and writes one integer per graph, in input
order, to the matching `.out` file in `MAKEFUN_OUTPUT_DIR`
(falling back to `/output`).

## Method

Adjacency is stored as integer bitmasks. Each graph is split into
connected components, and each component is solved exactly by the
cheapest applicable method:

- Bipartite components (which include all trees and forests) are solved
  in polynomial time by Koenig's theorem: the answer is the size of a
  maximum matching, found by a greedy pass plus augmenting paths.
- Most other components use the complement formulation: a minimum
  cover is the complement of a maximum independent set, which is a
  maximum clique in the complement graph.  That clique is found by a
  bitset branch-and-bound (BBMC) whose bound is a greedy colouring of
  the candidate set, colour classes being cliques of the original
  graph.  When degrees vary enough, vertices are first relabelled in
  increasing degree order so the colouring picks low-degree vertices
  first, which prunes far more on irregular graphs.
- Very sparse components use maximum-independent-set branch-and-bound
  instead, with isolated-vertex and leaf reductions in batches, a
  greedy clique-cover upper bound, and branching on a highest-degree
  vertex.

Duplicate and reversed duplicate edges collapse naturally in the
bitmask adjacency. Input is parsed in one pass over the file bytes and
the answers are written in a single write.
