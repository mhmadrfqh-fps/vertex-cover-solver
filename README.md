# Minimum Vertex Cover — Fast Exact Solver

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/mhmadrfqh-fps/vertex-cover-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/mhmadrfqh-fps/vertex-cover-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of graphs with N ≤ 40, written for the
[make.fun bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).
Pure Python 3 standard library, single file (`main.py`).

## How it runs

The program reads every `*.in` batch file from `MAKEFUN_INPUT_DIR`
(fallback `/input`) and writes one answer per graph, in input order, to the
same-named `.out` file in `MAKEFUN_OUTPUT_DIR` (fallback `/output`).
Input: `T`, then per graph `N M` followed by `M` undirected edges
(duplicates and reversed duplicates allowed). Output: the size of a minimum
vertex cover per graph.

Parsing is table-driven (`bytes -> int` dict lookup beats `int()` for the
small integers in this format, with an `int()` fallback), and adjacency is
stored as Python-int bitmasks, so duplicate edges are absorbed for free.

## Algorithm

Per graph, adjacency bitmasks are split into connected components while
2-colouring each component in the same BFS. Then, per component:

- **Bipartite** (forests included): König's theorem — min cover = max
  matching. A greedy matching runs first; augmenting paths (Kuhn) only
  handle the vertices it leaves unmatched.
- **Very sparse** (average degree < 2.5): maximum-independent-set
  branch-and-bound with degree-≤1 reductions and a greedy clique-cover
  upper bound, branching on a maximum-degree vertex.
- **Everything else**: maximum clique on the complement graph (=
  maximum independent set of the original, so
  `min cover = |V| - alpha`) by BBMC-style branch-and-bound with greedy
  colouring bounds. The search is seeded with a degree-ordered greedy
  independent set (skipped for dense graphs, where the first dive finds
  the tiny optimum anyway). When the average degree is moderate
  (3–10) and degrees are spread out, vertices are first relabelled by
  ascending degree, which measurably tightens the colouring bound on
  medium-density graphs. Leaf/isolated reductions run beforehand, and a
  self-loop forces its vertex into the cover.

Variants that were measured and rejected: MIS/VC branch-and-bound as the
main engine, local-search incumbents, DSATUR/max-degree colouring
(fewer nodes, much higher per-node cost), memoisation, and unconditional
degree relabelling (hurts regular and dense graphs).

## Verification & measurements

- All three kit examples (`ex1-brief`, `ex2-edges`, `p1-practice`) match
  the reference outputs exactly.
- 4,000 random small graphs (N ≤ 15, densities 0.05–0.95, including
  self-loops) checked against brute force: all exact.
- 291 generated N=40 graphs (random regular degree 3–13, G(n,p) for
  p = 0.05–0.95, bipartite, forests, planted independent set / planted
  cover, complete multipartite, circulant, grid, Petersen blow-up,
  Mycielski, triangular torus, near-bipartite, core–shell) cross-checked
  against an independent implementation: all agree, ~0.39 ms/graph
  average solve time on the dev VM (shared 1.5 vCPU).
- End-to-end on 10 generated hidden-style batches of 64 graphs each
  (mixed regular/dense/medium/sparse/bipartite/forest/planted/symmetric,
  with duplicate edges sprinkled in): **~66 ms CPU per batch** including
  interpreter startup and parsing; an all-random-regular batch took
  ~98 ms. The kit practice file (38 regular graphs) takes ~71 ms CPU
  end-to-end on the same VM.

## License

MIT — see [LICENSE](LICENSE).
