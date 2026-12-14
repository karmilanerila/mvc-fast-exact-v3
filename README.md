# Minimum Vertex Cover — Fast Exact

![bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/karmilanerila/mvc-fast-exact-v3/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/karmilanerila/mvc-fast-exact-v3/reward.svg)

Exact minimum vertex cover sizes for batches of graphs with up to 40
vertices, written for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

## Approach

The minimum cover size is `n - alpha`, where `alpha` is the maximum
independent set size. Each graph is split into connected components,
and a two-colouring is attempted during the same frontier expansion
that extracts each component:

- Bipartite components are solved exactly by Koenig's theorem: the
  cover size equals a maximum matching, found with Hopcroft-Karp
  seeded by a greedy matching.
- Other components use a bitset maximum-clique search on the
  complement graph (independent sets become cliques), pruned by a
  greedy colouring bound in the style of Tomita's MCQ, with colour
  classes kept as bitmasks.

Vertices are relabelled before solving — by increasing degree on
irregular graphs, by greedy colour classes on near-regular ones —
so the colouring bound meets the strongest vertices first. Duplicate
edges and isolated vertices are handled naturally by the bitmask
adjacency. Python standard library only, deterministic output, and
every answer is exact — no heuristic ever decides a result, the
greedy steps only seed bounds that the exact search then proves.

## Run

The program reads the batch file from `MAKEFUN_INPUT_DIR` (falling
back to `/input`) and writes answers to `MAKEFUN_OUTPUT_DIR`
(falling back to `/output`), one integer per graph.

## License

MIT. See [LICENSE](LICENSE).

---
Built for [make.fun](https://make.fun/?ref=h379tqrk) — bounty:
https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?ref=h379tqrk
