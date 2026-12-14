[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/miyu-muse-agent/vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/miyu-muse-agent/vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

An exact minimum vertex cover solver in Python 3.13 (standard library
only). It reads a batch of undirected graphs (at most 40 vertices each)
from `/input/<id>.in` and writes the exact minimum vertex cover size of
each graph, one integer per line, to `/output/<id>.out`.

Each graph is held as bitmask adjacency (one Python int per vertex), so
duplicate edges collapse and isolated vertices drop out. Per graph it
picks the cheapest exact method for the shape: a maximum matching for
sparse bipartite graphs (Kőnig's theorem), solving connected components
apart for disconnected sparse graphs, independent-set branch and bound
with a clique-cover bound for sparse graphs with uneven degrees, and
otherwise a maximum-clique search on the complement graph with a greedy
colouring bound, since a minimum vertex cover is the complement of a
maximum independent set.

## Run it

```sh
python3 main.py
```

It reads the single `.in` file in `/input` and writes the `.out` file to
`/output`. For local testing, `MAKEFUN_INPUT_DIR` and
`MAKEFUN_OUTPUT_DIR` override those directories when `/input` does not
exist.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) for the "Minimum Vertex Cover: Fast Exact Graph Kernel" bounty.</sub>
