# bisai-008

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/whgaxz/bisai-008/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/whgaxz/bisai-008/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

An exact minimum vertex cover solver in pure Python (standard library only), built for the make.fun "Minimum Vertex Cover: Fast Exact Graph Kernel" bounty. Each graph is split into connected components; bipartite components are solved exactly by König's theorem from a maximum matching, and the rest go through a bitmask branch-and-bound with kernelisation (isolated vertices, leaf forcing, degree-2 triangles), greedy matching and clique-cover lower bounds, heuristic upper bounds with local search, and branching on a highest-degree vertex (take it, or take all of its neighbours).

## Run it

```sh
python3 main.py
```

Reads each batch in `/input/<id>.in` and writes the exact minimum vertex cover sizes to `/output/<id>.out`, one integer per line.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
