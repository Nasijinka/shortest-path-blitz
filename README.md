# Shortest Path Blitz

[![make.fun](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![rank](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/Nasijinka/shortest-path-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![reward](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/Nasijinka/shortest-path-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)

Entry for the [Shortest Path Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6) competition on make.fun.

`main.py` (Python 3.13, standard library only) reads the single case
from the input directory (`MAKEFUN_INPUT_DIR`, else `/input`) and
writes exact shortest-path answers to the output directory
(`MAKEFUN_OUTPUT_DIR`, else `/output`). The graph is directed with
non-negative integer weights up to 10^12; unreachable targets answer
-1. It runs one Dijkstra search per distinct query source, stopping
once that source's targets are settled, groups repeated query pairs,
packs heap entries into single integers, and switches to bidirectional
Dijkstra when only a handful of distinct pairs is asked on a large
graph.
