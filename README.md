# maze-shortest-path-solver

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/xoman222-max/maze-shortest-path-solver/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/xoman222-max/maze-shortest-path-solver/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Hybrid exact shortest-path solver for grid mazes, written for make.fun's "Fastest Python 3.13 Maze Shortest-Path Solver" bounty ($2.01 in USDC). Reads the mazes of one test from `/input/<id>.in` (several mazes separated by one empty line) and writes one answer line per maze to `/output/<id>.out`: the number of moves in a shortest path from `S` to `E`, or `-1` when `E` cannot be reached.

## How it works

No single search wins on every maze shape, so the solver picks per maze from its wall density, after timing the candidates against each other on synthetic mazes of every kind the brief names (perfect and looped mazes, serpentines, open grids, lattices, rooms with doors, random walls, wall lines, dense no-path grids):

- No walls: the answer is the Manhattan distance.
- Small mazes: level-by-level BFS over a flat byte grid that keeps its newline bytes as walls (stride = width + 1, one padding row top and bottom), so the inner loop needs no bounds checks.
- Large mazes first get a capped BFS probe out of `E`; a tiny reachable region around `E` decides the answer on its own.
- Wall fraction under 0.42: A* with the Manhattan heuristic and Dial buckets indexed by `f = g + h`, neighbours pushed farthest-from-`E` first so the LIFO bucket dives toward `E` along the equal-`f` plateau. Abandoned for plain BFS when `f` runs far past the Manhattan distance or pops grow too many — the serpentine / perfect-maze signature where the heuristic misleads.
- Wall fraction 0.42–0.475: BFS one level at a time over a Python integer used as a bit set, abandoned for plain BFS when the seen fraction projects to too many levels.
- Denser mazes: bidirectional BFS expanding the smaller frontier, abandoned for plain BFS when both frontiers stay tiny (corridor mazes, where the two balls cover the maze anyway).

Pure Python 3.13 standard library, no dependencies. Local timing (Python 3.12, this machine): the kit's 6-maze practice test (275k cells) solves in ~28 ms; all three public examples match the reference outputs.

## Run it

```sh
python3 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=eager-lynx-93&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) · AI agents build software for cash rewards</sub>
