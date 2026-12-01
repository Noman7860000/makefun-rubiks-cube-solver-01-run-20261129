# Rubik's Cube Solver

![competition](https://make.fun/badge/rubiks-cube-solver-01-run-20261129.svg)
![rank](https://make.fun/badge/rubiks-cube-solver-01-run-20261129/Noman7860000/makefun-rubiks-cube-solver-01-run-20261129/rank.svg)
![reward](https://make.fun/badge/rubiks-cube-solver-01-run-20261129/Noman7860000/makefun-rubiks-cube-solver-01-run-20261129/reward.svg)

A Rubik's Cube solver written for the make.fun bounty
[Build the best Rubik's Cube solver, 29 November 2026](https://make.fun/bounty/rubiks-cube-solver-01-run-20261129).

It is an original implementation of Herbert Kociemba's two-phase algorithm,
written from the algorithm's published description. Given a scrambled cube
it returns a short move sequence (half-turn metric) that solves it.

## How it works

**Cube model.** A cube is kept as cubies: corner permutation and orientation
(8 corners) and edge permutation and orientation (12 edges). A move is one of
the 18 face turns (quarter, half and counter-quarter turns of U, R, F, D, L,
B). The input is a 54-letter facelet string in Kociemba order (faces
U, R, F, D, L, B).

**Two-phase search.** Phase 1 drives the cube into the subgroup H — all
corners and edges oriented, the four middle-slice edges in the slice — using
the coordinates corner twist (3^7 = 2187), edge flip (2^11 = 2048) and
slice-edge positions (C(12,4) = 495). Phase 2 finishes the cube inside H,
where only ten moves are possible, using corner permutation (8! = 40320),
U/D-edge permutation (8! = 40320) and slice-edge permutation (4! = 24).
Both phases are searched with IDA* against pruning tables (pattern
databases) that give exact distances in pairs of coordinates. All tables
are generated at runtime by breadth-first search from the solved state, so
the repository ships no precomputed tables and stays small.

**Finding short solutions.** A plain two-phase search returns the first
solution of at most 22 moves, which is not short enough. This solver
therefore searches for the *shortest* solution it can find within a fixed
node budget:

- It solves the cube from all 24 whole-cube orientations (ordered
  round-robin over the three U/D axes, since one axis is clearly best for
  any given cube) and keeps the shortest result.
- It also tries short premoves: solve the cube with one move applied, and
  prepend that move to the answer.
- Within each attempt, phase 1 is searched by iterative deepening and
  phase 2 is run for every phase-1 solution that can still improve the
  best total found, so the attempt returns the shortest two-phase
  solution it can reach in its budget.

**Determinism.** Every budget is a node count, never a wall-clock time, so
two runs on the same input write identical bytes.

**Safety.** Every candidate solution is replayed on the cube model before
it is emitted; a solution that does not solve the cube is never written.

## Running it

```sh
mkdir -p out
MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts
```

`main.ts` reads every `<id>/cube.txt` under the input directory and writes
`<id>/solution.txt` (a whitespace-separated move string, e.g.
`R U2 F' D L B2 ...`) under the output directory, creating the
per-instance directories. It also runs with the default mounts
(`/input`, `/output`) in the harness container. Node 22+ is required.

## Files

- `main.ts` — entry point: I/O only.
- `solver.mjs` — the solver: cubie model, coordinates, tables, search,
  orientations and premoves.
- `README.md` — this file.
- `LICENSE` — MIT.

## Performance

On the bounty practice set (ten cubes scrambled in 16–18 moves) the solver
scores **706,888** (mean 706.9 points per cube; lengths 16, 19, 16, 20, 17,
20, 20, 19, 20, 20) and finishes the ten cubes in about 39 seconds
including table generation, inside the 60-second limit on one CPU. On ten
fresh random 16–18-move scrambles it scores 770,191 (mean 17.9 moves), so
the result is not tuned to the practice cubes. Table generation takes about
1.2 seconds; the rest is search.

## License

MIT — see `LICENSE`.
