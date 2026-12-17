# Hitori Blitz Exact Solver

[![make.fun · u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54](https://make.fun/badge/u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54.svg)](https://make.fun/bounty/u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54?utm_source=github&utm_medium=readme&utm_campaign=u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54)
[![rank](https://make.fun/badge/u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54/Past-Tang/algo-hitori-blitz/rank.svg)](https://make.fun/bounty/u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54)
[![reward](https://make.fun/badge/u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54/Past-Tang/algo-hitori-blitz/reward.svg)](https://make.fun/bounty/u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54)

Pure Python 3.13 exact solver for [Hitori Blitz: Fastest Exact Solver Wins](https://make.fun/bounty/u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54) on [make.fun](https://make.fun/?ref=e6t2yqk1&utm_source=github&utm_medium=readme&utm_campaign=u-kin-hitori-blitz-fastest-exact-solver-wins-fdf3fe54).

## Highlights

- **Single-file, standard library only** (`main.py`, preloaded `os` module only, raw binary fd I/O + `os._exit(0)`).
- **Direct byte-stride padded bitboard** (`S = C + 1`, entire `12×12` board fits in one 156-bit Python `int`) with C-speed `bytes.translate` + `int(..., 2)` digit-mask extraction, cached per-`(R, C)` geometry, and zero wrap-around bounds checks.
- **Wave 2-SAT propagation + MSB bit iteration**: orthogonal adjacency (`No-Adj`) and neighbor-white forcing execute in parallel across an entire shaded wave; unshaded peer forcing (`Unique`) uses MSB `bit_length()` clearing with zero negative big-int allocations.
- **Planar-dual Euler-Forest connectivity & bit-parallel `seen2` articulation points**: checks white-region connectivity in O(1) edge/component counting on the diagonal shaded wall graph `W(sh)` (`|E| == |V| - k`) and discovers all cut vertices across the board in 14 bitwise operations — eliminating both BFS flood-fills and Tarjan DFS.
- **Lazy shaded-first branching on multi-rival cells**: prioritizes undecided cells with `>= 2` active same-digit rivals, pruning lone-digit cells on the fly and deferring unshaded branches until backtrack.

## Usage

Reads the single `.in` puzzle file from `MAKEFUN_INPUT_DIR` (default `/input`) and writes `<id>.out` to `MAKEFUN_OUTPUT_DIR` (default `/output`):

```bash
python3.13 -P -s main.py
```

## Verification Summary

- **4/4** official dev examples (`100/100`, L1 byte-for-byte reproducible) via `makefun grade-local --driver process`.
- **601/601** total puzzles verified via the official checker (`30` dev, `489` across a 10-file hidden-mirror suite covering `5×5..12×12` square/rectangular/thin/hardened/unhardened boards, `52` edge/degenerate/adversarial `1×1..12×12` boards, and `30` ultra-hardened `10..12×10..12` boards), **519/519** unique ground-truth exact matches, **100%** 2-run byte-for-byte deterministic across all 16 files.
- End-to-end subprocess CPU (`python3.13 -P -s`, net of `null.py`): **31.25 ms** across the 10-file hidden-mirror suite (**20.3×** faster than the plain reference's `634.38 ms`, **7.3×** faster than one-pass Tarjan's `228.12 ms`); **1.32 ms** cold in-process solve time on all 4 dev files (`1.19 ms` on 23-puzzle `p1-practice.in`), **17.39 ms** across all 10 hidden-mirror files, and **1.53 ms** on 30 ultra-hardened `10..12×10..12` puzzles (**90×** faster than plain reference).

## License

MIT — see [LICENSE](LICENSE).
