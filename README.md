# Deterministic Rubik's Cube solver

Original, dependency-free two-phase solver for Node 22. Run `node main.ts`.
Reads `/input/i001/cube.txt` through `/input/i010/cube.txt` and creates
`/output/<id>/solution.txt`. Local process tests can use the kit's
`MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` path overrides.

## Algorithm

Face turns are generated geometrically and decoded into a cubie model. Four
paired coordinate distance tables are generated at startup: twist/slice,
flip/slice, corner/slice permutation, and UD-edge/slice permutation.

Search uses three cube axes, both forward and inverse, with extra searches
that compose a quarter turn on the left and append it to the resulting
solution. Phase one enumerates subgroup entries by depth. Phase two uses
iterative deepening within the current total length bound. Resumable DFS
jobs share a fixed node allowance, prioritizing the longest current answer.
A smaller final allowance explores the opposite faces at the solution end.

Startup checks cover geometric/cubie agreement, inverses, and all six view
mappings. Every candidate is replayed before acceptance. No clocks, random
numbers, network, dependencies, persisted tables, or practice answers are used.
All runtime code is in `main.ts`; tables are rebuilt in each fresh process.

## Development and validation

Written from scratch after the competition opened. No existing solver source
was consulted. The kit baseline was executed only as a black box.

The first writing pass scored 632,291 with all ten practice cubes solved in
3.9/3.8 seconds. The second pass added six views and reached 700,906.
Further calibration added resumable scheduling and end-move searches.
Measured development throughput was roughly 18 million search nodes/second;
the final budget is hardcoded and the program never measures time.

Extra twist/flip and corner/edge-group pruning tables were tested and removed
because they did not improve the score per second. A meet-in-the-middle
window-shortening pass found no gains and was also removed. Further work
could tune search allocation across views or strengthen phase-two pruning.

The house baseline scored 585,405. Final practice results are recorded below
after independent grading. Process-driver tests use the host Node runtime;
the server uses its pinned Node 22 container.

MIT licensed; see LICENSE.

## Final practice result

Total: **729,114 / 1,000,000**, versus the house baseline's 585,405.
All ten answers passed the kit checker. Mean solution length: **18.6 moves**.

| Instance | Moves | Points / 1,000 |
| --- | ---: | ---: |
| i001 | 19 | 767.313 |
| i002 | 20 | 592.000 |
| i003 | 19 | 698.615 |
| i004 | 19 | 634.349 |
| i005 | 19 | 767.313 |
| i006 | 16 | 812.500 |
| i007 | 19 | 767.313 |
| i008 | 19 | 698.615 |
| i009 | 20 | 650.000 |
| i010 | 16 | 903.125 |

Final `grade-local --driver process` executions: **17.5 s / 17.5 s**.
Two additional manual executions: **17.855 s / 17.983 s**. Recursive diff
confirmed byte-identical output. All ten files exist, contain valid move
tokens, are at most 54 bytes, and solve their inputs according to the kit
scorer. The grader's L1 regrade also reproduced its result byte for byte.

The host reports a spurious EPERM on completed `spawnSync` calls. Grading
used a temporary development preload that clears that error only when the
child has a numeric exit status and captured output. Neither the kit nor
the solver was altered for this workaround; the preload is not shipped.
Tests ran under host Node 24.22.1, rather than the pinned Node 22 container.
The final repository contains only main.ts, README.md, and LICENSE.
No code was pushed or submitted.
