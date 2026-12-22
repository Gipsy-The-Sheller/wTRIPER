# wTRIPER

Rooted species-tree inference from rooted-triplet (three-taxon) site-pattern concordance.
Draft implementation; work in progress.

## Layout

- `src/wtriper/data.hpp` — `SharedConstDataT` / `Element` chunked site-count data and `readAlignment` (FASTA / Phylip / file list)
- `src/wtriper/score.hpp` — `TripletColor` (rooted three-leaf stepwise score; satisfies ASTER2's `STEPWISE_COLORABLE` and plugs into `StepwiseColorPlacement`)
- `src/wtriper/support.hpp` — one-pass postorder DP for rooted-triplet concordance / discordance / support
- `src/wtriper/weights.hpp` — vertical (site/rate) and horizontal (triplet) weighting functions
- `src/wtriper/triplets.hpp` — pre-counted rooted triplets + triplet-multiplier injection (`treeScoreFromPrecounted`)
- `src/wtriper/root_move.hpp` — `UnrootedView` + `BigPulleyMove` (geometric-decay root-reset operator)
- `src/main.cpp` — minimal smoke-test driver
- `third_party/aster2/` — headers copied from ASTER2 (AnnotatedBinaryTree, AlignmentParser, stepwise colorable placement, thread pool)
- `bench/bench_wtriper.cpp` — minimal wTRIPER benchmark driver (random-order placement starts + root-position refinement)
- `bench/run_bench.py` — SimPhy + AliSim(HKY) simulation and wTRIPER vs CASTER-site benchmark harness
- `tests/tiny.fa` — tiny smoke-test alignment

## Build

```sh
g++ -std=c++20 -O2 -static -pthread -I third_party/aster2 -I src src/main.cpp -o bin/wtriper
```

(`-static` is needed on Windows/MinGW to avoid mixing the compiler's libstdc++ with Git's DLL.)

## Benchmark driver

```sh
g++ -std=c++20 -Ofast -march=native -static -pthread -I third_party/aster2 -I src \
    bench/bench_wtriper.cpp -o bench/bench_wtriper
```

## License

GNU Affero General Public License v3.0 (AGPL-3.0) — see `LICENSE`.
This project reuses code from ASTER2 (https://github.com/chaoszhang/aster2), which is licensed under AGPL-3.0.
