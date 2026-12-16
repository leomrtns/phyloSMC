# Validation

Run the tests from a configured build. Test assertions remain enabled in Release builds, and sampling checks use seeded streams. The compiled C example runs under CTest alongside the numerical and CLI checks.

```sh
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release
cmake --build build/release --parallel
ctest --test-dir build/release --output-on-failure
```

## Independent numerical checks

| Check | What is compared |
| --- | --- |
| Annealed evidence for two tips | For a binary symmetric process, integrate the single actual edge of an unrooted tree or the two independent edges of a rooted tree. The distinct expected evidences detect accidental assignment of a prior to the zero-length storage edge. |
| Online evidence for three tips | Integrate the relevant prior distribution of the observed pair's path length after adding a missing third tip. This check depends on the split-length factor and the rooted or unrooted topology probabilities. |
| Prior preservation for missing observations | Compare sampled actual-edge means, unrooted quartet probabilities, fixed root splits, and inferred-parameter moments to their prior values after rejuvenation. |
| Curupixa calculations | Curupixa separately checks normalised GTR against HKY at matching exchangeabilities, detailed balance, and conditional tree-prior sampling and probabilities. |

Section 8 of the [mathematical tutorial](tutorial.md) derives the analytic two- and three-tip evidence values used by the independent tests.

## Integration checks

- CLI cases cover unrooted and rooted modes, online addition, joint DNA models, clocks, and POSIX multiprocessing.
- The serial and multiprocessing comparison uses complete populations, including weights, parameters, and clock ages and rates. Reproducibility is checked within the same build and platform.
- The diagnostic test runs independent analyses on two POSIX threads sharing immutable inputs and receiving events through separate handlers. It checks recursive reporting, an error forwarded from a forked worker, and successful reuse of the caller’s handler after failure.
- The POSIX diagnostics test checks that separate host threads can analyse the same immutable inputs with private handlers, that nested diagnostics do not recurse, and that a worker failure reaches the calling parent process and permits another analysis.
- The GitHub Actions build matrix covers the default fetch, local checkout, and installed Curupixa modes with both static and shared libraries. It also runs the installed CLI and compiles a separate consumer that uses the installed CMake package. [CI workflow](https://github.com/leomrtns/phyloSMC/blob/main/.github/workflows/cmake.yml)

## Interpreting the tests

The analytic examples check numerical identities on small, controlled targets. For inference on a real alignment, compare independent runs, weighted clade support and parameter summaries, the retained ESS, and sensitivity to the number of particles and rejuvenation moves. Benchmarks should use alignments and particle counts that reflect the intended workload and report the cost of process transport. Build logs and generated fixtures belong under `build/`.
