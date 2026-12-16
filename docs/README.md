# phyloSMC documentation

phyloSMC samples phylogenetic trees and evolutionary parameters with sequential Monte Carlo. Annealed inference introduces the sequence likelihood gradually. Online inference adds taxa in alignment order and reweights and rejuvenates the expanded trees. The command-line program accepts aligned DNA, and the C API also accepts other finite-state observations supported by Curupixa.

- [Mathematical tutorial](tutorial.md) derives the likelihood, priors, temperature adaptation, proposals, and online importance correction.
- [Implementation](algorithms.md) relates the calculations to the code, describes the state and workspaces, and explains reproducibility.
- [C API](api.md) covers object lifetimes, diagnostics, concurrency, and calls for annealed and online analyses.
- [Validation](validation.md) describes the analytic and numerical checks and their limitations.

## Run a small analysis

From the repository checkout, configure and build `phyloSMC`, then pass it the example alignment.

```sh
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release
cmake --build build/release --parallel
build/release/phyloSMC examples/tiny.fasta --particles 64 --moves 4 --seed 42
```

Standard output contains weighted particles and their Newick trees. The diagnostic stream reports the evidence estimate and other run summaries. For more CLI options and Curupixa build modes, see the [project README](https://github.com/leomrtns/phyloSMC#build).

## Serve this documentation

Run the following command from the checkout and open `http://localhost:8000/`. The Docsify renderer and equation styles load from jsDelivr. The source pages also work as Markdown on GitHub.

```sh
python3 -m http.server 8000 --directory docs
```

The same `docs/` directory can be the source of a GitHub Pages site. See the [licence review](licence-review.md) for software and dependency notices.
