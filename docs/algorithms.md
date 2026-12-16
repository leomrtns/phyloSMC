# Implementation

The [mathematical tutorial](tutorial.md) defines the probability measures, normalising constants, and proposal corrections. This page follows those calculations through the C implementation.

## State and scratch storage

One `psmc_result` stores the observations and population summary. Each particle owns a tree, parameter values, its log prior and likelihood, and age and rate arrays in a clock analysis. A separate weight vector records the population's normalised importance weights. The ancestor ID at each index follows the particle through resampling. Use this vector to trace which original particles still have descendants.

Each `psmc_evaluation` owns a Curupixa likelihood workspace, a tree-traversal workspace, a substitution-length buffer, and any root-side assignments needed during the call. `psmc_private_prepare()` validates the data and model, resolves the rooting mode, and allocates that scratch. `psmc_private_clear()` releases it even when preparation or computation fails partway through. The result retains the observations and copies the fixed root split for later online calls. The C API caller remains responsible for keeping the borrowed substitution model alive.

## Prior draw and likelihood

`psmc_private_draw_prior()` first samples the active scalar and simplex parameters. Curupixa draws the tree from its conditional or unconditional prior. A non-clock draw then samples one exponential length per actual edge, with the unrooted storage edge set to zero. A clock draw samples ordered ages and rates under the selected tree and clock priors.

`psmc_private_evaluate()` fills the length buffer and recomputes every prior factor for the current state. In a clock analysis, the buffer contains the rates times the branch durations. The borrowed fixed model is used directly. Joint DNA inference constructs the particle's F81, HKY, or GTR model from its parameters before evaluating Curupixa's pruning likelihood. Within a call, evaluations reuse the scratch while keeping each particle's state independent.

## Annealed update and rejuvenation

`psmc_anneal()` starts at the prior. It reads the log likelihoods in particle order, calls Curupixa to choose the next power using conditional ESS, and normalises the incremented log weights. It records the log normaliser before applying systematic resampling or Metropolis–Hastings moves. A successful call returns a population at power one. If the stage limit is reached sooner, it returns `CRPX_ERROR_CONVERGENCE`.

`psmc_private_rejuvenate_one()` draws a fresh prior sample for an independence move and makes a copy of the current particle for a local proposal. Either way, rejection retains the previous state. Local proposals include nearest-neighbour interchanges and changes in branch lengths, rates, ages, or inferred parameters as available. The acceptance log ratio uses the tempered likelihood, the full prior, and the reverse-to-forward proposal density. Root restrictions and age ordering determine which tree changes are valid. See section 6 of the [mathematical tutorial](tutorial.md) for the acceptance formula.

## Online update

`psmc_private_validate_online()` checks that the new observation object appends one taxon, preserving the preceding taxon names, state alphabet, and all tip likelihood values at each original site. It resolves each observation through its own site-to-pattern map, so the two alignments can compact repeated patterns differently. The caller supplies the extended root split for fixed-root analyses.

`psmc_online_split()` chooses an eligible attachment position and proposes new lengths under the current particle's branch prior. It subtracts the log proposal density, including the change of coordinates for a split edge, from the difference in log likelihoods and log priors. Normalisation yields the predictive evidence increment, and any resampling and rejuvenation occur at the full posterior. Node IDs refer to the current tree representation and may change after an update.

## Process dispatch and diagnostics

`psmc_private_execute()` assigns a Curupixa random substream to each particle index before dispatch. With one worker it runs in the calling process. With multiple POSIX workers it forks from the single-threaded caller, evaluates particles with process-private scratch, and returns results over pipes. Both paths use the same Newick representation normalisation. Clock coordinates follow preorder during transport so that each value maps to the corresponding node after parsing.

Curupixa's thread-local handler reports recoverable statuses. Public entry points also report their final status, including success. When a child reports a diagnostic, the parent reads it alongside the returned particle data and dispatches it to the invoking thread's handler. See the [C API guide](api.md) for callback and concurrency contracts.

## Source map

| Responsibility | Source |
| --- | --- |
| Public options, particle types, and library entry points | `include/phylosmc.h` |
| Annealing, online importance weights, and evidence updates | `src/phylosmc.c` |
| Per-call workspaces, particle priors, and likelihood evaluation | `src/particle.c` |
| Hyperprior evaluation and parameter proposals | `src/parameters.c` |
| Tree proposals, rejuvenation, and resampling | `src/moves.c` |
| Observation prefixes and online data validation | `src/observations.c` |
| Root assignments from an outgroup tree or midpoint-rooted neighbour joining | `src/rooting.c` |
| Process dispatch, independent random streams, and transport | `src/workers.c` |
| FASTA input, options, diagnostics, and TSV output | `src/main.c` |
