# C API

## Link from another C program

The C API consists of the types and functions in `phylosmc.h`. Both static and shared builds provide the same API. Build and install a shared library with `-DBUILD_SHARED_LIBS=ON`. A downstream CMake project can discover either build from the install prefix with `-DCMAKE_PREFIX_PATH=/path/to/prefix` and link the exported target.

```cmake
find_package(phyloSMC CONFIG REQUIRED)
add_executable(my_analysis main.c)
target_link_libraries(my_analysis PRIVATE phyloSMC::phylosmc)
```

The target supplies the include path for `#include <phylosmc.h>` and links the required Curupixa components. For source embedding, use `add_subdirectory()` in place of `find_package()` and link the same target.

Functions and public type names use lowercase `psmc_`, such as `psmc_anneal()` and `psmc_options`. Enum constants and public macros use uppercase `PSMC_`. Struct members use lowercase names without the library prefix because they are accessed through their struct. The API exposes functions and types. It has no public global variables. The shared library exports the phyloSMC functions marked `PSMC_API` in the public header. [Public header](https://github.com/leomrtns/phyloSMC/blob/main/include/phylosmc.h) · [Complete example](https://github.com/leomrtns/phyloSMC/blob/main/examples/api.c)

## Run an analysis

1. Create Curupixa character data and a substitution model with the same alphabet size. Use at least two taxa with unique names.
2. Initialise `psmc_options` with `psmc_options_init()`. The default non-clock analysis uses an unrooted topology, fixed exponential branch rate 10, and the supplied fixed substitution model. Set `substitution` to F81, HKY, or GTR for joint DNA parameters. Set the applicable `infer` flags to sample the scalar hyperparameters described in the [mathematical tutorial](tutorial.md).
3. Supply a uniform callback returning values in `[0, 1)` and a pointer to its state. A caller-owned `crpx_rng_stream` provides a reproducible Curupixa generator. Check the status from `psmc_anneal()` before reading the result.
4. Read the particle weights and trees and release the result with `psmc_result_free()`. The result retains an observation reference and borrows the model. Keep that model alive and immutable until every result that refers to it is released.

| Operation | Contract |
| --- | --- |
| `psmc_anneal()` | Draws particles from the prior and introduces the likelihood by adaptive temperature updates. Success returns a population at full posterior temperature. |
| `psmc_data_prefix()` | Returns a new character-data object containing the first requested taxa with the same sites and observations. Unit site weights are required. Free the result with `crpx_character_data_free()`. |
| `psmc_online()` | Appends one taxon to a completed non-clock population under unrooted or movable-root inference. Sites, unit site weights, model, preceding names, and all preceding observations remain the same. |
| `psmc_online_split()` | Also accepts the fixed-root case, with a side assignment per taxon. The assignments for the old taxa must match the preceding result. |
| `psmc_root_split()` | Writes the two sides of a supplied binary root into a caller-allocated array of one Boolean per observation taxon. The tree and observation names must match exactly; logically unrooted trees return `CRPX_ERROR_UNSUPPORTED`. |
| `psmc_estimate_root_split()` | Writes a split using pairwise mismatch proportions, neighbour joining and midpoint rooting. Every pair needs jointly observed unambiguous sites. |
| `psmc_substitution_tree()` | Returns a cloned tree with lengths in substitutions per site. In clock analyses the stored particle tree instead has lengths in time units. Free the clone with `crpx_tree_free()`. |
| `psmc_result_free()` | Releases particles, trees, arrays, copied split assignments, and the retained observation reference. Accepts `NULL`. |

Treat a result being read or used for online inference as read-only. Give the online call a separate output slot to keep access to its input population. After an unsuccessful status, pointer-output operations leave the output slot `NULL` when the caller supplies one. The uniform stream can have advanced. Read side arrays from root-split helpers only after a successful return.

## Diagnostics

The library returns a `crpx_status` to its caller. Curupixa provides a thread-local handler that can also receive diagnostic events. Create a caller-owned logging context with `crpx_global_new()` and register `crpx_logger_status_callback` to emit messages. Restore the previous handler before releasing the context with `crpx_global_free()`. Its log-level filter can show errors, warnings, or successful completion messages. Applications can instead collect the status, source file, line, and function in their own callback.

```c
#include <phylosmc.h>

static void
receive_status(void *context, crpx_status status, const char *file,
               int line, const char *function)
{
    /* Count failures in state belonging to this caller. Copy source strings if you retain them. */
    if (status != CRPX_OK)
        ++*(unsigned *)context;
    (void)file;
    (void)line;
    (void)function;
}

static crpx_status
run_logged(const crpx_character_data *data, const crpx_substitution_model *model,
           const psmc_options *options, crpx_uniform_function uniform, void *rng_state,
           unsigned *failure_events, psmc_result **result)
{
    crpx_status_handler previous = crpx_status_set_handler(receive_status, failure_events);
    crpx_status status = psmc_anneal(data, model, options, uniform, rng_state, result);
    crpx_status_set_handler(previous.callback, previous.user_data);
    return status;
}
```

Use the returned status to determine the outcome. Public operations report completion, and internal calls may report immediately when an operation fails or when a trial proposal is rejected. Multiple events can describe one failure, and a successful run can contain diagnostic events from internal attempts. `crpx_status_string()` gives a human-readable description for a status. `crpx_status_last_error()` reports the most recent failure on the current thread and can retain an older failure across a successful call.

Callbacks run synchronously on the invoking thread, including when worker events are forwarded from a child. Keep the callback and its context valid while registered. The file and function strings are borrowed for the duration of the callback. Return normally from the callback. Curupixa suppresses recursively generated diagnostics while a callback is running.

For the CLI, `--log-level error|warning|info` selects the Curupixa verbosity and defaults to `warning`. The CLI displays expected lookup misses and end-of-input events at `info` level. The C API delivers the original statuses. Diagnostics and run summaries go to standard error. Posterior particle data go to standard output as TSV.

## Concurrency and reproducibility

Independent analyses can run concurrently in an application with `workers = 1`. Give each call its own random state or synchronise access to a shared generator. The calls can share immutable observations and model objects that remain alive throughout their use. Register the desired diagnostic handler on each application thread and synchronise any writes to callback state shared between threads.

With `workers > 1`, phyloSMC forks POSIX subprocesses. Invoke this mode from a single-threaded process and use `workers = 1` on non-POSIX platforms. Each worker uses process-private workspaces and the parent invokes the caller's diagnostic handler. On the same build and platform, one seed yields the same particle population for different worker counts because the random substreams are assigned by particle index. The [implementation guide](algorithms.md) describes the worker transport.

## Explicit tree interpretation

Particle trees carry Curupixa's logical rootedness flag. Non-clock default and `PSMC_UNROOTED` results are unrooted; fixed-root, movable-root and clock results are rooted. Cloning, online insertion, worker transport and `psmc_substitution_tree()` preserve this interpretation. Curupixa writes a single `[&R]` or `[&U]` Newick annotation, including in CLI output.

The CLI's `--tree` option declares a rooted input context: an unannotated tree is accepted as rooted, while an explicit `[&U]` declaration is rejected. API callers parsing trees themselves should use `crpx_tree_from_newick_with_rooting()` with their intended reading policy. A binary storage root alone does not establish a biological root.

Unrooted particles retain the singleton-anchor representation and its zero computational edge. Their normalized PDA topology log prior is `-log((2n-5)!!)`, with zero for two taxa, and only the `2n-3` biological edges receive exponential length priors. This is the same distribution previously obtained by conditioning rooted PDA on the anchor split. Curupixa's biological tree-prior density APIs now require rooted input, so phyloSMC evaluates this unrooted combinatorial factor directly without a second split correction. Fixed-root analyses still use the rooted prior and its split-conditioning probability. See the [mathematical tutorial](tutorial.md) for the target distribution.

Use `<curupixa/random_stream.h>` for caller-owned RNG streams. The existing `<curupixa/inference.h>` header and `curupixa::inference` CMake target remain supported; logging contexts still use `<curupixa/global/global_variable.h>`.

Curupixa 0.6 changes the ABI of its phylogenetics and inference libraries, although the functions used here retain their source signatures. Rebuild phyloSMC and downstream clients against one current Curupixa installation; use a clean prefix to avoid obsolete libraries and headers. CMake targets carry the transitive dependencies. No revision is pinned: local-source and system installations must also be kept current. Seeded reproducibility applies across worker counts on the same build, not across dependency releases.
