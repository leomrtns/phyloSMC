/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file test_rootedness.c
    \brief Check biological interpretation, normalized PDA scores and serialization at the API boundary. */
#include "phylosmc.h"
#include <curupixa/random_stream.h>
#include <assert.h>
#include <math.h>
#include <string.h>
#define OK(x) assert ((x) == CRPX_OK)
static double uniform (void *state) { return crpx_rng_stream_double (state); }

/* Inspect every particle, including clones returned to downstream callers. Missing observations
   make evidence exactly one; four taxa have 3 unrooted or 15 rooted PDA topologies. */
static void
check (const psmc_result *result, bool rooted, bool uniform_topology)
{
  for (size_t i = 0; i < result->count; i++) {
    const psmc_particle *particle = result->particles + i;
    assert (crpx_tree_is_rooted (particle->tree) == rooted);
    bool side[4] = {true, false, true, false};
    crpx_status status = psmc_root_split (particle->tree, result->data, side);
    assert (status == (rooted ? CRPX_OK : CRPX_ERROR_UNSUPPORTED));
    if (!rooted) assert (side[0] && !side[1] && side[2] && !side[3]);
    crpx_tree *copy = NULL, *parsed = NULL;
    char *newick = NULL;
    OK (psmc_substitution_tree (result, i, &copy));
    assert (crpx_tree_is_rooted (copy) == rooted);
    OK (crpx_tree_to_newick (copy, &newick));
    assert (!strncmp (newick, rooted ? "[&R]" : "[&U]", 4));
    OK (crpx_tree_from_newick (newick, &parsed, NULL));
    assert (crpx_tree_is_rooted (parsed) == rooted);
    if (uniform_topology) {
      double expected = -log (rooted ? 15.0 : 3.0);
      size_t edges = 0;
      for (crpx_node_id v = 0; v < crpx_tree_node_count (copy); v++) {
        if (v == crpx_tree_root (copy)) continue;
        double length;
        OK (crpx_tree_branch_length (copy, v, &length));
        if (length == 0) { assert (!rooted); continue; }
        edges++;
        expected += log (10.0) - 10 * length;
      }
      assert (edges == (rooted ? 6u : 5u));
      assert (fabs (particle->log_prior - expected) < 1e-10);
    }
    crpx_tree_free (copy); crpx_tree_free (parsed); crpx_tree_string_free (newick);
  }
}

int
main (void)
{
  const char *names[] = {"A", "B", "C", "D"};
  uint8_t missing[] = {255, 255, 255, 255};
  crpx_character_data *data, *three;
  crpx_substitution_model *model;
  OK (crpx_character_data_from_binary (names, 4, 1, missing, NULL, true, &data));
  OK (crpx_character_data_from_binary (names, 3, 1, missing, NULL, true, &three));
  OK (crpx_substitution_model_poisson (2, &model));
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 97, 0);
  bool side[] = {true, true, false, false};
  /* Include both canonicalization and process transport, with and without dated coordinates. */
  for (unsigned mode = 0; mode < 4; mode++) for (unsigned workers = 1; workers <= 2; workers++) {
#ifdef _WIN32
    if (workers == 2) continue;
#endif
    psmc_options options;
    psmc_options_init (&options);
    options.particles = 32; options.mcmc_steps = 8; options.workers = workers;
    options.root_mode = mode == 0 ? PSMC_UNROOTED : mode == 2 ? PSMC_ROOT_FIXED : PSMC_ROOT_MOVABLE;
    options.root_side = mode == 2 ? side : NULL;
    options.use_clock = mode == 3;
    psmc_result *result, *old;
    OK (psmc_anneal (data, model, &options, uniform, &stream, &result));
    assert (fabs (result->log_evidence) < 1e-10);
    check (result, mode != 0, mode < 2);
    psmc_result_free (result);
    if (mode < 2) {
      OK (psmc_anneal (three, model, &options, uniform, &stream, &old));
      OK (psmc_online (old, data, uniform, &stream, &result));
      /* Finite-population online evidence is estimated, not exactly one. */
      check (result, mode != 0, true);
      psmc_result_free (old); psmc_result_free (result);
    }
  }
  crpx_character_data_free (data); crpx_character_data_free (three);
  crpx_substitution_model_free (model);
  return 0;
}
