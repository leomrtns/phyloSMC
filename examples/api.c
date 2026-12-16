/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file api.c
    \brief Run a clocked SMC analysis on two binary characters through the C API. */
#include <phylosmc.h>
#include <curupixa/global/global_variable.h>
#include <curupixa/global/random_number.h>
#include <stdio.h>
static double
uniform (void *stream)
{
  /* Adapt a caller-owned Curupixa stream to the sampler's uniform callback. */
  return crpx_rng_stream_double (stream);
}
int
main (void)
{
  const char *names[] = {"A", "B", "C"};
  /* Binary observations are grouped by character, then by tip in names order. */
  uint8_t traits[] = {0, 0, 1, 0, 1, 1};
  crpx_character_data *data = NULL;
  crpx_substitution_model *model = NULL;
  psmc_result *result = NULL;
  psmc_options options;
  psmc_options_init (&options);
  /* Use a lognormal relaxed clock with the default coalescent prior on node ages. */
  options.use_clock = true;
  options.clock = (crpx_clock_model){CRPX_CLOCK_LOGNORMAL, .1, .4};
  options.tree_prior.coalescent_scale = 10;
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 42, 0);
  /* Bind this thread's diagnostics to a caller-owned logger while running the example. */
  crpx_global_t logger = crpx_global_init (42, "info");
  if (!logger) {
    fprintf (stderr, "Could not initialise the Curupixa logger\n");
    return 1;
  }
  crpx_status_handler previous = crpx_status_set_handler (crpx_logger_status_callback, logger);
  crpx_status status = crpx_character_data_from_binary (names, 3, 2, traits, NULL, true, &data);
  if (status == CRPX_OK) status = crpx_substitution_model_poisson (2, &model);
  if (status == CRPX_OK) status = psmc_anneal (data, model, &options, uniform, &stream, &result);
  if (status == CRPX_OK)
    printf ("Log evidence: %.9g\n", result->log_evidence);
  /* Release the result before freeing the substitution model it borrows. */
  psmc_result_free (result);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  /* Restore the caller's binding before destroying the context referred to by our handler. */
  crpx_status_set_handler (previous.callback, previous.user_data);
  crpx_global_finalise (logger);
  return status == CRPX_OK ? 0 : 1;
}
