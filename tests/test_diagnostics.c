/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file test_diagnostics.c
    \brief Verify recoverable diagnostics and threading at the C API boundary. */
#include "phylosmc.h"
#include <curupixa/global/random_number.h>
#include <assert.h>
#include <pthread.h>
#include <string.h>
#include <unistd.h>

typedef struct {
  pthread_t thread;
  pid_t process;
  size_t completed, rejected, clock_failures, iteration_limits;
} diagnostic_log;

typedef struct {
  const crpx_character_data *data;
  const crpx_substitution_model *model;
  bool reject_first;
  double evidence;
  diagnostic_log diagnostics;
} analysis_job;

static double
uniform (void *state)
{
  return crpx_rng_stream_double (state);
}

static void
receive (void *state, crpx_status status, const char *file, int line, const char *function)
{
  diagnostic_log *log = state;
  assert (pthread_equal (pthread_self (), log->thread));
  assert (getpid () == log->process && file && *file && line > 0 && function && *function);
  assert (strcmp (function, "psmc_online") && strcmp (function, "receive"));
  if (!strcmp (function, "crpx_clock_sample") && status != CRPX_OK) log->clock_failures++;
  if (strcmp (function, "psmc_anneal")) return;
  if (status == CRPX_OK) log->completed++;
  else if (status == CRPX_ERROR_CONVERGENCE) log->iteration_limits++;
  else {
    assert (status == CRPX_ERROR_INVALID_ARGUMENT);
    log->rejected++;
    /* Nested API calls may fail without invoking the handler recursively or replacing this error. */
    assert (psmc_online (NULL, NULL, NULL, NULL, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
    assert (CRPX_REPORT_STATUS (CRPX_ERROR_IO) == CRPX_ERROR_IO);
    assert (crpx_status_last_error () == status);
  }
}

static void *
run_analysis (void *input)
{
  analysis_job *job = input;
  job->diagnostics.thread = pthread_self ();
  job->diagnostics.process = getpid ();
  crpx_status_handler previous = crpx_status_set_handler (receive, &job->diagnostics);
  assert (!previous.callback && crpx_status_last_error () == CRPX_OK);
  psmc_options options;
  psmc_options_init (&options);
  options.particles = 64;
  options.mcmc_steps = 3;
  options.substitution = PSMC_MODEL_GTR;
  options.infer = PSMC_INFER_BRANCH_RATE;
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 538, 0);
  psmc_result *result = NULL;
  if (job->reject_first) {
    options.workers = 0;
    assert (psmc_anneal (job->data, job->model, &options, uniform, &stream, &result) == CRPX_ERROR_INVALID_ARGUMENT);
    assert (!result && job->diagnostics.rejected == 1 && crpx_status_last_error () == CRPX_ERROR_INVALID_ARGUMENT);
    options.workers = 1;
  }
  assert (psmc_anneal (job->data, job->model, &options, uniform, &stream, &result) == CRPX_OK);
  assert (result && job->diagnostics.completed == 1 && job->diagnostics.rejected == (size_t)job->reject_first);
  /* Successful analysis can report recovered internal diagnostics, so use its return value. */
  job->evidence = result->log_evidence;
  psmc_result_free (result);
  crpx_status_set_handler (previous.callback, previous.user_data);
  return NULL;
}

int
main (void)
{
  const char *names[] = {"A", "B", "C"};
  const double tips[] = {1,0,0,0, 1,0,0,0, 0,1,0,0};
  crpx_character_data *data = NULL;
  crpx_substitution_model *model = NULL;
  assert (crpx_character_data_from_tip_likelihoods (names, 3, 1, 4, tips, NULL, true, &data) == CRPX_OK);
  assert (crpx_substitution_model_poisson (4, &model) == CRPX_OK);
  crpx_status_clear_error ();
  diagnostic_log parent = {.thread = pthread_self (), .process = getpid ()};
  crpx_status_handler previous = crpx_status_set_handler (receive, &parent);

  /* Concurrent serial analyses share immutable inputs, with private scratch, random streams and handlers. */
  analysis_job jobs[] = {{.data = data, .model = model, .reject_first = true}, {.data = data, .model = model}};
  pthread_t threads[2];
  for (size_t i = 0; i < 2; i++) assert (!pthread_create (&threads[i], NULL, run_analysis, &jobs[i]));
  for (size_t i = 0; i < 2; i++) assert (!pthread_join (threads[i], NULL));
  assert (jobs[0].evidence == jobs[1].evidence);
  assert (!parent.completed && !parent.rejected && crpx_status_last_error () == CRPX_OK);

  /* The prior worker reaches the invalid clock. Its Curupixa error is delivered in the invoking process. */
  psmc_options options;
  psmc_options_init (&options);
  options.particles = 8;
  options.workers = 2;
  options.use_clock = true;
  options.clock.mean_rate = 0;
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 291, 0);
  psmc_result *result = NULL;
  assert (psmc_anneal (data, model, &options, uniform, &stream, &result) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (!result && parent.rejected == 1 && parent.clock_failures > 0);
  assert (crpx_status_last_error () == CRPX_ERROR_INVALID_ARGUMENT);

  /* The caller still owns its binding after worker failure and can run another analysis. */
  options.clock.mean_rate = 1;
  assert (psmc_anneal (data, model, &options, uniform, &stream, &result) == CRPX_OK);
  assert (result && parent.completed == 1);
  psmc_result_free (result);

  /* A strict temperature-step limit reports a recoverable convergence warning and no result. */
  options.max_stages = 1;
  options.conditional_ess = .999999;
  assert (psmc_anneal (data, model, &options, uniform, &stream, &result) == CRPX_ERROR_CONVERGENCE);
  assert (!result && parent.iteration_limits == 1);
  crpx_status_set_handler (previous.callback, previous.user_data);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  return 0;
}
