/* SPDX-License-Identifier: MIT */
#include "obuina.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>

void bt_resampling_free(bt_resampling_result *r)
{
  if (!r) return;
  free(r->observed); free(r->mean); free(r->standard_deviation);
  free(r->p_values); free(r->samples); free(r->extreme); free(r);
}

crpx_status bt_resample(const bt_resampling_request *q, bt_resampling_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!q || !q->observed || !q->tails || !q->draw || !q->evaluate || !q->count || !q->simulations)
    return CRPX_ERROR_INVALID_ARGUMENT;
  size_t n = q->count, b = q->simulations;
  if (n > SIZE_MAX / sizeof(long double) || n > SIZE_MAX / sizeof(size_t) || b == SIZE_MAX ||
      (q->keep_samples && (b > SIZE_MAX / n || b * n > SIZE_MAX / sizeof(double))))
    return CRPX_ERROR_OVERFLOW;
  for (size_t i = 0; i < n; ++i)
    if (!isfinite(q->observed[i]) || (unsigned)q->tails[i] > BT_TAIL_TWO_SIDED ||
        (q->centres && !isfinite(q->centres[i]))) return CRPX_ERROR_INVALID_ARGUMENT;

  bt_resampling_result *r = calloc(1, sizeof(*r));
  double *scores = malloc(n * sizeof(*scores));
  long double *means = calloc(n, sizeof(*means)), *squares = calloc(n, sizeof(*squares));
  size_t *lower = calloc(n, sizeof(*lower));
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!r || !scores || !means || !squares || !lower) goto done;
  r->count = n; r->simulations = b; r->seed = q->seed;
  r->observed = malloc(n * sizeof(double)); r->mean = malloc(n * sizeof(double));
  r->standard_deviation = malloc(n * sizeof(double)); r->p_values = malloc(n * sizeof(double));
  r->extreme = calloc(n, sizeof(size_t));
  if (q->keep_samples) r->samples = malloc(n * b * sizeof(double));
  if (!r->observed || !r->mean || !r->standard_deviation || !r->p_values || !r->extreme ||
      (q->keep_samples && !r->samples)) goto done;
  memcpy(r->observed, q->observed, n * sizeof(double));

  for (size_t rep = 0; rep < b; ++rep) {
    status = q->draw(q->user_data, q->seed, rep);
    if (status != CRPX_OK) goto done;
    /* A callback that forgets a column must not leave a previous score in it. */
    for (size_t i = 0; i < n; ++i) scores[i] = NAN;
    status = q->evaluate(q->user_data, scores, n);
    if (status != CRPX_OK) goto done;
    for (size_t i = 0; i < n; ++i) {
      if (!isfinite(scores[i])) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      long double value = scores[i], observed = q->observed[i];
      bool extreme;
      if (q->tails[i] == BT_TAIL_ABSOLUTE) {
        long double centre = q->centres ? q->centres[i] : 0;
        extreme = fabsl(value - centre) >= fabsl(observed - centre);
      } else extreme = q->tails[i] == BT_TAIL_LOWER ? value <= observed : value >= observed;
      r->extreme[i] += extreme;
      if (q->tails[i] == BT_TAIL_TWO_SIDED) lower[i] += value <= observed;
      /* Welford's update avoids cancellation when scores have a large mean. */
      long double change = value - means[i];
      means[i] += change / (rep + 1);
      squares[i] += change * (value - means[i]);
    }
    if (r->samples) memcpy(r->samples + rep * n, scores, n * sizeof(double));
  }
  for (size_t i = 0; i < n; ++i) {
    r->mean[i] = (double)means[i];
    r->standard_deviation[i] = b > 1 ? (double)sqrtl(fmaxl(0, squares[i]) / (b - 1)) : 0;
    r->p_values[i] = (double)((r->extreme[i] + 1.0L) / (b + 1.0L));
    if (q->tails[i] == BT_TAIL_TWO_SIDED) {
      /* Doubled smaller inclusive tail accommodates a displaced null. It is
       * distinct from a distance test around a prespecified centre. */
      if (lower[i] < r->extreme[i]) r->extreme[i] = lower[i];
      r->p_values[i] = (double)fminl(1, 2 * (r->extreme[i] + 1.0L) / (b + 1.0L));
    }
    if (!isfinite(r->mean[i]) || !isfinite(r->standard_deviation[i])) {
      status = CRPX_ERROR_OVERFLOW; goto done;
    }
  }
  *out = r; r = NULL; status = CRPX_OK;
done:
  bt_resampling_free(r); free(scores); free(means); free(squares); free(lower);
  return status;
}

typedef struct { double p; size_t index; } probability_rank;

static int compare_probabilities(const void *a, const void *b)
{
  const probability_rank *x = a, *y = b;
  if (x->p != y->p) return x->p < y->p ? -1 : 1;
  return (x->index > y->index) - (x->index < y->index);
}

crpx_status bt_adjust_p_values(const double *values, size_t n, bt_adjustment method, double *adjusted)
{
  if (!values || !adjusted || !n || (unsigned)method > BT_ADJUST_BY) return CRPX_ERROR_INVALID_ARGUMENT;
  if (n > SIZE_MAX / sizeof(probability_rank)) return CRPX_ERROR_OVERFLOW;
  probability_rank *order = malloc(n * sizeof(*order));
  if (!order) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < n; ++i) {
    if (!isfinite(values[i]) || values[i] < 0 || values[i] > 1) {
      free(order); return CRPX_ERROR_INVALID_ARGUMENT;
    }
    order[i] = (probability_rank){ values[i], i };
  }
  qsort(order, n, sizeof(*order), compare_probabilities);
  /* Stage inputs in order first, so values and adjusted may be the same array. */
  if (method == BT_ADJUST_BONFERRONI || method == BT_ADJUST_HOLM) {
    long double previous = 0;
    for (size_t i = 0; i < n; ++i) {
      long double p = order[i].p * (long double)(method == BT_ADJUST_HOLM ? n - i : n);
      previous = fminl(1, fmaxl(previous, p));
      adjusted[order[i].index] = (double)previous;
    }
  } else {
    long double harmonic = 1, previous = 1;
    if (method == BT_ADJUST_BY) for (size_t i = 2; i <= n; ++i) harmonic += 1.0L / i;
    for (size_t i = n; i-- > 0;) {
      long double p = order[i].p * (long double)n * harmonic / (i + 1);
      previous = fminl(previous, p);
      adjusted[order[i].index] = (double)previous;
    }
  }
  free(order);
  return CRPX_OK;
}

static int compare_doubles(const void *first, const void *second)
{
  double a = *(const double *)first, b = *(const double *)second;
  return (a > b) - (a < b);
}

crpx_status bt_pareto_extrapolate(const double *samples, size_t n,
                                 const bt_tail_options *o, bt_pareto_result *out)
{
  if (!samples || !n || !o || !out || (unsigned)o->tail > BT_TAIL_ABSOLUTE ||
      !isfinite(o->observed) || !isfinite(o->centre) || !(o->fraction > 0 && o->fraction < 1) || o->minimum < 20)
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (n > SIZE_MAX / sizeof(double)) return CRPX_ERROR_OVERFLOW;
  double *transformed = malloc(n * sizeof(double));
  if (!transformed) return CRPX_ERROR_ALLOCATION;
  crpx_status status = CRPX_OK;
  double observed = o->tail == BT_TAIL_LOWER ? -o->observed : o->tail == BT_TAIL_ABSOLUTE ?
    fabs(o->observed - o->centre) : o->observed;
  if (!isfinite(observed)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  size_t extreme = 0;
  for (size_t i = 0; i < n; ++i) {
    if (!isfinite(samples[i])) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
    transformed[i] = o->tail == BT_TAIL_LOWER ? -samples[i] : o->tail == BT_TAIL_ABSOLUTE ?
      fabs(samples[i] - o->centre) : samples[i];
    if (!isfinite(transformed[i])) { status = CRPX_ERROR_OVERFLOW; goto done; }
    extreme += transformed[i] >= observed;
  }
  qsort(transformed, n, sizeof(double), compare_doubles);
  size_t tail_count = (size_t)floorl((long double)n * o->fraction);
  if (tail_count < o->minimum || tail_count >= n) { status = CRPX_ERROR_UNSUPPORTED; goto done; }
  bt_pareto_result result = {0};
  double threshold = transformed[n - tail_count - 1];
  status = crpx_pareto_tail_fit(transformed, n, threshold, o->minimum, &result.fit);
  if (status != CRPX_OK) goto done;
  result.empirical_p_value = (double)((extreme + 1.0L) / (n + 1.0L));
  /* Extrapolate only when no simulated score reaches the observation. Keep
   * empirical probabilities inside the sampled range, even above threshold. */
  if (extreme) {
    result.p_value = result.empirical_p_value; result.log_p_value = log(result.p_value);
  } else status = crpx_pareto_tail_probability(&result.fit, observed, &result.p_value, &result.log_p_value);
  if (status == CRPX_OK) *out = result;
done:
  free(transformed);
  return status;
}

void bt_shrinkage_free(bt_shrinkage_result *result)
{
  crpx_shrinkage_free(result);
}

crpx_status bt_shrinkage(const double *effects, const double *errors, size_t n,
                         const bt_shrinkage_options *supplied, bt_shrinkage_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!effects || !errors || !n) return CRPX_ERROR_INVALID_ARGUMENT;
  bt_shrinkage_options defaults = { .max_iterations = 2000, .tolerance = 1e-8, .null_weight = 1 };
  const bt_shrinkage_options *o = supplied ? supplied : &defaults;
  if ((o->scales == NULL) != (o->components == 0)) return CRPX_ERROR_INVALID_ARGUMENT;
  double grid[32] = {0};
  if (!o->scales) {
    long double smallest = LDBL_MAX, largest = 0;
    for (size_t i = 0; i < n; ++i) {
      if (!isfinite(effects[i]) || !isfinite(errors[i]) || errors[i] <= 0) return CRPX_ERROR_INVALID_ARGUMENT;
      smallest = fminl(smallest, errors[i]);
      largest = fmaxl(largest, fmaxl(fabsl(effects[i]), errors[i]));
    }
    long double lo = logl(fmaxl(DBL_MIN, smallest / 10)), hi = logl(largest);
    if (!(hi > lo)) hi = lo + 1;
    for (size_t j = 1; j < 32; ++j) grid[j] = (double)expl(lo + (hi - lo) * (j - 1) / 30);
  }
  return crpx_normal_shrinkage(effects, errors, n, o->scales ? o->scales : grid,
    o->scales ? o->components : 32, o->max_iterations, o->tolerance, o->null_weight, out);
}
