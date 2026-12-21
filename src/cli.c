/* SPDX-License-Identifier: MIT */
#include "obuina.h"
#include <curupixa/global/global_variable.h>
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { char *text; char ***row; size_t rows, columns; } table;
typedef struct { const char *name; size_t row; } named_row;
typedef struct {
  crpx_global_t runtime;
  bool error_reported;
} cli_diagnostics;

static void cli_log(bt_log_level level, const char *message, void *user_data)
{
  cli_diagnostics *diagnostics = user_data;
  if (level == BT_LOG_ERROR) diagnostics->error_reported = true;
  if (!diagnostics->runtime) {
    fprintf(stderr, "obuina: %s\n", message);
  } else if (level == BT_LOG_ERROR) {
    crpx_logger_error(diagnostics->runtime, "%s", message);
  } else if (level == BT_LOG_WARNING) {
    crpx_logger_warning(diagnostics->runtime, "%s", message);
  } else {
    crpx_logger_info(diagnostics->runtime, "%s", message);
  }
}

typedef struct {
  const char *command, *tree, *data, *trait, *predictor, *prefix, *traits;
  const char *models, *regimes;
  size_t states, simulations;
  uint64_t seed;
  double rate, lambda;
  bt_method method;
  bt_gaussian_options gaussian;
  bt_shiva_options shiva;
  bool fit_rate, ordered, midpoint, extend, allow_missing, keep_samples, seed_set;
  bool compare, prepare;
} options;

static void usage(FILE *stream)
{
  fputs("obuina " BT_VERSION " — ASR and comparative methods for labelled traits\n"
    "Usage: obuina COMMAND [OPTIONS]\n"
    "Commands: methods, inspect, prepare, midpoint, extend-tips, upgma, compare,\n"
    "  brownian, morley-bm, ou, early-burst, ehd, regime-ou,\n"
    "  discrete, parsimony, pic, pgls, pgls-lambda, signal-d, shiva,\n"
    "  scoary, treewas-simultaneous, treewas-subsequent, phyc, evolink,\n"
    "  goldfinder, simphyni, pgls-association, phylo-logistic, pagel-binary,\n"
    "  binary-fit, simphyni-fit, signal-dispersion, signal-squared\n"
    "  --tree FILE       Newick tree (required except upgma)\n"
    "  --data FILE       Tab-separated metadata, header includes taxon\n"
    "  --trait COLUMN    Trait column (default: value)\n"
    "  --traits C1,C2    Independent trait analyses; requires --prefix\n"
    "  --predictors C1,C2 Regression predictors; one second trait for pair scores\n"
    "  --predictor COL   Backwards-compatible single predictor\n"
    "  --missing MODE    error (default) or estimate (allow missing observations)\n"
    "  --states K        Integer state codes 0..K-1, including unobserved states\n"
    "  --rate NUMBER     Equal-rates diffusion multiplier (default: 1)\n"
    "  --fit-rate        Fit the equal-rates CTMC multiplier within fixed bounds\n"
    "  --ordered         Ordered parsimony; requires --states\n"
    "  --models C1,C2    Compare Gaussian models on the same observations\n"
    "  --lambda NUMBER   Fix Pagel's lambda in [0,1] (otherwise fit it)\n"
    "  --alpha NUMBER    Fix OU attraction strength\n"
    "  --decay NUMBER    Fix the early-burst or EHD diffusion decay\n"
    "  --root-state N    Fix the Gaussian ancestral state\n"
    "  --optimum N       Fix the OU optimum\n"
    "  --stationary-root Use the stationary root distribution for OU\n"
    "  --regimes FILE    Per-edge TSV of node_id, optimum and relative rate\n"
    "  --simulations N   Replicates per D reference (fallback: 1000, logged)\n"
    "  --seed N          Unsigned D simulation seed (default: 0)\n"
    "  --keep-samples    Write .simulations.tsv for D; requires --prefix\n"
    "  --optimum-penalty N, --variance-penalty N, --max-iterations N\n"
    "                    Set ShiVa penalties or a model's optimiser budget\n"
    "Association commands calculate scores/fits; reusable simulations are in the C/Python API.\n"
    "  --midpoint        Explicitly midpoint-root before mapping tip metadata\n"
    "  --extend-tips     Explicitly extend terminal edges to equal tip depths\n"
    "  --prefix PATH     Write .nodes.tsv/.summary.tsv/.tree.nwk and method tables\n"
    "Without --prefix, results go to stdout and summary metrics to stderr.\n"
    "Discrete classes are inferred lexicographically unless --states is supplied.\n"
    "Unknown tokens: ?, NA or empty. Discrete unknowns are always permitted.\n"
    "With --missing estimate, Brownian predicts missing tips; PIC uses observed\n"
    "tips and PGLS uses complete rows. No filled values are treated as observations.\n"
    "Newick syntax does not establish biological rooting: supply a justified root.\n", stream);
}

static int number(const char *text, double *out)
{
  char *end;
  errno = 0;
  double value = strtod(text, &end);
  if (!*text || *end || errno || !isfinite(value)) return 0;
  *out = value;
  return 1;
}

static int unsigned_number(const char *text, uint64_t *out)
{
  char *end;
  if (*text < '0' || *text > '9') return 0;
  errno = 0;
  unsigned long long value = strtoull(text, &end, 10);
  if (*end || errno || value > UINT64_MAX) return 0;
  *out = (uint64_t)value;
  return 1;
}

static int integer(const char *text, size_t *out)
{
  uint64_t value;
  if (!unsigned_number(text, &value) || value > SIZE_MAX) return 0;
  *out = (size_t)value;
  return 1;
}

static char *read_text(const char *path)
{
  FILE *stream = fopen(path, "rb");
  if (!stream) { perror(path); return NULL; }
  size_t used = 0, capacity = 4096;
  char *text = malloc(capacity);
  if (!text) { fclose(stream); return NULL; }
  for (;;) {
    if (used == capacity - 1) {
      if (capacity > SIZE_MAX / 2) { free(text); fclose(stream); return NULL; }
      capacity *= 2;
      char *next = realloc(text, capacity);
      if (!next) { free(text); fclose(stream); return NULL; }
      text = next;
    }
    size_t count = fread(text + used, 1, capacity - 1 - used, stream);
    if (memchr(text + used, 0, count)) {
      fprintf(stderr, "%s: embedded NUL byte\n", path);
      free(text); fclose(stream); return NULL;
    }
    used += count;
    if (!count) break;
  }
  if (ferror(stream)) { perror(path); free(text); fclose(stream); return NULL; }
  fclose(stream);
  text[used] = 0;
  return text;
}

static void table_free(table *data)
{
  if (data->row) for (size_t i = 0; i < data->rows; ++i) free(data->row[i]);
  free(data->row); free(data->text);
  memset(data, 0, sizeof(*data));
}

static int table_read(const char *path, table *data)
{
  data->text = read_text(path);
  if (!data->text || !*data->text) return 0;
  size_t lines = 1;
  for (char *p = data->text; *p; ++p) if (*p == '\n') ++lines;
  data->row = calloc(lines, sizeof(*data->row));
  if (!data->row) return 0;
  char *line = data->text;
  while (*line) {
    char *next = strchr(line, '\n');
    if (next) *next++ = 0;
    size_t length = strlen(line);
    if (length && line[length - 1] == '\r') line[--length] = 0;
    if (!length) { fprintf(stderr, "Blank metadata row\n"); return 0; }
    size_t fields = 1;
    for (char *p = line; *p; ++p) if (*p == '\t') ++fields;
    if (!data->rows) data->columns = fields;
    if (fields != data->columns) { fprintf(stderr, "Metadata row %zu has %zu fields; expected %zu\n",
      data->rows + 1, fields, data->columns); return 0; }
    char **row = calloc(fields, sizeof(*row));
    if (!row) return 0;
    data->row[data->rows++] = row;
    row[0] = line;
    size_t j = 1;
    for (char *p = line; *p; ++p) if (*p == '\t') { *p = 0; row[j++] = p + 1; }
    if (!next) break;
    line = next;
  }
  if (data->rows < 2) { fprintf(stderr, "Metadata needs a header and at least one taxon\n"); return 0; }
  for (size_t j = 0; j < data->columns; ++j)
    for (size_t k = 0; k < j; ++k) if (!strcmp(data->row[0][j], data->row[0][k])) {
      fprintf(stderr, "Duplicate metadata column: %s\n", data->row[0][j]); return 0;
    }
  return 1;
}

static size_t column(const table *data, const char *name)
{
  for (size_t j = 0; j < data->columns; ++j) if (!strcmp(name, data->row[0][j])) return j;
  fprintf(stderr, "Missing metadata column: %s\n", name);
  return SIZE_MAX;
}

static int unknown(const char *value)
{ return !*value || !strcmp(value, "?") || !strcmp(value, "NA"); }

static int compare_strings(const void *a, const void *b)
{ return strcmp(*(char *const *)a, *(char *const *)b); }
static int compare_rows(const void *a, const void *b)
{ return strcmp(((const named_row *)a)->name, ((const named_row *)b)->name); }

typedef struct { char *storage; char **items; size_t count; } column_list;
static void list_free(column_list *list) { free(list->items); free(list->storage); }
static int list_parse(const char *text, column_list *list)
{
  memset(list, 0, sizeof(*list));
  if (!text || !*text) return 0;
  size_t count = 1, length = strlen(text);
  for (const char *p = text; *p; ++p) if (*p == ',') ++count;
  list->storage = malloc(length + 1);
  list->items = calloc(count, sizeof(*list->items));
  if (!list->storage || !list->items) { list_free(list); memset(list, 0, sizeof(*list)); return 0; }
  memcpy(list->storage, text, length + 1);
  char *next = list->storage;
  for (size_t i = 0; i < count; ++i) {
    char *value = next, *comma = strchr(value, ',');
    if (comma) { *comma = 0; next = comma + 1; }
    while (*value == ' ' || *value == '\t') ++value;
    char *end = value + strlen(value);
    while (end > value && (end[-1] == ' ' || end[-1] == '\t')) *--end = 0;
    if (!*value) goto invalid;
    for (size_t j = 0; j < i; ++j) if (!strcmp(list->items[j], value)) goto invalid;
    list->items[list->count++] = value;
  }
  return 1;
invalid:
  fprintf(stderr, "Column lists must have nonempty, distinct names\n");
  list_free(list); memset(list, 0, sizeof(*list)); return 0;
}

static FILE *output_open(const char *prefix, const char *suffix, FILE *fallback)
{
  if (!prefix) return fallback;
  size_t a = strlen(prefix), b = strlen(suffix);
  if (a > SIZE_MAX - b - 1) return NULL;
  char *path = malloc(a + b + 1);
  if (!path) return NULL;
  memcpy(path, prefix, a); memcpy(path + a, suffix, b + 1);
  FILE *stream = fopen(path, "w");
  if (!stream) perror(path);
  free(path);
  return stream;
}

static int output_close(FILE *stream, FILE *fallback)
{
  if (stream == fallback) return fflush(stream) == 0;
  return fclose(stream) == 0;
}

static int write_tree(const crpx_tree *tree, const char *prefix)
{
  char *newick = NULL;
  if (crpx_tree_to_newick(tree, &newick) != CRPX_OK) return 0;
  FILE *stream = output_open(prefix, ".tree.nwk", stdout);
  int ok = stream && fprintf(stream, "%s\n", newick) > 0;
  crpx_tree_string_free(newick);
  if (stream) ok = output_close(stream, stdout) && ok;
  return ok;
}

static int write_nodes(const crpx_tree *tree, const options *opt, const double *means, const double *variances,
                        const bt_discrete_result *discrete, const bt_parsimony_result *parsimony,
                        char *const *labels, size_t states, const unsigned char *observed,
                        const unsigned char *used)
{
  FILE *stream = output_open(opt->prefix, ".nodes.tsv", stdout);
  if (!stream) return 0;
  fputs("node_id\tparent_id\tlabel\tis_tip\tbranch_length\tobserved\tused_for_fit"
    "\testimate\tvariance\tstate\toptimal_states", stream);
  for (size_t s = 0; discrete && s < states; ++s) fprintf(stream, "\tp_%zu", s);
  fputc('\n', stream);
  for (size_t i = 0; i < crpx_tree_node_count(tree); ++i) {
    crpx_node_id node = (crpx_node_id)i, parent = crpx_tree_parent(tree, node);
    const char *label = crpx_tree_label(tree, node);
    fprintf(stream, "%zu\t", i);
    if (parent != CRPX_NODE_NONE) fprintf(stream, "%u", parent);
    fprintf(stream, "\t%s\t%d\t", label ? label : "", crpx_tree_first_child(tree, node) == CRPX_NODE_NONE);
    double edge;
    if (parent != CRPX_NODE_NONE && crpx_tree_branch_length(tree, node, &edge) == CRPX_OK)
      fprintf(stream, "%.17g", edge);
    fputc('\t', stream);
    bool tip = crpx_tree_first_child(tree, node) == CRPX_NODE_NONE;
    if (tip && observed) fprintf(stream, "%d", observed[i] != 0);
    fputc('\t', stream);
    if (tip && used) fprintf(stream, "%d", used[i] != 0);
    fputc('\t', stream);
    if (means) fprintf(stream, "%.17g\t%.17g\t\t", means[i], variances[i]);
    else if (discrete) {
      size_t best = 0;
      for (size_t s = 1; s < states; ++s)
        if (discrete->probabilities[i * states + s] > discrete->probabilities[i * states + best]) best = s;
      fprintf(stream, "\t\t%s\t", labels[best]);
    } else if (parsimony) {
      fprintf(stream, "\t\t%s\t", labels[parsimony->assignment[i]]);
      bool first = true;
      for (size_t s = 0; s < states; ++s) if (parsimony->optimal[i * states + s]) {
        fprintf(stream, "%s%zu", first ? "" : ",", s); first = false;
      }
    } else fputs("\t\t\t", stream);
    for (size_t s = 0; discrete && s < states; ++s) fprintf(stream, "\t%.17g", discrete->probabilities[i * states + s]);
    fputc('\n', stream);
  }
  int ok = !ferror(stream);
  return output_close(stream, stdout) && ok;
}

enum {
  CLI_BASIC = 1u << 0, CLI_COMPARE = 1u << 1, CLI_GAUSSIAN = 1u << 2,
  CLI_PREDICTORS = 1u << 3, CLI_REQUIRE_PREDICTORS = 1u << 4, CLI_LAMBDA = 1u << 5,
  CLI_ALPHA = 1u << 6, CLI_DECAY = 1u << 7, CLI_OPTIMUM = 1u << 8,
  CLI_STATIONARY_ROOT = 1u << 9, CLI_REGIMES = 1u << 10
};

/* Share command and option support between discovery, argument validation
 * and request construction. An unset entry is available only through the library. */
static unsigned method_options(bt_method method)
{
  static const unsigned supported[BT_METHOD_COUNT] = {
    [BT_METHOD_INSPECT] = CLI_BASIC,
    [BT_METHOD_MIDPOINT] = CLI_BASIC,
    [BT_METHOD_EXTEND_TIPS] = CLI_BASIC,
    [BT_METHOD_UPGMA] = CLI_PREDICTORS,
    [BT_METHOD_BROWNIAN] = CLI_COMPARE,
    [BT_METHOD_MORLEY_BM] = CLI_COMPARE | CLI_GAUSSIAN,
    [BT_METHOD_OU] = CLI_COMPARE | CLI_GAUSSIAN | CLI_ALPHA | CLI_OPTIMUM | CLI_STATIONARY_ROOT,
    [BT_METHOD_EARLY_BURST] = CLI_COMPARE | CLI_GAUSSIAN | CLI_DECAY,
    [BT_METHOD_EHD] = CLI_COMPARE | CLI_GAUSSIAN | CLI_ALPHA | CLI_OPTIMUM | CLI_DECAY,
    [BT_METHOD_REGIME_OU] = CLI_COMPARE | CLI_GAUSSIAN | CLI_ALPHA | CLI_OPTIMUM | CLI_STATIONARY_ROOT | CLI_REGIMES,
    [BT_METHOD_PGLS] = CLI_COMPARE | CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS,
    [BT_METHOD_PGLS_LAMBDA] = CLI_COMPARE | CLI_PREDICTORS | CLI_LAMBDA,
    [BT_METHOD_PIC] = CLI_BASIC,
    [BT_METHOD_DISCRETE] = CLI_BASIC,
    [BT_METHOD_PARSIMONY] = CLI_BASIC,
    [BT_METHOD_SIGNAL_D] = CLI_BASIC,
    [BT_METHOD_SHIVA] = CLI_ALPHA,
    [BT_METHOD_SCOARY] = CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS,
    [BT_METHOD_TREEWAS_SIMULTANEOUS] = CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS,
    [BT_METHOD_TREEWAS_SUBSEQUENT] = CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS,
    [BT_METHOD_PHYC] = CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS,
    [BT_METHOD_EVOLINK] = CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS,
    [BT_METHOD_GOLDFINDER] = CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS,
    [BT_METHOD_SIMPHYNI] = CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS,
    [BT_METHOD_PGLS_ASSOCIATION] = CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS | CLI_LAMBDA,
    [BT_METHOD_PHYLO_LOGISTIC] = CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS | CLI_LAMBDA,
    [BT_METHOD_PAGEL_BINARY] = CLI_PREDICTORS | CLI_REQUIRE_PREDICTORS,
    [BT_METHOD_BINARY_FIT] = CLI_BASIC,
    [BT_METHOD_SIMPHYNI_FIT] = CLI_BASIC,
    [BT_METHOD_SIGNAL_DISPERSION] = CLI_BASIC,
    [BT_METHOD_SIGNAL_SQUARED] = CLI_BASIC
  };
  return (unsigned)method < BT_METHOD_COUNT ? supported[method] : 0;
}

static void request_options(bt_request *request, bt_method method, const options *opt,
                            const double *edge_optimum, const double *edge_rate)
{
  (void)bt_request_init(request, sizeof(*request), method);
  request->rate = opt->rate;
  request->fit_rate = opt->fit_rate;
  request->ordered = opt->ordered;
  request->lambda = opt->lambda;
  request->simulations = opt->simulations;
  request->seed = opt->seed;
  request->keep_samples = opt->keep_samples;
  request->shiva = opt->shiva;
  if (opt->shiva.max_iterations) request->association.max_iterations = opt->shiva.max_iterations;
  if (isfinite(opt->lambda)) request->association.lambda = opt->lambda;
  unsigned supported = method_options(method);
  if (supported & CLI_GAUSSIAN) {
    request->gaussian.root = opt->gaussian.root;
    if (supported & CLI_ALPHA) request->gaussian.alpha = opt->gaussian.alpha;
    if (supported & CLI_OPTIMUM) request->gaussian.optimum = opt->gaussian.optimum;
    if (supported & CLI_STATIONARY_ROOT) request->gaussian.stationary_root = opt->gaussian.stationary_root;
  }
  if (supported & CLI_DECAY) request->gaussian.decay = opt->gaussian.decay;
  if (supported & CLI_REGIMES) {
    request->gaussian.edge_optimum = edge_optimum;
    request->gaussian.edge_rate = edge_rate;
  }
}

typedef struct {
  table data;
  crpx_tree *tree;
  bt_context *context;
  cli_diagnostics diagnostics;
  bt_tree_info info;
  size_t *tip_rows, *predictor_columns;
  column_list predictor_names;
  double added, *edge_optimum, *edge_rate;
} cli_inputs;

static void inputs_free(cli_inputs *input)
{
  bt_context_free(input->context);
  crpx_global_finalise(input->diagnostics.runtime);
  crpx_tree_free(input->tree);
  table_free(&input->data);
  list_free(&input->predictor_names);
  free(input->predictor_columns);
  free(input->tip_rows);
  free(input->edge_optimum);
  free(input->edge_rate);
}

/* Call the same dispatcher for tree preparation and analysis. Take the new
 * tree only after success, keeping its child IDs for later metadata mapping. */
static crpx_status transform_tree(crpx_tree **tree, bt_method method, double *added, cli_diagnostics *diagnostics)
{
  bt_context *context = NULL;
  bt_result *result = NULL;
  bt_request request;
  (void)bt_request_init(&request, sizeof(request), method);
  crpx_status status = bt_context_create_with_logger(*tree, cli_log, diagnostics, &context);
  if (status == CRPX_OK) status = bt_run(context, &request, &result);
  if (status == CRPX_OK) {
    crpx_tree *replacement = bt_result_take_tree(result, added);
    crpx_tree_free(*tree);
    *tree = replacement;
  }
  bt_result_free(result);
  bt_context_free(context);
  return status;
}

static crpx_status infer_tree(cli_inputs *input, const options *opt, size_t taxon_column)
{
  size_t trait = column(&input->data, opt->trait), taxa = input->data.rows - 1;
  size_t columns = input->predictor_names.count + 1;
  if (trait == SIZE_MAX) return CRPX_ERROR_INVALID_ARGUMENT;
  if (columns > SIZE_MAX / taxa / sizeof(double)) return CRPX_ERROR_OVERFLOW;
  const char **names = calloc(taxa, sizeof(*names));
  double *features = malloc(taxa * columns * sizeof(*features));
  bt_context *context = NULL;
  bt_result *result = NULL;
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!names || !features) goto done;
  for (size_t i = 0; i < taxa; ++i) {
    char **row = input->data.row[i + 1];
    names[i] = row[taxon_column];
    bool valid = number(row[trait], &features[i * columns]);
    for (size_t j = 1; j < columns; ++j)
      valid = number(row[input->predictor_columns[j - 1]], &features[i * columns + j]) && valid;
    if (!valid) {
      fprintf(stderr, "UPGMA metadata must be finite numbers\n");
      status = CRPX_ERROR_INVALID_ARGUMENT; goto done;
    }
  }
  bt_request request;
  (void)bt_request_init(&request, sizeof(request), BT_METHOD_UPGMA);
  request.names = names;
  request.names_count = taxa;
  request.values = features;
  request.value_count = taxa * columns;
  request.columns = columns;
  status = bt_context_create_with_logger(NULL, cli_log, &input->diagnostics, &context);
  if (status == CRPX_OK) status = bt_run(context, &request, &result);
  if (status == CRPX_OK) input->tree = bt_result_take_tree(result, NULL);
 done:
  bt_result_free(result);
  bt_context_free(context);
  free(features);
  free(names);
  return status;
}

static crpx_status load_regimes(cli_inputs *input, const char *path)
{
  table regimes = {0};
  size_t n = input->info.nodes;
  crpx_status status = CRPX_ERROR_INVALID_ARGUMENT;
  if (!table_read(path, &regimes)) goto done;
  size_t id = column(&regimes, "node_id"), optimum = column(&regimes, "optimum"), rate = column(&regimes, "rate");
  if (id == SIZE_MAX || optimum == SIZE_MAX || rate == SIZE_MAX) goto done;
  if (regimes.rows != n) {
    fprintf(stderr, "Regime TSV must give exactly one row per nonroot child node\n"); goto done;
  }
  if (n > SIZE_MAX / sizeof(double)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  input->edge_optimum = malloc(n * sizeof(*input->edge_optimum));
  input->edge_rate = calloc(n, sizeof(*input->edge_rate));
  if (!input->edge_optimum || !input->edge_rate) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t row = 1; row < regimes.rows; ++row) {
    size_t child;
    double relative_rate, value;
    if (!integer(regimes.row[row][id], &child) || child >= n || child == crpx_tree_root(input->tree) ||
        input->edge_rate[child] != 0 || !number(regimes.row[row][optimum], &value) ||
        !number(regimes.row[row][rate], &relative_rate) || relative_rate <= 0) {
      fprintf(stderr, "Regime TSV row %zu needs a distinct child ID, finite optimum and positive rate\n", row + 1);
      goto done;
    }
    input->edge_optimum[child] = value;
    input->edge_rate[child] = relative_rate;
  }
  input->edge_optimum[crpx_tree_root(input->tree)] = 0;
  status = CRPX_OK;
 done:
  table_free(&regimes);
  return status;
}

/* Shared by all traits in a batch. Parse and validate the metadata and the
 * tree once, then retain the row index for each tip of the prepared tree. */
static crpx_status inputs_load(cli_inputs *input, const options *opt, bool fit)
{
  size_t taxon = SIZE_MAX, taxa = 0;
  named_row *rows = NULL;
  unsigned char *matched = NULL;
  bt_result *inspection = NULL;
  crpx_status status = CRPX_ERROR_INVALID_ARGUMENT;
  if (opt->data) {
    if (!table_read(opt->data, &input->data)) goto done;
    taxon = column(&input->data, "taxon");
    if (taxon == SIZE_MAX) goto done;
    taxa = input->data.rows - 1;
    if (opt->predictor) {
      if (!list_parse(opt->predictor, &input->predictor_names)) goto done;
      input->predictor_columns = calloc(input->predictor_names.count, sizeof(*input->predictor_columns));
      if (!input->predictor_columns) { status = CRPX_ERROR_ALLOCATION; goto done; }
      for (size_t j = 0; j < input->predictor_names.count; ++j) {
        input->predictor_columns[j] = column(&input->data, input->predictor_names.items[j]);
        if (input->predictor_columns[j] == SIZE_MAX) goto done;
      }
    }
    rows = calloc(taxa, sizeof(*rows));
    if (!rows) { status = CRPX_ERROR_ALLOCATION; goto done; }
    for (size_t i = 0; i < taxa; ++i) {
      const char *name = input->data.row[i + 1][taxon];
      if (!*name) { fprintf(stderr, "Empty metadata taxon\n"); goto done; }
      rows[i] = (named_row){ name, i + 1 };
    }
    qsort(rows, taxa, sizeof(*rows), compare_rows);
    for (size_t i = 1; i < taxa; ++i) if (!strcmp(rows[i - 1].name, rows[i].name)) {
      fprintf(stderr, "Duplicate metadata taxon: %s\n", rows[i].name); goto done;
    }
  }

  if (opt->method == BT_METHOD_UPGMA) status = infer_tree(input, opt, taxon);
  else {
    char *text = read_text(opt->tree);
    if (!text) { status = CRPX_ERROR_IO; goto done; }
    size_t offset = 0;
    status = bt_tree_read(text, cli_log, &input->diagnostics, &input->tree, &offset);
    free(text);
    if (status != CRPX_OK) fprintf(stderr, "Tree reading/rooting failed (Newick offset %zu)\n", offset);
  }
  if (status != CRPX_OK) goto done;
  if (opt->midpoint) status = transform_tree(&input->tree, BT_METHOD_MIDPOINT, NULL, &input->diagnostics);
  if (status == CRPX_OK && opt->extend)
    status = transform_tree(&input->tree, BT_METHOD_EXTEND_TIPS, &input->added, &input->diagnostics);
  if (status != CRPX_OK) goto done;
  status = bt_context_create_with_logger(input->tree, cli_log, &input->diagnostics, &input->context);
  if (status != CRPX_OK) goto done;

  bt_request request;
  (void)bt_request_init(&request, sizeof(request), BT_METHOD_INSPECT);
  status = bt_run(input->context, &request, &inspection);
  if (status == CRPX_OK) input->info = *(const bt_tree_info *)bt_result_data(inspection, BT_METHOD_INSPECT);
  else if (opt->method == BT_METHOD_PARSIMONY &&
           (status == CRPX_ERROR_NOT_FOUND || status == CRPX_ERROR_INVALID_ARGUMENT)) {
    /* Parsimony ignores edge lengths, but the fit still needs a valid topology. */
    status = crpx_tree_validate(input->tree);
    input->info = (bt_tree_info){ crpx_tree_node_count(input->tree), crpx_tree_leaf_count(input->tree),
      NAN, NAN, false };
  }
  if (status != CRPX_OK) goto done;
  for (size_t i = 0; i < input->info.nodes; ++i) {
    const char *label = crpx_tree_label(input->tree, (crpx_node_id)i);
    if (label && strpbrk(label, "\t\r\n")) {
      fprintf(stderr, "TSV output requires labels without tabs or newlines\n");
      status = CRPX_ERROR_INVALID_ARGUMENT; goto done;
    }
  }
  if (opt->regimes) {
    status = load_regimes(input, opt->regimes);
    if (status != CRPX_OK) goto done;
  }
  if (!fit) goto done;
  if (!opt->allow_missing && taxa != input->info.tips) {
    fprintf(stderr, "Metadata and tree need exactly the same taxa; use --missing estimate for omitted tips\n");
    status = CRPX_ERROR_INVALID_ARGUMENT; goto done;
  }

  matched = calloc(input->data.rows, 1);
  input->tip_rows = calloc(input->info.nodes, sizeof(*input->tip_rows));
  if (!input->tip_rows || !matched) { status = CRPX_ERROR_ALLOCATION; goto done; }
  status = CRPX_ERROR_INVALID_ARGUMENT;
  for (size_t i = 0; i < input->info.nodes; ++i) {
    crpx_node_id node = (crpx_node_id)i;
    if (crpx_tree_first_child(input->tree, node) != CRPX_NODE_NONE) continue;
    const char *name = crpx_tree_label(input->tree, node);
    if (!name || !*name) { fprintf(stderr, "Named tree tips required\n"); goto done; }
    named_row key = { name, 0 };
    const named_row *entry = bsearch(&key, rows, taxa, sizeof(*rows), compare_rows);
    if (!entry) {
      if (opt->allow_missing) continue;
      fprintf(stderr, "Missing metadata taxon: %s\n", name); goto done;
    }
    if (matched[entry->row]) { fprintf(stderr, "Duplicate tree tip: %s\n", name); goto done; }
    input->tip_rows[i] = entry->row;
    matched[entry->row] = 1;
  }
  for (size_t row = 1; row <= taxa; ++row) if (!matched[row]) {
    fprintf(stderr, "Metadata taxon absent from tree: %s\n", input->data.row[row][taxon]); goto done;
  }
  status = CRPX_OK;
 done:
  bt_result_free(inspection);
  free(matched);
  free(rows);
  return status;
}

typedef struct {
  double *values, *predictors;
  size_t *states;
  char **labels;
  size_t alphabet, allocated_labels, observed_tips, used_tips;
  unsigned char *observed, *used;
} cli_trait;

static void trait_free(cli_trait *trait)
{
  free(trait->values); free(trait->predictors); free(trait->states);
  free(trait->observed); free(trait->used);
  for (size_t i = 0; i < trait->allocated_labels; ++i) free(trait->labels[i]);
  free(trait->labels);
}

static crpx_status build_alphabet(const cli_inputs *input, const options *opt, size_t column_id, cli_trait *trait)
{
  if (opt->states) {
    trait->alphabet = opt->states;
    trait->labels = calloc(trait->alphabet, sizeof(*trait->labels));
    if (!trait->labels) return CRPX_ERROR_ALLOCATION;
    for (size_t s = 0; s < trait->alphabet; ++s) {
      trait->labels[s] = malloc(32);
      if (!trait->labels[s]) return CRPX_ERROR_ALLOCATION;
      ++trait->allocated_labels;
      snprintf(trait->labels[s], 32, "%zu", s);
    }
  } else {
    trait->labels = calloc(input->data.rows - 1, sizeof(*trait->labels));
    if (!trait->labels) return CRPX_ERROR_ALLOCATION;
    size_t observed = 0;
    for (size_t row = 1; row < input->data.rows; ++row) {
      char *value = input->data.row[row][column_id];
      if (!unknown(value)) trait->labels[observed++] = value;
    }
    qsort(trait->labels, observed, sizeof(*trait->labels), compare_strings);
    for (size_t s = 0; s < observed; ++s)
      if (!trait->alphabet || strcmp(trait->labels[trait->alphabet - 1], trait->labels[s]))
        trait->labels[trait->alphabet++] = trait->labels[s];
  }
  if (!trait->alphabet || (opt->method == BT_METHOD_DISCRETE && trait->alphabet < 2)) {
    fprintf(stderr, "Need observed classes (>=2 for CTMC), or explicit integer --states K\n");
    return CRPX_ERROR_INVALID_ARGUMENT;
  }
  return CRPX_OK;
}

static crpx_status trait_load(const cli_inputs *input, const options *opt, cli_trait *trait)
{
  size_t column_id = column(&input->data, opt->trait), n = input->info.nodes, width = input->predictor_names.count;
  if (column_id == SIZE_MAX) return CRPX_ERROR_INVALID_ARGUMENT;
  bool labelled = opt->method == BT_METHOD_DISCRETE || opt->method == BT_METHOD_PARSIMONY;
  bool signal = opt->method == BT_METHOD_SIGNAL_D || opt->method == BT_METHOD_SIGNAL_DISPERSION;
  bool binary_or_labelled = signal || labelled;
  if (labelled) {
    crpx_status status = build_alphabet(input, opt, column_id, trait);
    if (status != CRPX_OK) return status;
  }
  trait->observed = calloc(n, 1);
  trait->used = calloc(n, 1);
  if (width > SIZE_MAX / n / sizeof(double) || n > SIZE_MAX / sizeof(double) || n > SIZE_MAX / sizeof(size_t))
    return CRPX_ERROR_OVERFLOW;
  if (binary_or_labelled) trait->states = malloc(n * sizeof(*trait->states));
  else trait->values = malloc(n * sizeof(*trait->values));
  if (width) trait->predictors = malloc(n * width * sizeof(*trait->predictors));
  if (!trait->observed || !trait->used || (binary_or_labelled ? !trait->states : !trait->values) ||
      (width && !trait->predictors)) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < n; ++i) {
    if (binary_or_labelled) trait->states[i] = SIZE_MAX;
    else trait->values[i] = NAN;
    for (size_t j = 0; j < width; ++j) trait->predictors[i * width + j] = NAN;
    size_t row = input->tip_rows[i];
    if (!row) continue;
    char *value = input->data.row[row][column_id];
    const char *taxon = crpx_tree_label(input->tree, (crpx_node_id)i);
    if (binary_or_labelled) {
      if (unknown(value) && !signal) continue;
      if (signal || opt->states) {
        size_t count = signal ? 2 : trait->alphabet;
        if (!integer(value, &trait->states[i]) || trait->states[i] >= count) {
          fprintf(stderr, "State for %s must be in 0..%zu\n", taxon, count - 1);
          return CRPX_ERROR_INVALID_ARGUMENT;
        }
      } else {
        char **item = bsearch(&value, trait->labels, trait->alphabet, sizeof(*trait->labels), compare_strings);
        if (!item) return CRPX_ERROR_INVALID_ARGUMENT;
        trait->states[i] = (size_t)(item - trait->labels);
      }
      trait->observed[i] = 1;
    } else {
      if (number(value, &trait->values[i])) trait->observed[i] = 1;
      else if (!unknown(value) || !opt->allow_missing) {
        fprintf(stderr, "Finite continuous observation required for %s; use --missing estimate for unknowns\n", taxon);
        return CRPX_ERROR_INVALID_ARGUMENT;
      }
    }
    trait->used[i] = trait->observed[i];
    for (size_t j = 0; j < width; ++j) {
      const char *x = input->data.row[row][input->predictor_columns[j]];
      if (unknown(x) && opt->allow_missing) trait->used[i] = 0;
      else if (!number(x, &trait->predictors[i * width + j])) {
        fprintf(stderr, "Finite predictor required for %s; use --missing estimate for unknowns\n", taxon);
        return CRPX_ERROR_INVALID_ARGUMENT;
      }
    }
    /* Comparisons use the same complete cases even when a candidate has no predictors. */
    if (opt->compare && !trait->used[i]) trait->values[i] = NAN;
    trait->observed_tips += trait->observed[i];
    trait->used_tips += trait->used[i];
  }
  return CRPX_OK;
}

static bool close_output(FILE *stream, FILE *fallback)
{
  bool ok = !ferror(stream);
  return output_close(stream, fallback) && ok;
}

static FILE *write_summary(const cli_inputs *input, const options *opt, const cli_trait *trait)
{
  FILE *stream = output_open(opt->prefix, ".summary.tsv", stderr);
  if (!stream) return NULL;
  const bt_tree_info *info = &input->info;
  fprintf(stream, "metric\tvalue\nversion\t%s\nmethod\t%s\nnodes\t%zu\ntips\t%zu\nultrametric\t%s\n"
    "minimum_tip_depth\t%.17g\nmaximum_tip_depth\t%.17g\nmidpoint_requested\t%d\nterminal_extension\t%.17g\n",
    bt_version(), opt->command, info->nodes, info->tips,
    isfinite(info->maximum_tip_depth) ? (info->ultrametric ? "1" : "0") : "NA",
    info->minimum_tip_depth, info->maximum_tip_depth, opt->midpoint, input->added);
  if (trait) {
    fprintf(stream, "trait\t%s\nmissing_policy\t%s\nobserved_tips\t%zu\nmissing_tips\t%zu\nused_tips\t%zu\n",
      opt->trait, opt->allow_missing ? "estimate" : "error", trait->observed_tips,
      info->tips - trait->observed_tips, trait->used_tips);
    for (size_t s = 0; s < trait->alphabet; ++s) fprintf(stream, "state_%zu\t%s\n", s, trait->labels[s]);
  }
  return stream;
}

static bool write_pic(const bt_pic_result *fit, const options *opt)
{
  FILE *stream = output_open(opt->prefix, ".contrasts.tsv", stdout);
  if (!stream) return false;
  fputs("node_id\tstandardised_contrast\tcontrast_variance\n", stream);
  for (size_t i = 0; i < fit->count; ++i)
    fprintf(stream, "%u\t%.17g\t%.17g\n", fit->node[i], fit->contrast[i], fit->variance[i]);
  return close_output(stream, stdout);
}

static bool write_coefficients(const bt_pgls_result *fit, const bt_lambda_result *lambda,
                               const column_list *names, const options *opt)
{
  FILE *stream = output_open(opt->prefix, ".coefficients.tsv", stdout);
  if (!stream) return false;
  fputs("parameter\tcoefficient\tstandard_error", stream);
  if (lambda) fputs("\tt_score\tp_value", stream);
  fputc('\n', stream);
  for (size_t j = 0; j < fit->parameters; ++j) {
    fprintf(stream, "%s\t%.17g\t%.17g", j ? names->items[j - 1] : "intercept",
      fit->coefficients[j], fit->standard_errors[j]);
    if (lambda) fprintf(stream, "\t%.17g\t%.17g", lambda->t_scores[j], lambda->coefficient_p_values[j]);
    fputc('\n', stream);
  }
  return close_output(stream, stdout);
}

static bool write_samples(const bt_signal_result *fit, const options *opt)
{
  FILE *stream = output_open(opt->prefix, ".simulations.tsv", stdout);
  if (!stream) return false;
  fputs("replicate\trandom_score\tbrownian_score\n", stream);
  for (size_t i = 0; i < fit->simulations; ++i)
    fprintf(stream, "%zu\t%.17g\t%.17g\n", i + 1, fit->random_scores[i], fit->brownian_scores[i]);
  return close_output(stream, stdout);
}

static bool write_shifts(const bt_shiva_result *fit, const crpx_tree *tree, const options *opt)
{
  FILE *stream = output_open(opt->prefix, ".shifts.tsv", stdout);
  if (!stream) return false;
  fputs("node_id\toptimum_shift\tvariance_shift\tedge_optimum\tedge_variance\n", stream);
  for (size_t i = 0; i < fit->nodes; ++i) if (i != crpx_tree_root(tree))
    fprintf(stream, "%zu\t%.17g\t%.17g\t%.17g\t%.17g\n", i, fit->optimum_shift[i],
      fit->variance_shift[i], fit->edge_optimum[i], fit->edge_variance[i]);
  return close_output(stream, stdout);
}

static bool write_fit(const cli_inputs *input, const options *opt, const cli_trait *trait, const bt_result *result)
{
  bt_method method = opt->method;
  const void *fit = bt_result_data(result, method);
  const bt_brownian_result *bm = method == BT_METHOD_BROWNIAN ? fit : NULL;
  const bt_gaussian_result *gaussian = (method_options(method) & CLI_GAUSSIAN) ? fit : NULL;
  const bt_discrete_result *disc = method == BT_METHOD_DISCRETE ? fit : NULL;
  const bt_parsimony_result *pars = method == BT_METHOD_PARSIMONY ? fit : NULL;
  const bt_pic_result *pic = method == BT_METHOD_PIC ? fit : NULL;
  const bt_lambda_result *lambda = method == BT_METHOD_PGLS_LAMBDA || method == BT_METHOD_PGLS_ASSOCIATION ? fit : NULL;
  const bt_pgls_result *gls = method == BT_METHOD_PGLS ? fit : lambda ? &lambda->fit : NULL;
  const bt_signal_result *signal = method == BT_METHOD_SIGNAL_D ? fit : NULL;
  const bt_shiva_result *shiva = method == BT_METHOD_SHIVA ? fit : NULL;
  const double *means = bm ? bm->mean : gaussian ? gaussian->mean : NULL;
  const double *variance = bm ? bm->variance : gaussian ? gaussian->variance : NULL;
  if (!write_nodes(input->tree, opt, means, variance, disc, pars, trait->labels,
                   trait->alphabet, trait->observed, trait->used)) return false;
  if (opt->prefix && !write_tree(input->tree, opt->prefix)) return false;

  FILE *summary = write_summary(input, opt, trait);
  if (!summary) return false;
  if (bm) fprintf(summary, "root_mean\t%.17g\nsigma2_ml\t%.17g\nlog_likelihood\t%.17g\n",
                  bm->root_mean, bm->sigma2, bm->log_likelihood);
  if (gaussian) fprintf(summary, "root_mean\t%.17g\noptimum\t%.17g\nalpha\t%.17g\ndecay\t%.17g\n"
    "sigma2\t%.17g\nlikelihood_sigma2\t%.17g\nlog_likelihood\t%.17g\nparameters\t%zu\npeak_time\t%.17g\nflags\t%u\n",
    gaussian->root, gaussian->optimum, gaussian->alpha, gaussian->decay, gaussian->sigma2,
    gaussian->likelihood_sigma2, gaussian->log_likelihood, gaussian->parameters, gaussian->peak_time, gaussian->flags);
  if (disc) fprintf(summary, "rate\t%.17g\nrate_fitted\t%d\nlog_likelihood\t%.17g\n",
                    disc->rate, opt->fit_rate, disc->log_likelihood);
  if (pars) fprintf(summary, "parsimony_score\t%.17g\nordered\t%d\n", pars->score, opt->ordered);
  if (gls) fprintf(summary, "sigma2_ml\t%.17g\nlog_likelihood\t%.17g\n", gls->sigma2, gls->log_likelihood);
  if (lambda) fprintf(summary, "lambda\t%.17g\nlambda_fitted\t%d\nflags\t%u\n",
                      lambda->lambda, !!isnan(opt->lambda), lambda->flags);
  if (pic) fprintf(summary, "contrasts\t%zu\n", pic->count);
  if (method == BT_METHOD_SIGNAL_DISPERSION || method == BT_METHOD_SIGNAL_SQUARED)
    fprintf(summary, "observed_score\t%.17g\n", *(const double *)fit);
  if (method >= BT_METHOD_SCOARY && method <= BT_METHOD_SIMPHYNI) {
    const bt_pair_score *pair = fit;
    fprintf(summary, "score\t%.17g\nsigned_score\t%.17g\npairs\t%zu\nsupporting_minimum\t%zu\n"
      "supporting_maximum\t%zu\nprevalence\t%.17g\n", pair->score, pair->signed_score,
      pair->pairs, pair->supporting_minimum, pair->supporting_maximum, pair->prevalence);
  }
  if (method == BT_METHOD_PGLS_ASSOCIATION) fprintf(summary, "score\t%.17g\n", lambda->t_scores[1]);
  if (method == BT_METHOD_PHYLO_LOGISTIC) {
    const bt_logistic_result *logistic = fit;
    fprintf(summary, "score\t%.17g\nlog_penalised_likelihood\t%.17g\niterations\t%zu\n",
      logistic->score, logistic->log_penalised_likelihood, logistic->iterations);
    for (size_t j = 0; j < logistic->parameters; ++j)
      fprintf(summary, "coefficient_%zu\t%.17g\n", j, logistic->coefficients[j]);
  }
  if (method == BT_METHOD_PAGEL_BINARY) {
    const bt_pagel_result *pagel = fit;
    fprintf(summary, "score\t%.17g\nindependent_log_likelihood\t%.17g\ndependent_log_likelihood\t%.17g\nflags\t%u\n",
      pagel->score, pagel->independent_log_likelihood, pagel->dependent_log_likelihood, pagel->flags);
    for (size_t j = 0; j < 8; ++j) fprintf(summary, "independent_rate_%zu\t%.17g\ndependent_rate_%zu\t%.17g\n",
      j, pagel->independent_rates[j], j, pagel->dependent_rates[j]);
  }
  if (method == BT_METHOD_BINARY_FIT || method == BT_METHOD_SIMPHYNI_FIT) {
    const bt_binary_model *binary = fit;
    fprintf(summary, "gain\t%.17g\nloss\t%.17g\nroot_probability\t%.17g\nlog_likelihood\t%.17g\nflags\t%u\n",
      binary->gain, binary->loss, binary->root_probability, binary->log_likelihood, binary->flags);
  }
  if (signal) fprintf(summary, "d\t%.17g\nones\t%zu\nobserved_score\t%.17g\nmean_random\t%.17g\n"
    "mean_brownian\t%.17g\nrandom_p_score\t%.17g\nbrownian_p_score\t%.17g\nsimulations\t%zu\nseed\t%" PRIu64 "\n",
    signal->d, signal->ones, signal->observed, signal->mean_random, signal->mean_brownian,
    signal->random_p_score, signal->brownian_p_score, signal->simulations, signal->seed);
  if (shiva) fprintf(summary, "alpha\t%.17g\nroot_mean\t%.17g\nsigma2_ml\t%.17g\nlog_likelihood\t%.17g\n"
    "bic\t%.17g\nparameters\t%zu\niterations\t%zu\noptimum_penalty\t%.17g\nvariance_penalty\t%.17g\nflags\t%u\n",
    shiva->alpha, shiva->root_mean, shiva->sigma2, shiva->log_likelihood, shiva->bic, shiva->parameters,
    shiva->iterations, shiva->optimum_penalty, shiva->variance_penalty, shiva->flags);
  return close_output(summary, stderr) && (!pic || write_pic(pic, opt)) &&
    (!gls || write_coefficients(gls, lambda, &input->predictor_names, opt)) &&
    (!signal || !opt->keep_samples || write_samples(signal, opt)) && (!shiva || write_shifts(shiva, input->tree, opt));
}

static crpx_status compare_fits(const cli_inputs *input, const options *opt, const cli_trait *trait,
                                const bt_method *models, size_t count)
{
  bt_request requests[BT_METHOD_COUNT];
  bt_comparison_entry results[BT_METHOD_COUNT];
  for (size_t i = 0; i < count; ++i) {
    bt_request *request = &requests[i];
    request_options(request, models[i], opt, input->edge_optimum, input->edge_rate);
    request->values = trait->values;
    request->value_count = input->info.nodes;
    request->predictors = trait->predictors;
    request->predictor_count = input->predictor_names.count;
  }
  crpx_status status = bt_compare(input->context, requests, count, results);
  if (status != CRPX_OK) return status;
  FILE *stream = output_open(opt->prefix, ".comparison.tsv", stdout);
  if (!stream) return CRPX_ERROR_IO;
  fputs("model\ttips\tparameters\tlog_likelihood\taic\taicc\tflags\n", stream);
  for (size_t i = 0; i < count; ++i) {
    const bt_comparison_entry *fit = &results[i];
    fprintf(stream, "%s\t%zu\t%zu\t%.17g\t%.17g\t", bt_method_name(fit->method), fit->tips, fit->parameters,
      fit->log_likelihood, fit->aic);
    if (isnan(fit->aicc)) fputs("NA", stream);
    else fprintf(stream, "%.17g", fit->aicc);
    fprintf(stream, "\t%u\n", fit->flags);
  }
  if (!close_output(stream, stdout)) return CRPX_ERROR_IO;
  if (opt->prefix && (!write_tree(input->tree, opt->prefix) ||
      !write_nodes(input->tree, opt, NULL, NULL, NULL, NULL, NULL, 0, trait->observed, trait->used)))
    return CRPX_ERROR_IO;
  FILE *summary = write_summary(input, opt, trait);
  return summary && close_output(summary, stderr) ? CRPX_OK : CRPX_ERROR_IO;
}

static crpx_status run_trait(const cli_inputs *input, const options *opt, const bt_method *models, size_t count)
{
  cli_trait trait = {0};
  bt_result *result = NULL;
  crpx_status status = trait_load(input, opt, &trait);
  if (status != CRPX_OK) goto done;
  if (opt->compare) status = compare_fits(input, opt, &trait, models, count);
  else {
    bt_request request;
    request_options(&request, opt->method, opt, input->edge_optimum, input->edge_rate);
    request.values = trait.values;
    request.value_count = trait.values ? input->info.nodes : 0;
    request.predictors = trait.predictors;
    request.predictor_count = input->predictor_names.count;
    request.states = trait.states;
    request.state_count = trait.states ? input->info.nodes : 0;
    request.alphabet = trait.alphabet;
    status = bt_run(input->context, &request, &result);
    if (status == CRPX_OK && !write_fit(input, opt, &trait, result)) status = CRPX_ERROR_IO;
  }
 done:
  bt_result_free(result);
  trait_free(&trait);
  return status;
}

static void report(cli_diagnostics *diagnostics, crpx_status status)
{
  /* Library failures have already reached the sink. Report CLI failures here. */
  if (status != CRPX_OK && !diagnostics->error_reported)
    cli_log(BT_LOG_ERROR, crpx_status_string(status), diagnostics);
  diagnostics->error_reported = false;
}

static int run_batch(cli_inputs *input, const options *opt, const column_list *traits,
                     const bt_method *models, size_t count)
{
  size_t length = strlen(opt->prefix);
  if (length > SIZE_MAX - 40) return 1;
  char *prefix = malloc(length + 40);
  if (!prefix) return 1;
  FILE *manifest = output_open(opt->prefix, ".traits.tsv", stderr);
  if (!manifest) { free(prefix); return 1; }
  fputs("trait\tprefix\tstatus\n", manifest);
  options next = *opt;
  next.prefix = prefix;
  int result = 0;
  for (size_t i = 0; i < traits->count; ++i) {
    snprintf(prefix, length + 40, "%s.trait%zu", opt->prefix, i + 1);
    next.trait = traits->items[i];
    crpx_status status = run_trait(input, &next, models, count);
    report(&input->diagnostics, status);
    fprintf(manifest, "%s\t%s\t%s\n", next.trait, prefix, status == CRPX_OK ? "ok" : "error");
    if (status != CRPX_OK) result = 1;
  }
  if (!close_output(manifest, stderr)) result = 1;
  free(prefix);
  return result;
}

static int run_cli(int argc, char **argv)
{
  options opt = { .trait = "value", .rate = 1, .lambda = NAN,
    .gaussian = { .alpha = NAN, .decay = NAN, .root = NAN, .optimum = NAN },
    .shiva = { .alpha = NAN, .optimum_penalty = NAN, .variance_penalty = NAN } };
  if (argc < 2 || !strcmp(argv[1], "--help") || !strcmp(argv[1], "-h")) { usage(stdout); return argc < 2 ? 2 : 0; }
  if (!strcmp(argv[1], "--version")) { puts(bt_version()); return 0; }
  opt.command = argv[1];
  if (!strcmp(opt.command, "methods")) {
    if (argc != 2) { usage(stderr); return 2; }
    puts("method\tcli_command");
    for (bt_method method = 0; method < BT_METHOD_COUNT; ++method) {
      const char *name = bt_method_name(method);
      if (name) printf("%s\t%s\n", name, method_options(method) ? name : "library");
    }
    return 0;
  }
  opt.prepare = !strcmp(opt.command, "prepare");
  opt.compare = !strcmp(opt.command, "compare");
  opt.method = BT_METHOD_COUNT;
  if (!opt.prepare && !opt.compare &&
      (bt_method_lookup(opt.command, &opt.method) != CRPX_OK || !method_options(opt.method))) {
    fprintf(stderr, "Unknown CLI command: %s (see obuina methods)\n", opt.command); return 2;
  }
  bool explicit_trait = false;
  for (int i = 2; i < argc; ++i) {
    const char *arg = argv[i];
    if (!strcmp(arg, "--fit-rate")) opt.fit_rate = true;
    else if (!strcmp(arg, "--ordered")) opt.ordered = true;
    else if (!strcmp(arg, "--midpoint")) opt.midpoint = true;
    else if (!strcmp(arg, "--extend-tips")) opt.extend = true;
    else if (!strcmp(arg, "--stationary-root")) opt.gaussian.stationary_root = true;
    else if (!strcmp(arg, "--keep-samples")) opt.keep_samples = true;
    else if (!strcmp(arg, "--help")) { usage(stdout); return 0; }
    else {
      if (++i >= argc) { fprintf(stderr, "Missing value for %s\n", arg); return 2; }
      const char *value = argv[i];
      if (!strcmp(arg, "--tree")) opt.tree = value;
      else if (!strcmp(arg, "--data")) opt.data = value;
      else if (!strcmp(arg, "--trait")) { opt.trait = value; explicit_trait = true; }
      else if (!strcmp(arg, "--traits")) opt.traits = value;
      else if (!strcmp(arg, "--predictor") || !strcmp(arg, "--predictors")) opt.predictor = value;
      else if (!strcmp(arg, "--prefix")) opt.prefix = value;
      else if (!strcmp(arg, "--models")) opt.models = value;
      else if (!strcmp(arg, "--regimes")) opt.regimes = value;
      else if (!strcmp(arg, "--missing") && !strcmp(value, "estimate")) opt.allow_missing = true;
      else if (!strcmp(arg, "--missing") && !strcmp(value, "error")) opt.allow_missing = false;
      else if (!strcmp(arg, "--states") && integer(value, &opt.states) && opt.states) {}
      else if (!strcmp(arg, "--rate") && number(value, &opt.rate) && opt.rate > 0) {}
      else if (!strcmp(arg, "--lambda") && number(value, &opt.lambda) && opt.lambda >= 0 && opt.lambda <= 1) {}
      else if (!strcmp(arg, "--alpha") && number(value, &opt.gaussian.alpha) && opt.gaussian.alpha >= 0)
        opt.shiva.alpha = opt.gaussian.alpha;
      else if (!strcmp(arg, "--decay") && number(value, &opt.gaussian.decay) && opt.gaussian.decay >= 0) {}
      else if (!strcmp(arg, "--root-state") && number(value, &opt.gaussian.root)) {}
      else if (!strcmp(arg, "--optimum") && number(value, &opt.gaussian.optimum)) {}
      else if (!strcmp(arg, "--simulations") && integer(value, &opt.simulations) && opt.simulations) {}
      else if (!strcmp(arg, "--seed") && unsigned_number(value, &opt.seed)) opt.seed_set = true;
      else if (!strcmp(arg, "--optimum-penalty") && number(value, &opt.shiva.optimum_penalty) &&
               opt.shiva.optimum_penalty >= 0) {}
      else if (!strcmp(arg, "--variance-penalty") && number(value, &opt.shiva.variance_penalty) &&
               opt.shiva.variance_penalty >= 0) {}
      else if (!strcmp(arg, "--max-iterations") && integer(value, &opt.shiva.max_iterations) &&
               opt.shiva.max_iterations) {}
      else { fprintf(stderr, "Invalid option or value: %s %s\n", arg, value); return 2; }
    }
  }
  if (opt.traits && explicit_trait) { fprintf(stderr, "Choose either --trait or --traits\n"); return 2; }
  if (opt.method == BT_METHOD_MIDPOINT) opt.midpoint = true;
  if (opt.method == BT_METHOD_EXTEND_TIPS) opt.extend = true;
  bool infer = opt.method == BT_METHOD_UPGMA, inspect = opt.method == BT_METHOD_INSPECT;
  bool tree_only = opt.prepare || opt.method == BT_METHOD_MIDPOINT || opt.method == BT_METHOD_EXTEND_TIPS || infer;
  bool fit = !tree_only && !inspect;
  bt_method models[BT_METHOD_COUNT] = { opt.method };
  size_t model_count = 1;
  unsigned supported = method_options(opt.method);
  if (opt.compare) {
    column_list requested;
    if (!list_parse(opt.models, &requested)) { usage(stderr); return 2; }
    model_count = requested.count;
    bool valid = model_count >= 2 && model_count <= BT_METHOD_COUNT;
    for (size_t i = 0; valid && i < model_count; ++i) {
      if (bt_method_lookup(requested.items[i], &models[i]) != CRPX_OK) { valid = false; break; }
      unsigned candidate_options = method_options(models[i]);
      valid = (candidate_options & CLI_COMPARE) != 0;
      supported |= candidate_options;
    }
    list_free(&requested);
    if (!valid) { fprintf(stderr, "Use --models with at least two distinct Gaussian likelihood methods\n"); return 2; }
  }
  bool disc = opt.method == BT_METHOD_DISCRETE, pars = opt.method == BT_METHOD_PARSIMONY;
  bool signal = opt.method == BT_METHOD_SIGNAL_D, shiva = opt.method == BT_METHOD_SHIVA;
  bool association_fit = opt.method == BT_METHOD_PHYLO_LOGISTIC || opt.method == BT_METHOD_PAGEL_BINARY ||
                         opt.method == BT_METHOD_BINARY_FIT || opt.method == BT_METHOD_SIMPHYNI_FIT;
  bool has_regimes = (supported & CLI_REGIMES) != 0;
  if ((!infer && !opt.tree) || ((fit || infer) && !opt.data) || (opt.models && !opt.compare)
      || (opt.traits && (!fit || !opt.prefix)) || ((supported & CLI_REQUIRE_PREDICTORS) && !opt.predictor)
      || (opt.predictor && !(supported & CLI_PREDICTORS))
      || (opt.ordered && (!pars || !opt.states)) || (opt.fit_rate && !disc) || (disc && opt.states == 1)
      || (opt.states && !(disc || pars)) || (isfinite(opt.lambda) && !(supported & CLI_LAMBDA))
      || (opt.keep_samples && !opt.prefix) || ((opt.simulations || opt.seed_set || opt.keep_samples) && !signal)
      || (signal && opt.allow_missing)
      || ((isfinite(opt.shiva.optimum_penalty) || isfinite(opt.shiva.variance_penalty)) && !shiva)
      || (opt.shiva.max_iterations && !shiva && !association_fit)
      || (opt.gaussian.stationary_root && !(supported & CLI_STATIONARY_ROOT))
      || (isfinite(opt.gaussian.optimum) && !(supported & CLI_OPTIMUM))
      || (isfinite(opt.gaussian.root) && !(supported & CLI_GAUSSIAN))
      || (isfinite(opt.gaussian.alpha) && !(supported & CLI_ALPHA))
      || (isfinite(opt.gaussian.decay) && !(supported & CLI_DECAY))
      || (!!opt.regimes != has_regimes) || (opt.regimes && opt.midpoint)) {
    usage(stderr); return 2;
  }
  column_list traits = {0};
  if (opt.traits && !list_parse(opt.traits, &traits)) return 2;
  cli_inputs input = { .diagnostics.runtime = crpx_global_init(1, "info") };
  crpx_status status = inputs_load(&input, &opt, fit);
  int result = 1;
  if (status == CRPX_OK) {
    if (opt.traits) result = run_batch(&input, &opt, &traits, models, model_count);
    else {
      if (fit) status = run_trait(&input, &opt, models, model_count);
      else if (!(tree_only ? write_tree(input.tree, opt.prefix) :
                  write_nodes(input.tree, &opt, NULL, NULL, NULL, NULL, NULL, 0, NULL, NULL))) status = CRPX_ERROR_IO;
      else {
        if (inspect && opt.prefix && !write_tree(input.tree, opt.prefix)) status = CRPX_ERROR_IO;
        FILE *summary = status == CRPX_OK ? write_summary(&input, &opt, NULL) : NULL;
        if (!summary || !close_output(summary, stderr)) status = CRPX_ERROR_IO;
      }
      if (status == CRPX_OK) result = 0;
    }
  }
  report(&input.diagnostics, status);
  inputs_free(&input);
  list_free(&traits);
  return result;
}

int main(int argc, char **argv) { return run_cli(argc, argv); }
