# Using the dynamic C library
For score-only association, reusable null generators and a shared simulation driver, see the [association C/Python tutorial](association.md). The [compiled C example](../examples/association.c) uses two scores on each randomisation through the same public interface.
## Rooted tree preparation
Python `Tree(newick, logger=...)` and the CLI use `bt_tree_read`: ordinary Newick keeps its supplied root, explicit rooted annotations are honoured, and explicit unrooted input is rooted by minimum root-to-tip variance with a warning. Without a Python logger, diagnostics appear as Python warnings. The [input guide](inputs.md#trees-rooting-and-branch-lengths) defines the algorithm, limitations and output annotations.

For an existing C tree, call `bt_tree_prepare_rooted(tree, log, user_data, &prepared)` before building node-indexed arrays. This returns an owned rooted copy; free it with `crpx_tree_free`. Already rooted inputs are cloned unchanged. Allocate and populate traits, edge regimes and histories using `prepared`, then create the analysis context, scorer or generator from that same tree. The original is never modified. Contexts and specialised numerical entry points require logical rootedness; they do not silently relocate the root beneath existing arrays. Tree-free statistical utilities are unaffected.

Preparation uses Curupixa's thread-local diagnostic facility, forwarding parser messages to the supplied callback and restoring the previous binding afterwards. Automatic rooting emits WARNING through that callback, or through the installed Curupixa diagnostic handler when no callback is supplied. Failures remain recoverable statuses. No successful root is fabricated when the rooting algorithm cannot run.

[Method catalogue](index.md) · [Public header](../include/obuina.h)

The C interface uses the same request lifecycle for all methods. The [common API example](../examples/common_api.c) runs a Gaussian comparison and Fritz and Purvis's D through one context. A context retains a snapshot of the tree and its Curupixa node IDs. A request supplies one method and its inputs. Set method-specific fields after calling `bt_request_init` with `sizeof(request)`. For Gaussian shape parameters or Pagel's λ, `NAN` requests estimation and a valid finite value fixes the parameter. The caller can free the original tree after creating the context if no further label-to-ID lookup is needed. Keep both the request arrays and the context alive through a call. The result owns its data and can be inspected independently of the request. The specialised `bt_*` functions remain available for existing callers.
## Build and link
From the Obuina checkout, run these commands with a C17 compiler, CMake 3.21 or newer and Curupixa 0.6.0. Curupixa’s pre-1.0 CMake packages require a matching minor version; rebuild Obuina when upgrading its shared-library ABI. The current Obuina calls remain compatible with the 0.6 API. The default build uses Git to track Curupixa's `main` branch. The same configure command also accepts a local source directory or an installed package. [Build modes](../readme.md#build-and-test)
```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_LIBDIR=lib
cmake --build build -j 4
cmake --install build --prefix "$PWD/stage"
```
Obuina builds a shared library. When it fetches Curupixa or builds a local checkout, it links Curupixa statically and installs its public tree declarations and notices under the same prefix. An installed or parent-provided Curupixa keeps its own static or shared linkage, headers and notices. If you install Obuina in that mode, consumers need a discoverable Curupixa CMake package or both Curupixa targets in their parent project.

The default installation needs neither R nor Python. Python 3 is used for the optional standard-library binding, examples and Python tests. On Linux, the installation above provides `stage/lib/libobuina.so`, `stage/include/obuina.h` and the CMake target below.
```cmake
find_package(obuina CONFIG REQUIRED)
add_executable(compare-traits compare-traits.c)
target_link_libraries(compare-traits PRIVATE obuina::obuina)
```
Configure the consumer with `-DCMAKE_PREFIX_PATH=/absolute/path/to/obuina/stage`. For an external Curupixa installed in a separate prefix, include both prefixes in `CMAKE_PREFIX_PATH`. With the bundled installation you can also save the program below as `compare-traits.c` and link it directly on Linux. Run the commands from the Obuina project directory.
```sh
cc -std=c17 -Wall -Wextra -Wpedantic -I stage/include \
  compare-traits.c -L stage/lib -Wl,-rpath,"$PWD/stage/lib" -lobuina -o compare-traits
./compare-traits
```
## Diagnostics and concurrent calls
`bt_context_create_with_logger(tree, callback, user_data, &context)` sends diagnostics from context creation, `bt_run` and `bt_compare` to the caller. The callback has the signature `void callback(bt_log_level level, const char *message, void *user_data)`. It receives INFO when phylogenetic D uses the fallback simulation count, WARNING for fit flags such as non-identifiability, and ERROR for a failed operation. Read the return status even when using a callback. Copy a message if you need it after the callback returns. `bt_context_create` uses the silent default.

When a context has a callback, Obuina temporarily installs a Curupixa error handler on the calling thread. It uses the upstream diagnostic to identify the source of a failed analysis and restores the caller’s previous handler before delivering messages. A recovered internal attempt can produce a Curupixa diagnostic, so Obuina sends an ERROR only when the operation returns a failure. The CLI displays analysis diagnostics through Curupixa’s runtime logger. [Curupixa error reporting](https://github.com/leomrtns/curupixa/blob/main/docs/core.md)

In Python, pass `logger=logging.getLogger("obuina").log` to `Tree(newick, logger=...)` or to the module-level `analyse(..., logger=...)` for methods that use no tree. A custom callable receives a Python `logging` level and a string. Python input validation and native failure statuses raise exceptions as usual.

A context holds an immutable tree snapshot. Analyses can share it across threads when their input arrays stay read-only and each call has its own output. The library gives each call its own mutable Curupixa workspaces and D simulations use two local random streams seeded by the request. A callback runs synchronously on the thread that made the call and may call the API again. Synchronise any shared state in the callback and let it return normally. Keep the callback data and shared inputs alive until every caller finishes. In Python, wait for all users of a `Tree` to finish before closing it.
## Prepare one trait and compare candidate models
This eight-taxon teaching example has unequal tip depths. The fitted response is the same for every request. When copying observations from a table, map taxon names to the Curupixa IDs of the matching terminal nodes. The positions below are filled by label to make that mapping explicit.
```c
#include <obuina.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
  const char *newick = "(((A:1,B:2):1,(C:2,D:3):1):1,((E:1,F:2):2,(G:3,H:2):1):1);";
  const char *labels = "ABCDEFGH";
  const double observed[] = {6.7, 5.7, 3.3, 4.1, 3.2, 1.7, 2.8, 3.6};
  const bt_method methods[] = {
    BT_METHOD_BROWNIAN, BT_METHOD_OU, BT_METHOD_EARLY_BURST, BT_METHOD_EHD
  };
  crpx_tree *tree = NULL;
  bt_context *context = NULL;
  bt_result *result = NULL;
  double *values = NULL;
  bt_request requests[4];
  bt_comparison_entry comparison[4];
  crpx_status status = crpx_tree_from_newick(newick, &tree, NULL);
  if (status != CRPX_OK) goto done;
  status = bt_context_create(tree, &context);
  if (status != CRPX_OK) goto done;

  size_t count = bt_context_node_count(context);
  values = malloc(count * sizeof(*values));
  if (!values) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t i = 0; i < count; ++i) {
    crpx_node_id node = (crpx_node_id)i;
    const char *label = crpx_tree_label(tree, node);
    const char *index = label && *label && label[1] == '\0' ? strchr(labels, *label) : NULL;
    values[i] = index && crpx_tree_first_child(tree, node) == CRPX_NODE_NONE
      ? observed[index - labels] : NAN;
  }
  for (size_t i = 0; i < 4; ++i) {
    status = bt_request_init(&requests[i], sizeof(requests[i]), methods[i]);
    if (status != CRPX_OK) goto done;
    requests[i].values = values;
    requests[i].value_count = count;
  }
  status = bt_compare(context, requests, 4, comparison);
  if (status != CRPX_OK) goto done;
  puts("method\ttips\tk\tlog-likelihood\tAIC\tAICc");
  for (size_t i = 0; i < 4; ++i) {
    const bt_comparison_entry *row = &comparison[i];
    printf("%s\t%zu\t%zu\t%.6f\t%.6f\t%.6f\n", bt_method_name(row->method),
      row->tips, row->parameters, row->log_likelihood, row->aic, row->aicc);
  }

  status = bt_run(context, &requests[1], &result);
  if (status == CRPX_OK) {
    const bt_gaussian_result *fit = bt_result_data(result, BT_METHOD_OU);
    printf("OU alpha: %.6g, fit flags: %u\n", fit->alpha, fit->flags);
  }
done:
  if (status != CRPX_OK) fprintf(stderr, "%s\n", bt_status_string(status));
  bt_result_free(result);
  bt_context_free(context);
  crpx_tree_free(tree);
  free(values);
  return status == CRPX_OK ? EXIT_SUCCESS : EXIT_FAILURE;
}
```
`bt_compare` fits all candidates again on the supplied context. The comparison entries report the observed tip count, parameter count, log likelihood and information criteria. AICc is `NAN` when the sample is too small for the correction. The separate `bt_run` call demonstrates access to fitted parameters and ancestral arrays. The borrowed payload must not be freed separately. A generated tree is a special case: `bt_result_take_tree` transfers ownership to the caller, which then uses `crpx_tree_free`.

For PGLS, `predictor_count` is the width of a node-major design matrix without the intercept. For categorical methods, a node-major vector of `size_t` states is paired with `state_count` and an explicit alphabet size. Some methods take no tree. Their request can be sent to `bt_run` with a null context. The [catalogue](index.md#method-catalogue) gives the right payload type for each method, including methods whose outputs are contrasts, state sets or simulated scores.
## Calling from Python
`Tree.analyse` maps labelled observations to node IDs and passes them to the common C interface. It copies returned values before freeing the native result. The [binding](../python/obuina.py) uses standard-library `ctypes`. To use a particular installation, export `OBUINA_LIBRARY` with its absolute library path and make the corresponding `obuina.py` importable.
```python
from obuina import Tree, methods

print(methods())
with Tree("((A:1,B:2):1,C:2);") as tree:
    fit = tree.analyse("brownian", {"A": 1.0, "B": 3.0, "C": 4.0})
    print(fit["root_mean"])
```
Use a separate tree per concurrent worker, or synchronise its mutation and destruction. The binding releases the GIL during C calls. To make an independent tree with the same topology and lengths, construct `Tree(tree.newick)`.
## Adding a method
The [dispatcher](../src/analysis.c) connects common requests to numerical implementations. The [CLI](../src/cli.c) and Python binding adapt input and output for that interface. To introduce a distinct operation, append a stable method ID. Put shared data in the request and use typed fields for method options. Register the result and its destructor together.

The [native common API tests](../tests/test_analysis.c) show how to exercise the dispatcher and ownership. Check analytic limiting cases when two models coincide. Use the [method catalogue](index.md#method-catalogue) to record the new inputs and the type of result. Include the new method in model comparison only for compatible likelihoods.
<!-- SPDX-License-Identifier: MIT -->
