# Obuina
The name comes from a Brazilian tree, the [Brazilian rosewood](https://en.wikipedia.org/wiki/Dalbergia_nigra).

Obuina is a C17 library and command-line tool for ancestral state reconstruction (ASR) and phylogenetic comparative methods (PCM). It models numerical measurements, categorical classes and ordered states along a supplied tree. Taxa can represent species, samples or other entities with a defensible shared branching history; sequence data are optional.

Obuina uses [Curupixa](https://github.com/leomrtns/curupixa) for tree and numerical routines. Every method is available through the common C request interface. The [method catalogue](docs/index.md) lists the models, what they need and how to call them.
## Build and test
From this directory, with a C compiler, CMake ≥3.16 and the sibling `../curupixa` source available:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
(cd build && ctest --output-on-failure)
```

Set `-DBT_CURUPIXA_SOURCE_DIR=/path/to/curupixa` if the source is elsewhere. The [Curupixa adoption notes](docs/curupixa-issues.md) record the tested revision. On Linux, the build produces `build/libobuina.so` and `build/obuina`. R and Python are unnecessary for the native build and CLI. Python 3 enables the binding and its tests.

## Quick start
Run a Brownian reconstruction on the supplied tree and trait table. The output goes in the ignored `local/` directory.

```sh
mkdir -p local
build/obuina brownian --tree examples/tree.nwk --data examples/traits.tsv --prefix local/brownian
```

The [ASR and PCM tutorial](docs/asr-pcm-tutorial.md) introduces the worked examples. See [trees, traits and outputs](docs/inputs.md) for TSV columns, missing observations and the output files.
## C and Python APIs
The [library guide](docs/library.md) shows how to install and link the shared library, reuse one tree context and compare models from C. The [Python binding](python/obuina.py) uses standard-library `ctypes`.
## Validation
See the [validation report](validation/REPORT.md) for native tests and external comparisons.
## References and licence
The [methods reference](docs/methods.md) gives the model equations and citations.

SPDX licence: **GPL-3.0-or-later**, consistent with the linked curupixa dependency. See [LICENSE](LICENSE).
