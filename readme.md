# Obuina
The name comes from a Brazilian tree, the [Brazilian rosewood](https://en.wikipedia.org/wiki/Dalbergia_nigra).

Obuina is a C17 library and command-line tool for ancestral state reconstruction (ASR) and phylogenetic comparative methods (PCM). It models numerical measurements, categorical classes and ordered states along a supplied tree. Taxa can represent species, samples or other entities with a defensible shared branching history; sequence data are optional.

Obuina uses [Curupixa](https://github.com/leomrtns/curupixa) for tree and numerical routines. Every method is available through the common C request interface. The [method catalogue](docs/index.md) lists the models, what they need and how to call them.
## Build and test
You need a C17 compiler, CMake 3.16 or newer, Git and network access to GitHub. A plain clone is enough.
```sh
git clone https://github.com/leomrtns/obuina.git
cd obuina
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
(cd build && ctest --output-on-failure)
```
Each time you run `cmake -S . -B build`, CMake fetches Curupixa's current `main` into the build directory. Run that command again to pick up upstream fixes, then rebuild and retest. An ordinary incremental build uses the configured sources.

To work offline, test local Curupixa edits or reproduce a particular revision, configure with `-DBT_CURUPIXA_SOURCE_DIR=/path/to/curupixa`. CMake leaves that checkout untouched. Clear a previous override with `-DBT_CURUPIXA_SOURCE_DIR=` to resume automatic updates.

On Linux, the build produces `build/libobuina.so` and `build/obuina`. The library and CLI need neither Python nor R. Python 3 enables the binding and its tests.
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
The [validation report](validation/README.md) gives the results for Centrarchidae and BritishBirds, the exact source revisions and instructions for repeating the comparisons. Only the optional external comparisons need R.
## References and licence
The [methods reference](docs/methods.md) gives the model equations and citations.

Obuina is distributed under the [MIT licence](LICENSE). The installation includes [Curupixa's licence and third-party notices](https://github.com/leomrtns/curupixa/blob/main/docs/mit-transition.md). [Published research inputs](validation/evidence/README.md) retain their original terms.
<!-- SPDX-License-Identifier: MIT -->
