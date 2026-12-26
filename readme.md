<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/logo-obuina-dark.svg">
  <img src="assets/logo-obuina.svg" height="170" align="right" alt="Obuina: stylised bamboo stems and leaves">
</picture>

# Obuina
The name comes from a Brazilian tree, the [Brazilian rosewood](https://en.wikipedia.org/wiki/Dalbergia_nigra).

Obuina is a C17 library and command-line tool for ancestral state reconstruction (ASR) and phylogenetic comparative methods (PCM). It models numerical measurements, categorical classes and ordered states along a supplied tree. Taxa can represent species, samples or other entities with a defensible shared branching history; sequence data are optional.

Obuina uses [Curupixa](https://github.com/leomrtns/curupixa) for tree and numerical routines. Every method is available through the common C request interface. The [method catalogue](docs/index.md) lists the models, what they need and how to call them.
## Build and test
For bacterial GWAS, start with the [association catalogue and tutorial](docs/association.md). Score calculations, random-data generators and empirical tests are independently callable; optional Pareto tails and effect shrinkage are shared across methods.

You need a C17 compiler and CMake 3.21 or newer. The default build uses Git and network access to GitHub. A plain clone is enough.
```sh
git clone https://github.com/leomrtns/obuina.git
cd obuina
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
(cd build && ctest --output-on-failure)
```
The configure command above uses `FetchContent` to track Curupixa's `main` branch. Reconfigure to pick up upstream fixes, then rebuild and retest. Use separate build directories to switch between the three modes.

| Curupixa source | Configure command |
| --- | --- |
| Fetch from GitHub | `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release` |
| Shared local checkout | `cmake -S . -B build-local -DFETCHCONTENT_SOURCE_DIR_CURUPIXA=/path/to/curupixa` |
| Installed CMake package | `cmake -S . -B build-system -DCURUPIXA_USE_SYSTEM=ON -DCMAKE_PREFIX_PATH=/path/to/prefix` |

The local mode builds in Obuina's build directory and leaves the Curupixa checkout untouched. For the installed mode, you can omit `CMAKE_PREFIX_PATH` when CMake already finds Curupixa in a standard location. When included with `add_subdirectory()`, Obuina reuses any Curupixa targets already provided by the parent project. Existing commands using `BT_CURUPIXA_SOURCE_DIR` should use `FETCHCONTENT_SOURCE_DIR_CURUPIXA`.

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

Obuina is distributed under the [MIT licence](LICENSE). Bundled installations include Curupixa's licence and third-party notices. Retain them when shipping any build that incorporates Curupixa. [Curupixa licence and notices](https://github.com/leomrtns/curupixa/tree/main/LICENSES) · [Published research inputs](validation/evidence/README.md)
The official [Obuina logo](assets/logo-obuina.svg) is **CC0**, with a [dark-theme variant](assets/logo-obuina-dark.svg). Its bamboo design was inspired by a public-domain illustration in Kobayashi Bunshichi’s *Banshō zukan* (Tokyo, 1901), [Biodiversity Heritage Library page 55436534](https://www.biodiversitylibrary.org/page/55436534), doi:[10.5962/bhl.title.145926](https://doi.org/10.5962/bhl.title.145926). [Artwork variants and source record](assets/readme.txt).
<!-- SPDX-License-Identifier: MIT -->
