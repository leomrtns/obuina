# Runtime for the Obuina 0.3.0 external validation
The release record was measured in a private R 4.5.0 environment on x86-64 Debian GNU/Linux 13.7 (trixie). The compiler was GNU 14.2.0 and CMake was 4.5.1. The [validation protocol](../external-validation.md) describes how to reproduce the comparisons with a separate reference environment. The report includes the actual R session, the loaded transitive package versions and the BLAS and LAPACK paths. Other systems can reproduce the comparisons using the pinned reference versions and stated tolerances.
## Reference package provenance
The run used the Debian binaries below. The package files were downloaded through APT using the Debian archive keyring and verified against the signed trixie package index. They were extracted to a private prefix using `dpkg-deb -x`. No system package installation was required. These are checksums of the Debian `.deb` files, not of CRAN source archives.

| Debian package | Version | SHA-256 |
|---|---|---|
| `r-base-core` | `4.5.0-3` | `6c529a906d2a26cf78e6c24eaa96e0bbd061b032e6c824f9a61e5f313353b155` |
| `r-cran-ape` | `5.8-1-1` | `bf836f560dad0bc30a5d5ed541600cbd06d2b7a1c497ee345f5e9fd825cde49b` |
| `r-cran-mass` | `7.3-65-1` | `edaead4fde6bb4a1f63bdb6c47d94fb32f189553f767d9d39cd9f9571d61cb33` |
| `r-cran-mvtnorm` | `1.3-3-1` | `0ddce90f0812b809389f20eac299ce1869fe7babc944c3d4e4803237f8188898` |
| `r-cran-phytools` | `2.4-4-1` | `ef5e156b36e384c7f662647deeeb7fb4c4e5c3c812201f667ade8ca12c0102c5` |

The installation used `caper` 1.0.4 from CRAN's Git mirror, commit `34d437ccdafce09f759006290666d67c93e1a725` and tree `c2761b42c9daab55484ba4c4cc00f374fde744e9`. The package's shipped MD5 manifest was checked before installing the source with `R CMD INSTALL` into the private library. The `phytools` source corresponding to upstream 2.4-4 is at commit `3c420d75f5d2f72aec19d9028233f0475e44f93b`. The measured run used the Debian build of that release. [caper source](https://github.com/cran/caper/tree/34d437ccdafce09f759006290666d67c93e1a725) · [phytools source](https://github.com/cran/phytools/tree/3c420d75f5d2f72aec19d9028233f0475e44f93b)
