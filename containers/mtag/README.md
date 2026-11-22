# sherlock-mtag

MTAG 1.0.8 (commit `9e17f3c`) for nf-core/sherlock.
Upstream: https://github.com/JonJala/mtag (the repo's only git tag, `0.9.0`, is old; `mtag.py` itself says 1.0.8)

Used for MTAG: a joint analysis of two (or more) GWAS that borrows power across correlated traits and gives
trait-specific effect sizes and P values for each SNP. MTAG estimates the genetic and residual covariance between
the traits itself, using the copy of LDSC it ships with (`ldsc_mod/`), so no separate LDSC install is needed.
The LD scores bundled in the repo (`ld_ref_panel/`) are removed to keep the image small: the pipeline passes the same
`ldsc_ref` folder used by the rg step.

One environment, because MTAG is Python 2.7 only:

| Command | Runs                 | Environment                                                                  |
| ------- | -------------------- | ---------------------------------------------------------------------------- |
| `mtag`  | `/opt/mtag/mtag.py`  | `mtag`: python 2.7, numpy 1.16, pandas 0.24.2, scipy 1.2, bitarray, joblib   |

pandas must stay below 1.0: `mtag.py` uses `DataFrame.as_matrix()`, which pandas 1.0 removed (0.24.2 only warns).
No changes to upstream code.

Licence: GPL-3.0 (LICENSE in the repo). All credit goes to the MTAG authors; please cite
Turley et al. 2018, Nature Genetics 50:229-237 (https://doi.org/10.1038/s41588-017-0009-4) when using it.

Build (from repo root; amd64 only; Python 2.7 is likely not available for linux-aarch64 on conda-forge):

```bash
docker build --platform linux/amd64 -t sherlock-mtag:1.0.8-9e17f3c containers/mtag
```

Test:

```bash
docker run --rm sherlock-mtag:1.0.8-9e17f3c mtag --help
```
