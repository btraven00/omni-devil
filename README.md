# omni-devil

Omnibenchmark module for the differential expression track of [sc-brrr](https://github.com/btraven00/sc-brrr): [DEVIL](https://github.com/caravagnalab/devil) at commit `5e07a0a` (Santacatterina, Tosato et al. 2026, Nat. Commun.), overdispersion `MOM`, sandwich covariance clustered by donor. `--cuda` selects its GPU fit.

## Contract

Input `--data_h5ad`: counts in `X` (cells x genes, CSR), `obs["donor"]`, `obs["treatment"]` (0/1), as
[omni-de-thinning](https://github.com/btraven00/omni-de-thinning) writes it. Also `--output_dir`, `--name`, `--threads` (default 8).

Outputs:

- `{name}_de.tsv`: `gene_id`, `log2fc` (treated against control), `pvalue`, `converged`; one row per gene, in the input's order; a failed fit has `NA`.
- `{name}_de.json`: method, version, threads, `fit_seconds` (model fit and test, without I/O).

Normalisation: each cell's total count. Design: intercept + treatment.

`converged`: on CPU, fewer iterations than `max_iter` (200). The GPU fit runs `max_iter` iterations for every gene and reports no per-gene convergence: every gene with a P value counts as converged there.

## Environments

- `envs/devil.yml`: CPU build.
- `envs/devil-cuda.yml`: CUDA 12.9, cuTENSOR and Eigen 3.4 from conda (DEVIL's build needs Eigen 3.x and CUDA architectures that CUDA 13 dropped). At run time the GPU fit needs the env's `lib` and `targets/x86_64-linux/lib` on `LD_LIBRARY_PATH`.

DEVIL itself is compiled by `install.R` on first use.

## Run

```
micromamba create -p ./env -f envs/devil-cuda.yml
CONDA_PREFIX=$PWD/env ./env/bin/Rscript install.R --with-cuda
LD_LIBRARY_PATH=$PWD/env/lib:$PWD/env/targets/x86_64-linux/lib ./env/bin/Rscript devil.R --data_h5ad data.h5ad --output_dir out --name devil_gpu --cuda
```
