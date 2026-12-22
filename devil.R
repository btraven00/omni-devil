#!/usr/bin/env Rscript
# DEVIL (Santacatterina, Tosato et al. 2026): negative binomial GLM per gene, sandwich covariance
# clustered by donor, treated against control. --device gpu: its CUDA fit.
#
#   Rscript devil.R --data_h5ad D.h5ad --output_dir O --name N [--device cpu|gpu] [--threads 8]
#
# Contract: README.md.
# ponytail: DEVIL is on GitHub only; installed at a fixed commit on first use (install.R). A conda
# package or an image removes the network access and the compilation at run time.
# Under flock: a plan starts several fits at once, and they share the env's library.
if (!requireNamespace("devil", quietly = TRUE)) {
    here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
    system2("flock", c(file.path(.libPaths()[1], ".omni-install.lock"), file.path(R.home("bin"), "Rscript"),
                       file.path(here, "install.R"), if ("gpu" %in% commandArgs()) "--with-cuda"))
}

suppressPackageStartupMessages({library(Matrix); library(rhdf5)})

arg <- function(flag, default = NULL) {
    a <- commandArgs(trailingOnly = TRUE); i <- match(flag, a)
    if (is.na(i)) { if (is.null(default)) stop("missing ", flag); default } else a[i + 1]
}
cuda <- match.arg(arg("--device", "cpu"), c("cpu", "gpu")) == "gpu"
threads <- as.integer(arg("--threads", "8"))
name <- arg("--name"); out <- arg("--output_dir")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# the h5ad, without anndata: X is CSR cells x genes, which is CSC genes x cells
f <- arg("--data_h5ad")
column <- function(path) {  # a string column of obs: plain, or anndata's categorical (codes + categories)
    v <- h5read(f, path)
    if (is.list(v)) as.character(v$categories)[v$codes + 1] else as.character(v)
}
genes <- as.character(h5read(f, "var/_index"))
donor <- column("obs/donor")
treatment <- as.numeric(h5read(f, "obs/treatment"))
x <- h5read(f, "X")
counts <- new("dgCMatrix", i = as.integer(x$indices), p = as.integer(x$indptr), x = as.numeric(x$data),
              Dim = c(length(genes), length(donor)), Dimnames = list(genes, NULL))
stopifnot(length(treatment) == ncol(counts), all(counts@x == round(counts@x)))

# each donor's cells contiguous, as the package requires
o <- order(donor); counts <- counts[, o]; donor <- donor[o]; treatment <- treatment[o]
total <- colSums(counts)
design <- cbind(intercept = 1, treatment = treatment)

t0 <- proc.time()[["elapsed"]]
par <- if (threads > 1) BiocParallel::MulticoreParam(threads) else BiocParallel::SerialParam()
fit <- devil::fit_devil(as.matrix(counts), design, clusters = as.integer(factor(donor)), size_factors = total / mean(total),
                        overdispersion = "MOM", CUDA = cuda, BPPARAM = par)
t <- devil::test_de(fit, contrast = c(0, 1), clusters = as.integer(factor(donor)), max_lfc = Inf, BPPARAM = par)
stopifnot(identical(as.character(t$name), genes))
res <- data.frame(gene_id = genes, log2fc = t$lfc, pvalue = t$pval,
                  # the GPU fit runs max_iter iterations for every gene and reports no per-gene convergence
                  converged = !is.na(t$pval) & (cuda | fit$iterations$beta_iters < fit$input_parameters$max_iter))
seconds <- proc.time()[["elapsed"]] - t0
res$log2fc[!is.finite(res$log2fc)] <- NA

write.table(res, file.path(out, paste0(name, "_de.tsv")), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
writeLines(jsonlite::toJSON(list(method = "devil", cuda = cuda, threads = threads, fit_seconds = seconds,
                                 cells = ncol(counts), genes = nrow(counts), donors = length(unique(donor)),
                                 version = as.character(packageVersion("devil")), r = R.version.string),
                            auto_unbox = TRUE, digits = 6), file.path(out, paste0(name, "_de.json")))
cat(sprintf("devil%s: %d genes, %d not converged, %d NA, %.1f s\n", if (cuda) " (cuda)" else "", nrow(res),
            sum(!res$converged), sum(is.na(res$pvalue)), seconds))
