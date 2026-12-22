# DEVIL at a fixed commit, with or without CUDA (Rscript install.R [--with-cuda]).
# --with-cuda expects the conda env of envs/devil-cuda.yml to be active (CONDA_PREFIX).
cuda <- "--with-cuda" %in% commandArgs(trailingOnly = TRUE)
if (cuda) {
    p <- Sys.getenv("CONDA_PREFIX", dirname(dirname(R.home())))
    t <- file.path(p, "targets/x86_64-linux/lib")
    # DEVIL's Makevars links -lcuda: the toolkit's stub at build time, the driver's library at run time
    Sys.setenv(CUDA_HOME = p, CUTENSOR_HOME = p, CMAKE_PREFIX_PATH = p,
               LIBRARY_PATH = paste(file.path(p, "lib"), t, file.path(t, "stubs"), sep = ":"))
}
if (requireNamespace("devil", quietly = TRUE)) quit()  # another job installed it while this one waited for the lock
remotes::install_github("caravagnalab/devil@5e07a0a3798c3398561f32e1c8266467d549e07b", upgrade = "never",
                        configure.args = if (cuda) "--with-cuda" else "--without-cuda")
