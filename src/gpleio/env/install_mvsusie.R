# Installs R packages that gPleio needs but conda-forge doesn't provide, into
# this pixi environment's own R library. Run it with `pixi run install-r`.
#
# mvsusieR is only on GitHub, and it requires susieR >= 0.15.54, while CRAN and
# conda-forge have 0.14.2, so susieR comes from GitHub too (it is installed
# first). Both are pinned to exact commits so every install is identical; update
# the hashes deliberately. All of their dependencies, and the compilers, come
# from conda (see [tool.pixi.dependencies] in pyproject.toml), so nothing else
# is downloaded from CRAN here.
pins <- c( # installed in this order
  susieR   = "stephenslab/susieR@30aac059e81eeb3f79e04e5db44620b27fdc232d",   # 2.0.0, 2026-12-01
  mvsusieR = "stephenslab/mvsusieR@e260e2838a0271b1d26da5d78772b061a66199d7"  # 0.3.0, 2026-11-09
)
lib <- file.path(R.home(), "library") # the environment's library, not a user library

installed_sha <- function(pkg) {
  d <- suppressWarnings(utils::packageDescription(pkg, lib.loc = lib))
  if (is.list(d) && !is.null(d$RemoteSha)) d$RemoteSha else NA_character_
}

for (pkg in names(pins)) {
  sha <- sub(".*@", "", pins[[pkg]])
  if (identical(installed_sha(pkg), sha)) {
    message(pkg, " already at ", substr(sha, 1, 7))
    next
  }
  remotes::install_github(pins[[pkg]], lib = lib, dependencies = FALSE,
                          upgrade = "never", build_vignettes = FALSE)
}
for (pkg in names(pins)) {
  if (!requireNamespace(pkg, lib.loc = lib, quietly = TRUE)) stop(pkg, " failed to install")
  message(pkg, " ", utils::packageVersion(pkg, lib.loc = lib), " OK")
}
