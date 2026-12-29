# Pre-compile the vignettes locally.
# Run from the package root directory:
#   Rscript vignettes/precompile.R
# The PCM and HPCM vignettes need the fits from vignettes/fit-vignette-models.R,
# the MFRM vignette those from vignettes/fit-mfrm-vignette-models.R.

library(knitr)
#devtools::install(".", upgrade = "never")  # Install from local source
# Knit from within vignettes/ so fig.path = "figures/..." resolves correctly
withr::with_dir("vignettes", {
  knit(
    input  = "pcm-rasch-analysis.Rmd.orig",
    output = "pcm-rasch-analysis.Rmd"
  )
  if (file.exists("fits/fit_mfrm_rsm_halo.rds")) {
    knit(
      input  = "mfrm-rasch-analysis.Rmd.orig",
      output = "mfrm-rasch-analysis.Rmd"
    )
  }
  if (file.exists("fits/fit_hpcm.rds")) {
    knit(
      input  = "hpcm-rasch-analysis.Rmd.orig",
      output = "hpcm-rasch-analysis.Rmd"
    )
  }
})

# Compress the figures (overwrites them) to keep the package small
if (requireNamespace("tinyimg", quietly = TRUE)) {
  tinyimg::tinypng("vignettes/figures", identity, lossy = 1, verbose = FALSE)
} else {
  warning("Install 'tinyimg' to compress the vignette figures.")
}
