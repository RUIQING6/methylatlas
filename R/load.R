load_site_model <- function() {
  path <- getOption("methylatlas.model_path", "")
  if (!is.character(path) || length(path) != 1L || is.na(path) ||
      !nzchar(path) || !file.exists(path) || dir.exists(path)) {
    stop("Set options(methylatlas.model_path = file.choose()) to select your authorised frozen.rds file.", call. = FALSE)
  }
  expected <- "a88fac99e6c2f556de787985a4b29ee924e5bda5841325a5a3697cf44fbe8a65"
  if (!identical(digest::digest(file = path, algo = "sha256"), expected)) {
    stop("The selected file does not match the Methyl Atlas 1.0.0 model.", call. = FALSE)
  }
  readRDS(path)
}
