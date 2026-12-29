# Open AFX_Manuscript.Rproj and run source("run_all.R") to rebuild everything.
local({
  # Locate the project from the script path or the open RStudio project.
  frames <- unlist(lapply(sys.frames(), function(x) x$ofile), use.names = FALSE)
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  files <- gsub("~+~", " ", c(rev(frames), cli), fixed = TRUE)
  paths <- c(file.path(dirname(files[file.exists(files)]), "."),
             getwd(), Sys.getenv("AFX_ROOT"))
  root <- paths[file.exists(file.path(paths, "utils", "figures.R"))][1]
  if (is.na(root)) stop("Open AFX_Manuscript.Rproj or set AFX_ROOT to the project folder.")
  root <- normalizePath(root, winslash = "/")

  # Stop before writing any figures if a required package is missing.
  packages <- c("ggplot2", "patchwork", "readxl")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Run source('install_packages.R') first. Missing ", paste(missing, collapse = ", "))

  # Each figure script rebuilds its own individual panels and source tables first.
  for (id in c("1", "2", "3", "S1")) {
    figure <- paste0("Figure_", id)
    script <- file.path(root, "analyses", "manuscript-figures", figure, "code", paste0(figure, ".R"))
    source(script, local = TRUE, encoding = "UTF-8")
  }

  # Keep the exact R and package versions used for the latest complete run.
  writeLines(capture.output(sessionInfo()), file.path(root, "sessionInfo.txt"))
  message("Finished all four figures.")
})
