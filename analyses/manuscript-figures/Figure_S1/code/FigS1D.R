# Input expression totals. Source this script to update its PDF and CSV.
local({
  # Locate the project from the script path or the open RStudio project.
  frames <- unlist(lapply(sys.frames(), function(x) x$ofile), use.names = FALSE)
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  files <- gsub("~+~", " ", c(rev(frames), cli), fixed = TRUE)
  paths <- c(file.path(dirname(files[file.exists(files)]), "../../../.."),
             getwd(), Sys.getenv("AFX_ROOT"))
  root <- paths[file.exists(file.path(paths, "utils", "figures.R"))][1]
  if (is.na(root)) stop("Open AFX_Manuscript.Rproj or set AFX_ROOT to the project folder.")
  root <- normalizePath(root, winslash = "/")
  source(file.path(root, "utils", "figures.R"), local = TRUE, encoding = "UTF-8")
  P <- panel_paths("S1", "FigS1D")

  # 1. Prepare the data
  # Link samples to patient IDs before matching each AFX specimen to its normal skin.
  qc <- read_data("AFX_TPM_sample_QC.csv")
  samples <- read_data("CollecTRI_sample_activity_long.csv")
  samples <- unique(samples[, c("SRA_ID", "patient_id", "condition")])
  stopifnot(!anyDuplicated(qc$SRA_ID), !anyDuplicated(samples$SRA_ID),
            setequal(qc$SRA_ID, samples$SRA_ID))
  paired <- merge(qc, samples, by = "SRA_ID")
  skin <- select_rows(paired[paired$condition == "Normal", ], "patient_id", patients)
  tumor <- select_rows(paired[paired$condition == "AFX", ], "patient_id", patients)
  d <- data.frame(patient_id = patients, Normal = skin$Input_TPM_sum, AFX = tumor$Input_TPM_sum)
  save_data(d, P)

  # 2. Draw the panel
  # Use input TPM and rescale only the axis. The CSV retains the original totals.
  p <- paired_plot(d$patient_id, d$Normal / 1000, d$AFX / 1000,
                   title = "Input expression totals", x_title = "Summed input TPM (thousands)")

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 4.6)
})
