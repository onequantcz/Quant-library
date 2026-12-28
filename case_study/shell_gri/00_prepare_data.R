# Prepare aligned Shell and Daily GPR series.
# Expected raw inputs are documented in data/raw/README.md.

source("scripts/load_engine.R")

if (!requireNamespace("readxl", quietly = TRUE)) {
  stop("Install readxl: install.packages('readxl')")
}

shell <- utils::read.csv("case_study/shell_gri/data/raw/SHEL.UK.csv",
                         stringsAsFactors = FALSE)
gri <- as.data.frame(readxl::read_excel(
  "case_study/shell_gri/data/raw/GRI.xlsx"
))

shell$Date <- as.Date(shell$Date)
gri$Date <- as.Date(gri$Date)

aligned <- merge(
  shell[, c("Date", "Close")],
  gri[, c("Date", "GPRD")],
  by = "Date", all = FALSE, sort = TRUE
)
aligned <- aligned[complete.cases(aligned), ]
aligned <- aligned[aligned$Close > 0 & aligned$GPRD > 0, ]

if (nrow(aligned) < 200) {
  stop("Too few aligned observations. Check input files and date coverage.")
}

aligned$shell_log_return <- c(NA_real_, diff(log(aligned$Close)))
aligned$gri_log_difference <- c(NA_real_, diff(log(aligned$GPRD)))

utils::write.csv(
  aligned,
  "case_study/shell_gri/data/processed/shell_gri_aligned.csv",
  row.names = FALSE
)

message("Prepared ", nrow(aligned), " aligned daily observations.")
