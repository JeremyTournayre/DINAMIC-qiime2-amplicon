# check_da_provenance.R - called by qiime2.sh when a differential-abundance
# results folder is already done (the step is skipped). Compares the
# folder's PROVENANCE.txt with the current configuration (ANCOMBC version,
# R and package versions, last commit of run_ancombc.R) and warns in the log
# when they differ. Never reruns anything and never fails the pipeline.
#
# Author: Jeremy Tournayre
#
# Usage: Rscript check_da_provenance.R <results folder>

dir <- commandArgs(trailingOnly = TRUE)[1]
user_lib <- Sys.getenv("PIPELINE_R_LIBS")
if (nzchar(user_lib)) .libPaths(user_lib)
pipeline_dir <- Sys.getenv("PIPELINE_DIR")
source(file.path(pipeline_dir, "bin", "R", "da_provenance.R"))

hint <- paste0("Results kept, not rerun. To rerun them with the current configuration, ",
               "move the folder away (e.g. mv \"", dir, "\" \"", dir, "_old\") and relaunch.")
f <- file.path(dir, "PROVENANCE.txt")
if (!file.exists(f)) {
    cat("WARNING: no PROVENANCE.txt in ", dir, " (results produced before 2026-12): ",
        "tool versions unknown. ", hint, "\n", sep = "")
    quit(status = 0)
}
l <- readLines(f)
m <- which(l == "--- compared settings")
if (length(m) != 1) {
    cat("WARNING: unreadable PROVENANCE.txt in ", dir, ". ", hint, "\n", sep = "")
    quit(status = 0)
}
kv   <- l[seq_along(l) > m]
then <- setNames(sub("^[^:]*: ", "", kv), sub(": .*$", "", kv))
now  <- da_prov_current(pipeline_dir, Sys.getenv("ANCOMBC_VERSION"))

diffs <- character(0)
for (k in union(names(now), names(then))) {
    a <- unname(then[k]); b <- unname(now[k])
    if (is.na(a) || is.na(b) || a != b)
        diffs <- c(diffs, paste0(k, " ", ifelse(is.na(a), "?", a), " -> ", ifelse(is.na(b), "?", b)))
}
if (length(diffs)) {
    cat("WARNING: ", dir, " was produced with another configuration (",
        paste(diffs, collapse = "; "), "). ", hint, "\n", sep = "")
} else {
    cat("Differential abundance already done with the current configuration: ", dir, "\n", sep = "")
}
dirty <- grep("^Uncommitted changes", l, value = TRUE)
if (length(dirty) && !grepl(": none$", dirty[1]))
    cat("WARNING: ", dir, " was produced with uncommitted pipeline changes (",
        sub("^[^:]*: ", "", dirty[1]), ").\n", sep = "")
