# da_provenance.R - provenance of a differential-abundance results folder.
# Sourced by run_ancombc.R, which writes <results folder>/PROVENANCE.txt
# when the run finishes, and by check_da_provenance.R, which qiime2.sh calls
# when that folder is already done and skipped: it warns when the folder
# was produced with another configuration than the current one.
#
# Author: Jeremy Tournayre

# R packages whose version can change the results (besides ANCOMBC).
da_prov_packages <- c("DESeq2", "lefser", "indicspecies", "permute",
                      "microbiome", "phyloseq", "qiime2R")

# git output lines, or character(0) when git or the repository is missing.
da_prov_git <- function(pipeline_dir, ...) {
    out <- tryCatch(suppressWarnings(system2("git", c("-C", shQuote(pipeline_dir), ...),
                                             stdout = TRUE, stderr = FALSE)),
                    error = function(e) character(0))
    if (!is.null(attr(out, "status"))) character(0) else out
}

# Settings that can change the results: written to PROVENANCE.txt and
# compared by check_da_provenance.R.
da_prov_current <- function(pipeline_dir, ancombc_version) {
    commit <- da_prov_git(pipeline_dir, "log", "-1", "--format=%H", "--", "bin/R/run_ancombc.R")
    v <- c("run_ancombc.R commit" = if (length(commit)) commit[1] else "unknown",
           "R"                    = paste(R.version$major, R.version$minor, sep = "."),
           "ANCOMBC"              = ancombc_version)
    for (p in da_prov_packages)
        v[p] <- tryCatch(as.character(packageVersion(p)), error = function(e) "not installed")
    v
}

da_prov_lines <- function(pipeline_dir, ancombc_version, ancombc_src, args) {
    head  <- da_prov_git(pipeline_dir, "rev-parse", "HEAD")
    desc  <- da_prov_git(pipeline_dir, "describe", "--tags", "--always")
    dirty <- da_prov_git(pipeline_dir, "status", "--porcelain", "--", "bin/R", "config.sh")
    cur   <- da_prov_current(pipeline_dir, ancombc_version)
    c("# Provenance of this differential-abundance folder, written by run_ancombc.R",
      "# when the run finished. When the pipeline skips this folder (already done),",
      "# check_da_provenance.R compares the settings below the marker line with the",
      "# current configuration and warns if they differ.",
      paste0("Finished: ", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
      paste0("Pipeline directory: ", pipeline_dir),
      paste0("Pipeline commit: ", if (length(head)) head[1] else "unknown",
             if (length(desc)) paste0(" (", desc[1], ")") else ""),
      paste0("Uncommitted changes in bin/R or config.sh: ",
             if (length(dirty)) paste(trimws(dirty), collapse = "; ") else "none"),
      paste0("Arguments: ", paste(args, collapse = " ")),
      "Seed: 42 (set.seed right before each multipatt() and lefser() call)",
      paste0("ANCOMBC source: ", ancombc_src),
      "--- compared settings",
      paste0(names(cur), ": ", cur))
}
