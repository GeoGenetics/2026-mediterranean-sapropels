# Command-line options of the table scripts: flag/value pairs over `defaults`.
parse_args <- function(args, defaults) {
  flags <- c("--data-dir" = "data_dir", "--out" = "out")
  keys <- which(seq_along(args) %% 2L == 1L)
  if (length(args) %% 2L || !all(args[keys] %in% names(flags))) {
    stop("Usage: Rscript scripts/<script>.R [--data-dir PATH] [--out PATH]", call. = FALSE)
  }
  for (i in keys) {
    defaults[[flags[[args[[i]]]]]] <- args[[i + 1L]]
  }
  defaults
}

# Verified inputs and output root of a table script run from analysis/.
# --data-dir holds the files listed in inputs.tsv (default: $SAPROPEL_DATA_DIR, else .);
# --out is the output root (default: output).
script_run <- function(args = commandArgs(trailingOnly = TRUE)) {
  options <- parse_args(args, list(data_dir = Sys.getenv("SAPROPEL_DATA_DIR", "."), out = "output"))
  list(inputs = input_context(options$data_dir, "inputs.tsv"), out = options$out)
}
