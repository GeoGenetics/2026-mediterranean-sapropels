# 07 - Supplementary workbooks: one TSV per workbook tab, laid out as printed
# (title, legend, a blank line, headers, rows), from the tables written by
# scripts 01-05.
#
# Outputs: output/supplementary-tables/
#
# Run from analysis/: Rscript scripts/07--supplementary-tables.R [--out PATH]
suppressPackageStartupMessages(library(dplyr))
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
out <- parse_args(commandArgs(trailingOnly = TRUE), list(data_dir = NULL, out = "output"))$out

write_supplement(out, file.path(out, "supplementary-tables"))
