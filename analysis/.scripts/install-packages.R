# Install the R packages at the versions in package-versions.tsv: CRAN
# packages from the CRAN archive, perk from GitHub at the commit used.
#
#   Rscript .scripts/install-packages.R

versions <- read.delim("package-versions.tsv")
cran <- versions[versions$source == "CRAN", ]
for (i in seq_len(nrow(cran))) {
  remotes::install_version(cran$package[i], cran$version[i], repos = "https://cloud.r-project.org",
                           upgrade = "never", dependencies = c("Depends", "Imports", "LinkingTo"))
}
remotes::install_github("hyu-ub/perk", ref = "2c9ce22ffe5ac1d7601253d8c7809e1efca9ba71", upgrade = "never")
