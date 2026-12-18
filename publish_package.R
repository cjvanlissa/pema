# publish_package.R ---------------------------------------------------------
# Release checklist for pema (RStan package).
# Run sections interactively, in order, from the package root in a fresh R
# session. Do NOT source this entire file: several steps require manual review.

# 1. Prepare the release ----------------------------------------------------

# Review open issues, changes since the last release, and CRAN check results:
# https://cran.r-project.org/web/checks/check_results_pema.html
#
# Update DESCRIPTION (version, dependencies, authors, URLs)
#
# Update NEWS.md.

# 2. Update and verify the toolchain ----------------------------------------
# Install/update deliberately, then restart R before continuing.
# install.packages(c("devtools", "roxygen2", "pkgbuild", "pkgload", "usethis",
#                    "rcmdcheck", "testthat", "rstantools", "rstan",
#                    "StanHeaders", "Rcpp", "RcppEigen", "RcppParallel", "BH"))
# On Windows, install the Rtools version matching your R version:
# https://cran.r-project.org/bin/windows/Rtools/
pkgbuild::check_build_tools(debug = TRUE)
print(R.version.string)
print(sapply(c("rstan", "rstantools", "StanHeaders", "Rcpp", "RcppEigen",
               "RcppParallel", "BH", "roxygen2", "pkgbuild"), packageVersion))
# Review DESCRIPTION Imports/LinkingTo against current rstantools guidance.

# 3. Refresh Stan infrastructure -------------------------------------------
# Edit the original .stan files (usually inst/stan), not generated C++ files.
#
# Run after Stan or toolchain changes:
# rstantools::rstan_config()
# Restore Windows-specific compiler flag if necessary
# Add compilation flag to handle large compiled code on windows
# makevars_win <- "src/Makevars.win"
#
# stopifnot(file.exists(makevars_win))
#
# lines <- readLines(makevars_win)
#
# if (!any(grepl("-Wa,-mbig-obj", lines, fixed = TRUE))) {
#   writeLines(
#     c(
#       lines,
#       "",
#       "# Required for large Stan-generated object files on Windows.",
#       "PKG_CXXFLAGS += -Wa,-mbig-obj"
#     ),
#     makevars_win
#   )
# }

# 4. Windows assembler fix --------------------------------------------------
# pema previously failed compiling stanExports_horseshoe_MA.o with:
#   too many sections (61002); file too big
# For GNU Rtools on Windows, ensure src/Makevars.win contains:
#   PKG_CXXFLAGS += -Wa,-mbig-obj
# Preserve existing flags; place this after any assignment to PKG_CXXFLAGS.
# If Makevars.win is generated, apply the change to its maintained template
# or generator so that configure/rstan_config does not erase the fix.
# Do not add this Windows-specific flag to the Unix Makevars.
# For local troubleshooting only, usethis::edit_r_makevars() opens personal
# compiler settings. Avoid relying on personal flags for CRAN portability.
# If needed, use -O1 or -O2 and -g0 locally; do not force these in package flags.

# 5. Generate documentation ------------------------------------------------
# Avoid C++ compilation.
roxygen2::roxygenise(load_code = roxygen2::load_source)
# Otherwise use the installed-package workflow in step 7 after compilation.
# Review generated man/*.Rd, NAMESPACE and DESCRIPTION (RoxygenNote).
# Do not edit generated Rd files or NAMESPACE manually.

# 6. Compile and install outside RStudio (Windows) --------------------------
# Save work and close/restart any R sessions holding the package DLL.
# Open Windows PowerShell, navigate to the package root, and run:
#
#   cd "C:\path\to\pema"
#   $env:MAKEFLAGS = "-j1"
#   & "C:\Program Files\R\R-4.6.2\bin\R.exe" CMD INSTALL --preclean . 2>&1 | Tee-Object -FilePath "$env:TEMP\pema-compile.log"
#   $LASTEXITCODE
#
# Replace the R executable path with the installed version. To find it in R:
# file.path(R.home("bin"), "R.exe")
# A successful installation ends with * DONE (pema) and exit code 0.
# On Linux/macOS, the equivalent terminal command is:
#   MAKEFLAGS=-j1 R CMD INSTALL --preclean .

# 7. Finish documentation using installed code, if necessary ---------------
# Restart R after installation. Ensure the installed package is the current
# source version and that PowerShell installed into a library on .libPaths().
# print(find.package("pema"))
# roxygen2::roxygenise(load_code = roxygen2::load_installed)

# 8. Test the package ------------------------------------------------------
# In a fresh R session, use the newly installed package to avoid load_all
# recompiling the source. Reinstall first if executable source changed.
# library(pema)
# testthat::test_local(".", load_package = "installed", stop_on_failure = TRUE)
# Alternatively, devtools::test() tests the development package but may build.

# devtools::build_vignettes()
# Optional spelling check (install spelling first):
# spelling::spell_check_package()

# 9. Build the actual source tarball ----------------------------------------
# Run from a fresh session; this can invoke compilation for vignettes.
# Keep artifacts outside the source tree. Review .Rbuildignore first.
# tarball <- devtools::build(path = dirname(normalizePath(".")))
# print(tarball)
# print(utils::untar(tarball, list = TRUE))
# Check that Stan sources, build scripts, documentation, tests, and vignettes
# are present as needed; exclude local logs, DLLs, object files and this script.
# Do not manually edit the tarball: fix source files and rebuild instead.

# 10. Run CRAN-style checks on that exact tarball ----------------------------
# Recommended in PowerShell on Windows to avoid the RStudio hang:
#   $env:MAKEFLAGS = "-j1"
#   cd "C:\path\to\release-artifacts"
#   & "C:\Program Files\R\R-4.6.2\bin\R.exe" CMD check --as-cran "pema_X.Y.Z.tar.gz" 2>&1 | Tee-Object -FilePath "$env:TEMP\pema-check.log"
#   $LASTEXITCODE
# Replace X.Y.Z and paths with actual values. Inspect pema.Rcheck/00check.log
# and 00install.out, even if the command exits successfully.
# On Linux/macOS: R CMD check --as-cran pema_X.Y.Z.tar.gz
# R alternative (may compile in a subprocess):
# rcmdcheck::rcmdcheck(tarball, args = "--as-cran", error_on = "warning")
# Aim for 0 errors, 0 warnings, 0 notes; investigate and explain unavoidable
# notes. Do not suppress checks just to obtain a clean result.
# Verify installed size, compilation time, example/test timing, and portability.
# Test without personal Makevars overrides before release, ideally in clean CI.

# 11. Check other platforms and R versions ---------------------------------
# Run Windows, macOS and Linux checks, ideally on R-release and R-devel;
# include R-oldrel where supported. Use clean CI or external check services.
# Optional win-builder checks (uploads package source to an external service):
# devtools::check_win_release()
# devtools::check_win_devel()
# Optional R-hub checks (consult current rhub setup and ?rhub::rhub_check).
# Review all returned logs before submission. These services may rebuild the
# source; ensure it is unchanged from the locally checked release candidate.
# For reverse dependencies, if any, use revdepcheck in a suitable environment:
# revdepcheck::revdep_check()
# Review new failures relative to the previous CRAN release.

# 12. Submit to CRAN --------------------------------------------------------
# Read https://cran.r-project.org/web/packages/policies.html
# Prepare cran-comments.md with environments, check results, explained notes,
# reverse dependency results and resubmission details (if applicable).
# usethis::use_cran_comments() # Optional template; edit it before submission.
# Review Git diff/status, version, NEWS, and the final tarball checksum.
# tools::md5sum(tarball)
# Submit the exact checked tarball via https://cran.r-project.org/submit.html
# Complete the maintainer confirmation email and monitor CRAN correspondence.
# No automatic upload is performed by this script.

# 13. After CRAN acceptance -------------------------------------------------
# Tag the accepted source commit with the release version, publish release
# notes, and optionally update the pkgdown website. Then bump to a development
# version if desired. Monitor CRAN checks for new platform/toolchain failures.
