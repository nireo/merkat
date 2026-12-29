# Run before `R CMD build` (including by r-universe) so the source tarball
# carries the core merkat crate without relying on paths outside bindings/r.

root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
root_manifest <- file.path(root, "Cargo.toml")
root_src <- file.path(root, "src")
if (!file.exists(root_manifest) || !dir.exists(root_src)) {
  stop("expected merkat Cargo.toml and src/ at ", root)
}

dest <- file.path("src", "rust", "merkat")
if (dir.exists(dest)) {
  unlink(dest, recursive = TRUE, force = TRUE)
}
dir.create(dest, recursive = TRUE, showWarnings = FALSE)

# Copy src/ (omitting macOS metadata files) plus LICENSE and README.md.
src_files <- list.files(root_src, all.files = TRUE, recursive = TRUE, no.. = TRUE)
src_files <- src_files[basename(src_files) != ".DS_Store"]
for (rel in src_files) {
  target <- file.path(dest, "src", rel)
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  ok <- file.copy(file.path(root_src, rel), target, overwrite = TRUE)
  if (!ok) stop("failed to copy ", rel)
}
for (extra in c("LICENSE", "README.md")) {
  src_file <- file.path(root, extra)
  if (file.exists(src_file)) {
    ok <- file.copy(src_file, file.path(dest, extra), overwrite = TRUE)
    if (!ok) stop("failed to copy ", extra)
  }
}

# Copy the root Cargo.toml without bin/test/bench/dev-dependency sections,
# since tests/ and benches/ are not bundled in the R tarball.
lines <- readLines(root_manifest, warn = FALSE)
keep <- character()
dropping <- FALSE
inserted_auto <- FALSE
for (line in lines) {
  trimmed <- trimws(line)
  if (grepl("^\\[", trimmed)) {
    dropping <- grepl("^(\\[\\[(bin|test|bench|example)\\]\\]|\\[dev-dependencies\\]|\\[profile\\.)", trimmed)
  }
  if (!dropping) {
    keep <- c(keep, line)
    if (!inserted_auto && trimmed == "[package]") {
      keep <- c(
        keep,
        "autobins = false",
        "autoexamples = false",
        "autotests = false",
        "autobenches = false"
      )
      inserted_auto <- TRUE
    }
  }
}
writeLines(keep, file.path(dest, "Cargo.toml"))

# Point merkat-r at the bundled copy of merkat.
r_manifest <- file.path("src", "rust", "Cargo.toml")
r_lines <- readLines(r_manifest, warn = FALSE)
updated <- sub('path = "../../../.."', 'path = "merkat"', r_lines, fixed = TRUE)
if (identical(updated, r_lines) && !any(grepl('path = "merkat"', r_lines, fixed = TRUE))) {
  stop("could not rewrite merkat path dependency in ", r_manifest)
}
writeLines(updated, r_manifest)
