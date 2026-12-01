# Paths and exact CSV/JSON output shared by the R scripts. Sourced, not a package.

exp_root <- function() {
  root <- Sys.getenv("WPGSAR_EXP_ROOT", "")
  if (!nzchar(root)) stop("WPGSAR_EXP_ROOT is not set; run through workflow/*.smk.")
  normalizePath(root, mustWork = TRUE)
}

read_json <- function(path) jsonlite::fromJSON(path, simplifyVector = FALSE)

write_json <- function(obj, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(jsonlite::toJSON(obj, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null", na = "null"), path)
}

# The Singularity image this process runs in (NULL outside a container).
container_record <- function() {
  path <- "/.singularity.d/labels.json"
  if (!file.exists(path)) return(NULL)
  lab <- read_json(path)
  list(
    runtime = "singularity",
    runtime_version = lab[["org.label-schema.usage.singularity.version"]],
    image = lab[["org.label-schema.usage.singularity.deffile.from"]]
  )
}

# Container and commit fields written next to the raw results.
provenance <- function() {
  rec <- container_record()
  pinned <- paste0(Sys.getenv("WPGSAR_EXP_R_IMAGE"), "@", Sys.getenv("WPGSAR_EXP_R_IMAGE_DIGEST"))
  exp_commit <- Sys.getenv("WPGSAR_EXP_COMMIT", "")
  list(
    container = rec,
    in_pinned_image = !is.null(rec) && identical(rec$image, pinned),
    r_version = R.version.string,
    experiments_commit = if (nzchar(exp_commit)) exp_commit else NULL,
    experiments_code_dirty = identical(Sys.getenv("WPGSAR_EXP_DIRTY"), "1")
  )
}

# Doubles are written with 17 significant digits (round-trip exact); integers,
# strings and logicals as they are; missing values as NA.
write_csv_exact <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  for (nm in names(df)) {
    col <- df[[nm]]
    if (is.double(col)) {
      txt <- formatC(col, digits = 17, format = "g")
      txt[is.na(col)] <- "NA"
      df[[nm]] <- txt
    } else if (is.factor(col)) {
      df[[nm]] <- as.character(col)
    }
  }
  utils::write.csv(df, path, row.names = FALSE, quote = FALSE, na = "NA", eol = "\n")
}
