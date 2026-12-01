# ==============================================================================
# 17_01_download.R
# Download the public datasets and annotation tables to 17_public_validation/data_public/
#
# Interrupted connections and reruns:
#   (1) each file is downloaded to a .part file and renamed only after it passes the check, so partial files are never used;
#   (2) files that already exist and pass the check are not downloaded again; after an interruption, simply rerun this script;
#   (3) up to 5 attempts per file; at the end download_manifest.csv is written (size, MD5, time).
# After the download, all other scripts run offline.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

SCRIPT_DIR <- Sys.getenv("BIGU_SCRIPT_DIR")   # folder containing the scripts, see README
if (!nzchar(SCRIPT_DIR) || !dir.exists(SCRIPT_DIR)) stop("Set the environment variable BIGU_SCRIPT_DIR to the folder containing the scripts (see README).")
source(file.path(SCRIPT_DIR, "17_00_config.R"), encoding = "UTF-8")

options(timeout = 1800)

file_ok <- function(path) {
  if (!file.exists(path)) return(FALSE)
  if (file.info(path)$size < 1000) return(FALSE)
  if (grepl("\\.gz$", path)) {
    # gzip integrity: the file can be read to the end without error
    ok <- tryCatch({
      con <- gzfile(path, "rb")
      on.exit(close(con))
      while (length(readBin(con, "raw", 1e7)) > 0) {}
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    return(ok)
  }
  if (grepl("\\.xlsx$", path)) {
    # xlsx is a zip archive: complete if its directory can be listed
    ok <- tryCatch(nrow(utils::unzip(path, list = TRUE)) > 0, error = function(e) FALSE)
    return(ok)
  }
  # plain text: the first line must not be an HTML error page
  first <- readLines(path, n = 1, warn = FALSE)
  !grepl("<html|<!DOCTYPE|<\\?xml", first, ignore.case = TRUE)
}

fetch_one <- function(url, path, max_try = 5) {
  if (file_ok(path)) {
    log_msg("Exists, skipped: ", basename(path))
    return(invisible(TRUE))
  }
  part <- paste0(path, ".part")
  for (k in seq_len(max_try)) {
    if (file.exists(part)) file.remove(part)
    st <- tryCatch(
      utils::download.file(url, part, mode = "wb", quiet = TRUE),
      error = function(e) { log_msg("Download error (attempt ", k, "): ", conditionMessage(e)); 1L },
      warning = function(w) { log_msg("Download warning (attempt ", k, "): ", conditionMessage(w)); 1L }
    )
    if (identical(st, 0L) && file_ok(part)) {
      if (!file.rename(part, path)) stop("Could not rename: ", part)
      log_msg("Done: ", basename(path), " (", file.info(path)$size, " bytes)")
      return(invisible(TRUE))
    }
    Sys.sleep(5 * k)
  }
  stop("Download failed: ", url)
}

log_msg("Starting download of ", nrow(DOWNLOADS), " files")
for (i in seq_len(nrow(DOWNLOADS))) fetch_one(DOWNLOADS$url[i], DOWNLOADS$path[i])

manifest <- data.table(
  id = DOWNLOADS$id,
  file = DOWNLOADS$file,
  url = DOWNLOADS$url,
  bytes = file.info(DOWNLOADS$path)$size,
  md5 = unname(tools::md5sum(DOWNLOADS$path)),
  file_time = format(file.info(DOWNLOADS$path)$mtime, "%Y-%m-%d %H:%M:%S")
)
fwrite(manifest, file.path(DIR_RAW, "download_manifest.csv"))
log_msg("All files ready; manifest written to download_manifest.csv")
