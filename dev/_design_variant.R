# =============================================================================
# _design_variant.R  —  run a blocked-design runner on another saved design, in
# parallel shards, without touching its stored outputs. Sourced by
# dev/run_k1_mmnl_blocked.R, dev/run_discrete_mmnl_blocked.R and
# dev/stress_replicate_blocked.R. With none of the variables set, each runner
# behaves as before (its own klue_design() call, one process, its usual file).
#   KLUE_DESIGN_FILE  saved design, e.g. output/design_blocked_swap.rds
#   KLUE_OUT_TAG      suffix for every output, e.g. swap (required with the file)
#   KLUE_SHARD        "i/n": this process fits cells i, i+n, i+2n, ... (default 1/1)
# A tagged shard saves to output/<base>_<tag>_part<i>.<ext>. A cell saved in any
# part counts as done, so the number of shards may change between launches.
# When every cell is saved, the shard that finishes last writes
# output/<base>_<tag>.<ext>. The file output/blocked_<tag>.stop ends every
# shard before its next cell (delete it before relaunching).
# =============================================================================
design_variant <- function(base, ext, out_dir = "output") {
  dfile <- Sys.getenv("KLUE_DESIGN_FILE"); tag <- Sys.getenv("KLUE_OUT_TAG")
  if (nzchar(dfile) != nzchar(tag))
    stop("set KLUE_DESIGN_FILE and KLUE_OUT_TAG together (or neither)")
  sh <- strsplit(Sys.getenv("KLUE_SHARD", "1/1"), "/", fixed = TRUE)[[1]]
  i <- suppressWarnings(as.integer(sh[1])); n <- suppressWarnings(as.integer(sh[2]))
  if (length(sh) != 2L || is.na(i) || is.na(n) || n < 1L || i < 1L || i > n)
    stop("KLUE_SHARD must be i/n with 1 <= i <= n, e.g. 2/3")
  if (!nzchar(tag) && n > 1L) stop("KLUE_SHARD needs KLUE_DESIGN_FILE and KLUE_OUT_TAG")
  if (nzchar(dfile) && !file.exists(dfile)) stop("KLUE_DESIGN_FILE not found: ", dfile)
  tagged <- nzchar(tag)
  part <- file.path(out_dir, if (tagged) sprintf("%s_%s_part%d.%s", base, tag, i, ext)
                             else sprintf("%s.%s", base, ext))
  parts <- function() if (tagged)
    list.files(out_dir, pattern = sprintf("^%s_%s_part[0-9]+\\.%s$", base, tag, ext), full.names = TRUE)
    else part[file.exists(part)]
  read_one <- function(f) if (ext == "csv") read.csv(f, stringsAsFactors = FALSE) else readRDS(f)
  list(
    tagged = tagged, tag = tag, i = i, n = n, part = part,
    design = if (tagged) readRDS(dfile) else NULL,
    label  = if (tagged) sprintf("design %s, tag %s, shard %d/%d", basename(dfile), tag, i, n) else "stored design",
    mine   = function(n_cells) seq_len(n_cells)[(seq_len(n_cells) - 1L) %% n == (i - 1L)],
    stopped = function() tagged && file.exists(file.path(out_dir, sprintf("blocked_%s.stop", tag))),
    # rows (csv) or cells (rds list) saved in any part
    saved  = function() {
      fs <- parts(); if (!length(fs)) return(NULL)
      if (ext == "csv") do.call(rbind, lapply(fs, read_one)) else do.call(c, lapply(fs, read_one))
    },
    # Untagged: returns `own`. Tagged: once every one of `all_keys` is saved, writes the
    # combined file (atomic) and returns it; otherwise NULL.
    finish = function(own, key_of, all_keys) {
      if (!tagged) return(own)
      fs <- parts(); s <- if (ext == "csv") do.call(rbind, lapply(fs, read_one)) else do.call(c, lapply(fs, read_one))
      k <- key_of(s)
      if (!all(all_keys %in% k)) return(NULL)
      s <- if (ext == "csv") s[!duplicated(k), , drop = FALSE] else s[!duplicated(k)]
      out <- file.path(out_dir, sprintf("%s_%s.%s", base, tag, ext)); tmp <- paste0(out, ".tmp")
      if (ext == "csv") write.csv(s, tmp, row.names = FALSE) else saveRDS(s, tmp)
      if (!file.rename(tmp, out)) stop("could not write ", out)
      s
    }
  )
}
