# module load R/4.3.1-icelake
# module load gcc/11

library(readr)
library(dplyr)
library(stringr)
library(tidyr)
library(tibble)
library(DBI)
library(RSQLite)

options(width = 200)

# ------------------------------------------------------------------------------
# Paths / settings
# ------------------------------------------------------------------------------

chunk_dir     <- "/rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/introverse_v2/database/bed/chunks"
database_file <- "/rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/introverse_v2/database/isopedia.sqlite"  # <-- set where you want the database
batch_size    <- 2000   # rows read/pivoted at a time

chunk_files_override <- NULL

# Array use:  Rscript 34_database_isopedia_chunks.R <chunk_file> <database_file>
#   optional:   ... <first_row> <last_row>   (data rows, 1-based, inclusive) to load part of a chunk
cli_args <- commandArgs(trailingOnly = TRUE)
first_row <- 1L            # first data row to load
last_row  <- NA_integer_   # last data row to load (NA = to the end of the file)
if (length(cli_args) >= 2) {
  chunk_files_override <- cli_args[1]
  database_file <- cli_args[2]
}
if (length(cli_args) == 4) {
  first_row <- as.integer(cli_args[3])
  last_row  <- as.integer(cli_args[4])
}

# Layout confirmed from chunk_000.tsv.gz:
#   lines 1-1008 : ##[SAMPLE] header + 1007 samples
#   line 1009    : ##[DBINFO]
#   line 1010    : data header; sample columns start at column 17
n_samples  <- 1007
skip_lines <- 1009
first_sample_col <- 17

if (is.null(chunk_files_override)) {
  chunk_files <- sort(list.files(chunk_dir, pattern = "^chunk_[0-9]+\\.f1\\.tsv\\.gz$", full.names = TRUE))
} else {
  chunk_files <- chunk_files_override
}
stopifnot(length(chunk_files) > 0)

# ------------------------------------------------------------------------------
# Sample table (read once from the first file; identical across chunks)
# ------------------------------------------------------------------------------

# Read only the first (skip_lines + 1) lines, streaming from the gzip file.
# (read_tsv() on a .gz makes vroom decompress the WHOLE file into a temp directory.)
con_top <- gzfile(chunk_files[1], "r")
top_lines <- readLines(con_top, n = skip_lines + 1)
close(con_top)

sample_metadata_isopedia <- read_tsv(
  I(paste0(paste(top_lines[1:(n_samples + 1)], collapse = "\n"), "\n")),
  col_types = cols(.default = col_character()),
  progress = FALSE
) %>%
  rename(Sample = `##[SAMPLE]Sample`) %>%
  mutate(Sample = str_remove(Sample, fixed("##[SAMPLE]")))

# Data header is line skip_lines + 1
col_names <- strsplit(top_lines[skip_lines + 1], "\t", fixed = TRUE)[[1]]
sample_cols <- col_names[first_sample_col:length(col_names)]

sample_tbl <- tibble(
  sampleID = seq_along(sample_cols),
  sampleName = sample_cols
) %>%
  inner_join(y = sample_metadata_isopedia, by = c("sampleName" = "Sample")) %>%
  dplyr::select_if(~ !all(is.na(.)))

# ------------------------------------------------------------------------------
# Database schema (UNIQUE / PRIMARY KEY constraints do the deduplication)
# A transcript is identified by chr, start, end AND its splice junction chain,
# so isoforms that share their ends but differ in junctions stay separate.
# ------------------------------------------------------------------------------

conn <- dbConnect(SQLite(), database_file)
dbExecute(conn, "PRAGMA synchronous = OFF")

for (tbl in c("transcript", "junction", "transcript_junction", "transcript_sample", "sample")) {
  if (dbExistsTable(conn, tbl)) dbRemoveTable(conn, tbl)
}
dbWriteTable(conn, "sample", sample_tbl)

dbExecute(conn, '
  CREATE TABLE transcript (
    txID INTEGER PRIMARY KEY,
    chr TEXT,
    transcript_start INTEGER,
    transcript_end INTEGER,
    splice_junctions TEXT,
    UNIQUE (chr, transcript_start, transcript_end, splice_junctions)
  )')
dbExecute(conn, '
  CREATE TABLE junction (
    junctionID INTEGER PRIMARY KEY,
    chr TEXT,
    "start" INTEGER,
    "end" INTEGER,
    UNIQUE (chr, "start", "end")
  )')
dbExecute(conn, '
  CREATE TABLE transcript_junction (
    txID INTEGER,
    junctionID INTEGER,
    PRIMARY KEY (txID, junctionID)
  )')
dbExecute(conn, '
  CREATE TABLE transcript_sample (
    txID INTEGER,
    sampleID INTEGER,
    totalEvidence INTEGER,
    PRIMARY KEY (txID, sampleID)
  )')

# ------------------------------------------------------------------------------
# Process one batch of rows
# ------------------------------------------------------------------------------

state <- new.env()
state$batches <- 0L
state$start_time <- Sys.time()
state$t_parse <- 0   # cumulative seconds: reading + parsing lines
state$t_prep  <- 0   # cumulative seconds: building the staging tables in R
state$t_sql   <- 0   # cumulative seconds: writing to SQLite

# Keys (chr|start|end|splice_junctions) of isoforms already processed.
# Repeats of the same isoform (returned for many query junctions) are skipped
# before the expensive pivot; the first occurrence is the one that was kept anyway.
seen_rows <- new.env(hash = TRUE)

report_progress <- function() {
  state$batches <- state$batches + 1L
  if (state$batches %% 50 == 0) {
    message(format(Sys.time()), "  batches: ", state$batches,
            " | distinct isoforms: ", length(seen_rows),
            " | parse/prep/sql (s): ", round(state$t_parse), "/", round(state$t_prep), "/", round(state$t_sql),
            " | elapsed (min): ", round(as.numeric(difftime(Sys.time(), state$start_time, units = "mins")), 1))
  }
}

process_batch <- function(df, pos) {

  t_prep0 <- proc.time()[["elapsed"]]

  df <- df %>%
    rename(chr = chr1,
           transcript_start = start_pos_left,
           transcript_end = end_pos_right) %>%
    mutate(transcript_start = as.integer(transcript_start),
           transcript_end = as.integer(transcript_end))

  # Skip isoforms already processed (earlier in this batch or in an earlier batch)
  row_key <- paste(df$chr, df$transcript_start, df$transcript_end, df$splice_junctions, sep = "|")
  already_seen <- vapply(row_key, exists, logical(1), envir = seen_rows, inherits = FALSE)
  is_new <- !duplicated(row_key) & !already_seen
  if (!any(is_new)) {
    report_progress()
    return(invisible(NULL))
  }
  df <- df[is_new, ]
  list2env(setNames(as.list(rep(TRUE, sum(is_new))), row_key[is_new]), envir = seen_rows)

  stage_tx <- df %>%
    distinct(chr, transcript_start, transcript_end, splice_junctions)

  stage_junc <- df %>%
    select(chr, transcript_start, transcript_end, splice_junctions) %>%
    mutate(chain = splice_junctions) %>%
    separate_rows(splice_junctions, sep = ",") %>%
    separate(splice_junctions, into = c("jstart", "jend"), sep = "-") %>%
    mutate(jstart = as.integer(jstart), jend = as.integer(jend)) %>%
    distinct()

  # Non-empty sample cells, found with a matrix lookup instead of pivoting every cell
  sample_mat <- as.matrix(df[, sample_cols])
  hit <- which(!is.na(sample_mat) & sample_mat != ".", arr.ind = TRUE)
  stage_ts <- tibble(
    row = hit[, 1],
    sampleName = sample_cols[hit[, 2]],
    value = sample_mat[hit]
  ) %>%
    mutate(count = as.integer(str_extract(value, "^[0-9]+"))) %>%
    filter(!is.na(count), count > 0) %>%
    inner_join(sample_tbl %>% select(sampleID, sampleName), by = "sampleName") %>%
    mutate(chr = df$chr[row],
           transcript_start = df$transcript_start[row],
           transcript_end = df$transcript_end[row],
           splice_junctions = df$splice_junctions[row]) %>%
    select(chr, transcript_start, transcript_end, splice_junctions, sampleID, count)

  state$t_prep <- state$t_prep + (proc.time()[["elapsed"]] - t_prep0)
  t_sql0 <- proc.time()[["elapsed"]]

  dbBegin(conn)

  dbWriteTable(conn, "stage_tx",   stage_tx,   temporary = TRUE, overwrite = TRUE)
  dbWriteTable(conn, "stage_junc", stage_junc, temporary = TRUE, overwrite = TRUE)
  dbWriteTable(conn, "stage_ts",   stage_ts,   temporary = TRUE, overwrite = TRUE)

  dbExecute(conn, '
    INSERT OR IGNORE INTO transcript (chr, transcript_start, transcript_end, splice_junctions)
    SELECT chr, transcript_start, transcript_end, splice_junctions FROM stage_tx')

  dbExecute(conn, '
    INSERT OR IGNORE INTO junction (chr, "start", "end")
    SELECT DISTINCT chr, jstart, jend FROM stage_junc')

  dbExecute(conn, '
    INSERT OR IGNORE INTO transcript_junction (txID, junctionID)
    SELECT t.txID, j.junctionID
    FROM stage_junc s
    JOIN transcript t ON t.chr = s.chr
                     AND t.transcript_start = s.transcript_start
                     AND t.transcript_end = s.transcript_end
                     AND t.splice_junctions = s.chain
    JOIN junction j ON j.chr = s.chr AND j."start" = s.jstart AND j."end" = s.jend')

  dbExecute(conn, '
    INSERT OR IGNORE INTO transcript_sample (txID, sampleID, totalEvidence)
    SELECT t.txID, s.sampleID, s.count
    FROM stage_ts s
    JOIN transcript t ON t.chr = s.chr
                     AND t.transcript_start = s.transcript_start
                     AND t.transcript_end = s.transcript_end
                     AND t.splice_junctions = s.splice_junctions')

  dbCommit(conn)

  state$t_sql <- state$t_sql + (proc.time()[["elapsed"]] - t_sql0)
  report_progress()
  invisible(NULL)
}

# ------------------------------------------------------------------------------
# Loop over chunk files
# ------------------------------------------------------------------------------

for (f in chunk_files) {
  message(format(Sys.time()), "  reading ", basename(f), " rows ", first_row, "-", ifelse(is.na(last_row), "end", last_row))

  # Stream data rows first_row..last_row (they start at line skip_lines + 1 + first_row)
  # with no temp file on disk
  cmd <- sprintf("zcat %s | tail -n +%d", shQuote(f), as.integer(skip_lines + first_row + 1L))
  if (!is.na(last_row)) cmd <- sprintf("%s | head -n %d", cmd, as.integer(last_row - first_row + 1L))
  con <- pipe(cmd, "r")
  repeat {
    t_parse0 <- proc.time()[["elapsed"]]
    lines <- readLines(con, n = batch_size)
    if (length(lines) == 0) break
    df <- read_tsv(
      I(paste0(paste(lines, collapse = "\n"), "\n")),
      col_names = col_names,
      col_types = cols(.default = col_character()),
      quote = "",
      progress = FALSE
    )
    state$t_parse <- state$t_parse + (proc.time()[["elapsed"]] - t_parse0)
    process_batch(df, NULL)
  }
  close(con)

  message(format(Sys.time()), "  done ", basename(f))
}

message("transcripts: ", dbGetQuery(conn, "SELECT COUNT(*) FROM transcript")[[1]],
        " | junctions: ", dbGetQuery(conn, "SELECT COUNT(*) FROM junction")[[1]],
        " | transcript_sample rows: ", dbGetQuery(conn, "SELECT COUNT(*) FROM transcript_sample")[[1]])

dbDisconnect(conn)