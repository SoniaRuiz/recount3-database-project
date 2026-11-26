# Merge per-chunk SQLite databases (v4 schema) into one database.
#
# Usage:
#   Rscript merge_chunk_dbs.R <final_db> <delete_after: TRUE|FALSE> [chunk_db_1 chunk_db_2 ...]
# With no chunk files given, all chunk_NNN.sqlite files in chunk_db_dir are merged.
# Test it first on two chunks with delete_after = FALSE.

library(DBI)
library(RSQLite)

chunk_db_dir <- "/rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/introverse_v2/database/chunk_dbs_v5"

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2)
final_db     <- args[1]
delete_after <- as.logical(args[2])
stopifnot(!is.na(delete_after))

if (length(args) > 2) {
  chunk_dbs <- args[-(1:2)]
} else {
  chunk_dbs <- sort(list.files(chunk_db_dir, pattern = "^chunk_[0-9]+\\.sqlite$", full.names = TRUE))
}
stopifnot(length(chunk_dbs) > 0)
if (file.exists(final_db)) stop("Final database already exists, refusing to overwrite: ", final_db)

conn <- dbConnect(SQLite(), final_db)
invisible(dbExecute(conn, "PRAGMA synchronous = OFF"))

# Same schema as the loader
invisible(dbExecute(conn, '
  CREATE TABLE transcript (
    txID INTEGER PRIMARY KEY,
    chr TEXT,
    transcript_start INTEGER,
    transcript_end INTEGER,
    splice_junctions TEXT,
    UNIQUE (chr, transcript_start, transcript_end, splice_junctions)
  )'))
invisible(dbExecute(conn, '
  CREATE TABLE junction (
    junctionID INTEGER PRIMARY KEY,
    chr TEXT,
    "start" INTEGER,
    "end" INTEGER,
    UNIQUE (chr, "start", "end")
  )'))
invisible(dbExecute(conn, '
  CREATE TABLE transcript_junction (
    txID INTEGER,
    junctionID INTEGER,
    PRIMARY KEY (txID, junctionID)
  )'))
invisible(dbExecute(conn, '
  CREATE TABLE transcript_sample (
    txID INTEGER,
    sampleID INTEGER,
    totalEvidence INTEGER,
    PRIMARY KEY (txID, sampleID)
  )'))

# Sample table: copy once from the first chunk database
invisible(dbExecute(conn, sprintf("ATTACH DATABASE '%s' AS src", chunk_dbs[1])))
invisible(dbExecute(conn, "CREATE TABLE sample AS SELECT * FROM src.sample"))
invisible(dbExecute(conn, "DETACH DATABASE src"))
n_samples_first <- dbGetQuery(conn, "SELECT COUNT(*) FROM sample")[[1]]

sum_tx <- 0

for (f in chunk_dbs) {
  message(format(Sys.time()), "  merging ", basename(f))

  invisible(dbExecute(conn, sprintf("ATTACH DATABASE '%s' AS src", f)))

  # Every chunk must carry the same sample table
  n_samples <- dbGetQuery(conn, "SELECT COUNT(*) FROM src.sample")[[1]]
  if (n_samples != n_samples_first) {
    dbExecute(conn, "DETACH DATABASE src")
    stop("Sample table in ", f, " has ", n_samples, " rows, expected ", n_samples_first)
  }
  sum_tx <- sum_tx + dbGetQuery(conn, "SELECT COUNT(*) FROM src.transcript")[[1]]

  ok <- tryCatch({
    dbBegin(conn)

    dbExecute(conn, '
      INSERT OR IGNORE INTO main.transcript (chr, transcript_start, transcript_end, splice_junctions)
      SELECT chr, transcript_start, transcript_end, splice_junctions
      FROM src.transcript ORDER BY txID')

    dbExecute(conn, '
      INSERT OR IGNORE INTO main.junction (chr, "start", "end")
      SELECT chr, "start", "end" FROM src.junction ORDER BY junctionID')

    dbExecute(conn, '
      INSERT OR IGNORE INTO main.transcript_junction (txID, junctionID)
      SELECT mt.txID, mj.junctionID
      FROM src.transcript_junction tj
      JOIN src.transcript st ON st.txID = tj.txID
      JOIN src.junction sj ON sj.junctionID = tj.junctionID
      JOIN main.transcript mt ON mt.chr = st.chr
                             AND mt.transcript_start = st.transcript_start
                             AND mt.transcript_end = st.transcript_end
                             AND mt.splice_junctions = st.splice_junctions
      JOIN main.junction mj ON mj.chr = sj.chr AND mj."start" = sj."start" AND mj."end" = sj."end"')

    dbExecute(conn, '
      INSERT OR IGNORE INTO main.transcript_sample (txID, sampleID, totalEvidence)
      SELECT mt.txID, ts.sampleID, ts.totalEvidence
      FROM src.transcript_sample ts
      JOIN src.transcript st ON st.txID = ts.txID
      JOIN main.transcript mt ON mt.chr = st.chr
                             AND mt.transcript_start = st.transcript_start
                             AND mt.transcript_end = st.transcript_end
                             AND mt.splice_junctions = st.splice_junctions')

    dbCommit(conn)
    TRUE
  }, error = function(e) {
    message("ERROR while merging ", f, ": ", conditionMessage(e))
    try(dbRollback(conn), silent = TRUE)
    FALSE
  })

  invisible(dbExecute(conn, "DETACH DATABASE src"))
  if (!ok) stop("Merge failed on ", f, " - nothing was deleted for this file.")

  if (delete_after) file.remove(f)
}

# The app looks transcripts up by junctionID, which the primary key does not cover
message(format(Sys.time()), "  creating index on transcript_junction(junctionID)")
invisible(dbExecute(conn, "CREATE INDEX idx_transcript_junction_junctionID ON transcript_junction (junctionID)"))

message("sum of per-chunk transcripts: ", sum_tx,
        " | merged transcripts: ", dbGetQuery(conn, "SELECT COUNT(*) FROM transcript")[[1]],
        " | junctions: ", dbGetQuery(conn, "SELECT COUNT(*) FROM junction")[[1]],
        " | transcript_junction rows: ", dbGetQuery(conn, "SELECT COUNT(*) FROM transcript_junction")[[1]],
        " | transcript_sample rows: ", dbGetQuery(conn, "SELECT COUNT(*) FROM transcript_sample")[[1]])

dbDisconnect(conn)
