# Merge per-chunk SQLite databases into one database, in resumable stages.
#
# Usage:
#   Rscript 34_merge_chunk_dbs.R <final_db> <delete_after> <create_index> <max_hours> [chunk_db ...]
#
#   final_db      database to create or continue. A table in it ('merged_sources') records
#                 which source databases are already merged, so the script can be run again.
#   delete_after  TRUE/FALSE: delete each source database once it is safely merged
#   create_index  TRUE/FALSE: build the transcript_junction(junctionID) index. Only done when
#                 no source is left to merge (otherwise the script exits with status 2).
#   max_hours     stop starting new source databases after this many hours
#                 (at least one source is always merged per run)
#   chunk_db ...  source databases; if none are given, every chunk_NNN[_pP].sqlite found in
#                 chunk_db_dir is used

library(DBI)
library(RSQLite)

chunk_db_dir <- "/rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/introverse_v2/database/chunk_dbs"

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 4)
final_db     <- args[1]
delete_after <- as.logical(args[2])
create_index <- as.logical(args[3])
max_hours    <- as.numeric(args[4])
stopifnot(!is.na(delete_after), !is.na(create_index), !is.na(max_hours))

if (length(args) > 4) {
  chunk_dbs <- args[-(1:4)]
} else {
  chunk_dbs <- sort(list.files(chunk_db_dir, pattern = "^chunk_[0-9]+(_p[0-9]+)?\\.sqlite$", full.names = TRUE))
}

start_time <- Sys.time()
conn <- dbConnect(SQLite(), final_db)
invisible(dbExecute(conn, "PRAGMA synchronous = OFF"))
invisible(dbExecute(conn, "PRAGMA cache_size = -4000000"))   # about 4 GB of SQLite page cache

# Never touch a database that this script did not create: it has tables, but no 'merged_sources'
existing_tables <- dbListTables(conn)
if (length(existing_tables) > 0 && !("merged_sources" %in% existing_tables)) {
  dbDisconnect(conn)
  stop("Refusing to use ", final_db, ": it already contains tables (", paste(existing_tables, collapse = ", "),
       ") but was not created by this script. Use a new file name for the merged database.")
}

# Schema (only created the first time)
invisible(dbExecute(conn, '
  CREATE TABLE IF NOT EXISTS transcript (
    txID INTEGER PRIMARY KEY,
    chr TEXT,
    transcript_start INTEGER,
    transcript_end INTEGER,
    splice_junctions TEXT,
    UNIQUE (chr, transcript_start, transcript_end, splice_junctions)
  )'))
invisible(dbExecute(conn, '
  CREATE TABLE IF NOT EXISTS junction (
    junctionID INTEGER PRIMARY KEY,
    chr TEXT,
    "start" INTEGER,
    "end" INTEGER,
    UNIQUE (chr, "start", "end")
  )'))
invisible(dbExecute(conn, '
  CREATE TABLE IF NOT EXISTS transcript_junction (
    txID INTEGER,
    junctionID INTEGER,
    PRIMARY KEY (txID, junctionID)
  )'))
invisible(dbExecute(conn, '
  CREATE TABLE IF NOT EXISTS transcript_sample (
    txID INTEGER,
    sampleID INTEGER,
    totalEvidence INTEGER,
    PRIMARY KEY (txID, sampleID)
  )'))
invisible(dbExecute(conn, '
  CREATE TABLE IF NOT EXISTS merged_sources (
    source TEXT PRIMARY KEY,
    merged_at TEXT
  )'))

already_merged <- dbGetQuery(conn, "SELECT source FROM merged_sources")$source
todo <- chunk_dbs[!(basename(chunk_dbs) %in% already_merged)]
message(format(Sys.time()), "  sources given: ", length(chunk_dbs),
        " | already merged: ", length(chunk_dbs) - length(todo),
        " | to merge in this run (time permitting): ", length(todo))

n_merged <- 0
sum_tx <- 0

for (f in todo) {

  elapsed_h <- as.numeric(difftime(Sys.time(), start_time, units = "hours"))
  if (n_merged > 0 && elapsed_h > max_hours) {
    message(format(Sys.time()), "  time budget of ", max_hours, " h reached, stopping before ", basename(f))
    break
  }

  message(format(Sys.time()), "  merging ", basename(f))
  invisible(dbExecute(conn, sprintf("ATTACH DATABASE '%s' AS src", f)))

  ok <- tryCatch({
    dbBegin(conn)

    # The sample table is the same in every source: copy it once, check it afterwards
    if (!dbExistsTable(conn, "sample")) {
      dbExecute(conn, "CREATE TABLE sample AS SELECT * FROM src.sample")
    } else {
      n_final <- dbGetQuery(conn, "SELECT COUNT(*) FROM main.sample")[[1]]
      n_src   <- dbGetQuery(conn, "SELECT COUNT(*) FROM src.sample")[[1]]
      if (n_final != n_src) stop("sample table has ", n_src, " rows, expected ", n_final)
    }

    # Rows are inserted in index order, which keeps the inserts into the big indexes local
    dbExecute(conn, '
      INSERT OR IGNORE INTO main.transcript (chr, transcript_start, transcript_end, splice_junctions)
      SELECT chr, transcript_start, transcript_end, splice_junctions
      FROM src.transcript
      ORDER BY chr, transcript_start, transcript_end, splice_junctions')

    dbExecute(conn, '
      INSERT OR IGNORE INTO main.junction (chr, "start", "end")
      SELECT chr, "start", "end"
      FROM src.junction
      ORDER BY chr, "start", "end"')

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

    # Recorded in the same transaction as the data: a source is either fully merged or not at all
    dbExecute(conn, "INSERT INTO main.merged_sources (source, merged_at) VALUES (?, ?)",
              params = list(basename(f), format(Sys.time())))

    sum_tx <- sum_tx + dbGetQuery(conn, "SELECT COALESCE(MAX(rowid), 0) FROM src.transcript")[[1]]

    dbCommit(conn)
    TRUE
  }, error = function(e) {
    message("ERROR while merging ", f, ": ", conditionMessage(e))
    try(dbRollback(conn), silent = TRUE)
    FALSE
  })

  invisible(dbExecute(conn, "DETACH DATABASE src"))
  if (!ok) stop("Merge failed on ", f, " - it was rolled back and nothing was deleted for it.")

  n_merged <- n_merged + 1
  if (delete_after) file.remove(f)
}

remaining <- length(todo) - n_merged

if (create_index) {
  if (remaining == 0) {
    message(format(Sys.time()), "  creating index on transcript_junction(junctionID)")
    invisible(dbExecute(conn, "CREATE INDEX IF NOT EXISTS idx_transcript_junction_junctionID ON transcript_junction (junctionID)"))
  } else {
    message("NOT creating the index: ", remaining, " source(s) still to merge")
  }
}

# MAX(rowid) is used as the row count: it is instant, and no rows are ever deleted
count <- function(tbl) dbGetQuery(conn, sprintf("SELECT COALESCE(MAX(rowid), 0) FROM %s", tbl))[[1]]
message("this run: merged ", n_merged, " source(s), ", sum_tx, " transcripts before de-duplication | ",
        "sources still to merge: ", remaining, " | database now: ",
        "transcripts: ", count("transcript"),
        " | junctions: ", count("junction"),
        " | transcript_junction rows: ", count("transcript_junction"),
        " | transcript_sample rows: ", count("transcript_sample"),
        " | sources merged in total: ", dbGetQuery(conn, "SELECT COUNT(*) FROM merged_sources")[[1]])

dbDisconnect(conn)
if (create_index && remaining > 0) quit(status = 2)