## Runs 'bedtools getfasta' on the rows of a BED-like data.frame (columns: chromosome, start, end, name, score, strand) and
## returns its output (V1 = name::coords, V2 = sequence) in the SAME row order as the input.
## - bedtools reads the genome FASTA with one seek per BED row. On a network file system a seek costs milliseconds, so a BED in
##   random order is dominated by waiting for the disk. The rows are therefore processed sorted by chromosome and position
##   (almost sequential reads) and the original order is restored at the end.
## - With cores > 1 the sorted rows are split in contiguous chunks and one bedtools process per chunk runs at the same time
##   (plain shell processes via xargs: R does not fork, so memory is not duplicated).
GetSequencesBedtools <- function(to.BED, bedtools.path, hs.fasta.path, cores = 1L) {
  n <- nrow(to.BED)
  cores <- max(1L, min(as.integer(cores), n %/% 5000L))
  ord <- order(as.character(to.BED[[1]]), as.integer(to.BED[[2]]), method = "radix")
  sorted.BED <- to.BED[ord, , drop = FALSE]
  chunk_id <- if (cores == 1L) rep(1L, n) else cut(seq_len(n), breaks = cores, labels = FALSE)
  rows_by_chunk <- split(seq_len(n), chunk_id)
  k <- length(rows_by_chunk)
  bed_files <- vapply(seq_len(k), function(i) tempfile(pattern = paste0("mes_bed_", i, "_")), character(1))
  seq_files <- vapply(seq_len(k), function(i) tempfile(pattern = paste0("mes_seq_", i, "_")), character(1))
  cmd_file  <- tempfile(pattern = "mes_cmds_")
  on.exit(unlink(c(bed_files, seq_files, cmd_file)), add = TRUE)
  for (i in seq_len(k)) {
    write.table(sorted.BED[rows_by_chunk[[i]], , drop = FALSE], file = bed_files[i], quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)
  }
  writeLines(paste0(bedtools.path, "/bin/bedtools getfasta -name -s -fi ", hs.fasta.path,
                    " -bed ", bed_files, " -tab -fo ", seq_files), cmd_file)
  status <- system(paste0("xargs -P ", max(1L, k), " -I{} sh -c '{}' < ", cmd_file))
  if (status != 0) stop("bedtools getfasta failed (xargs exit status ", status, ")")
  out <- data.table::rbindlist(lapply(seq_files, data.table::fread, header = FALSE))
  out[order(ord)]
}

#' Title
#' Calculates the MaxEntScan scores (http://hollywood.mit.edu/burgelab/maxent/Xmaxentscan_scoreseq.html) for the 9 bp motif sequence around the 
#' 5'ss (i.e. donor splice site) of a given intron and the 23 bp motif sequence around the 3'ss (i.e. acceptor splice site) of a given intron.
#' @param db.introns 
#' @param max.ent.tool.path Local path to the MaxEntScan tool
#' @param hs.fasta.path Local path to the homo sapiens fasta file
#'
#' @return
#' @export
#'
#' @examples
GenerateMaxEntScore <- function(db.introns,
                                max.ent.tool.path,
                                bedtools.path,
                                hs.fasta.path,
                                tmp.dir,
                                keep.unannotated = FALSE,
                                num.cores = NULL){

  logger::log_info("MaxEntScan score - extracting the sequences ...")
  if (is.null(num.cores)) num.cores <- suppressWarnings(as.integer(Sys.getenv("MES_CORES", unset = "1")))
  if (is.na(num.cores) || num.cores < 1) num.cores <- 1L
  logger::log_info("bedtools getfasta: ", num.cores, " core(s) requested.")  

  if (str_detect(db.introns$seqnames[1], "chr")) { 
    db.introns <- db.introns %>% mutate(seqnames = gsub("^chr", "", chr)) 
  } # Ensembl style manually 
  
  if (any(db.introns$seqnames == "M")) { logger::log_info("Error! There's data for chr-MT!") } 
  
  #========================================================================
  # EXTRACT THE GENOMIC SEQUENCES FOR EACH SPLICE SITE
  #========================================================================

  ## 0. Prepare the object ---------------------------------------------------
  
  setDT(db.introns)
  
  db.introns[strand == "+", `:=`(
    donorSeqStart = start - 4, donorSeqStop = start + 5,
    AcceptorSeqStart = end - 20, AcceptorSeqStop = end + 3
  )]
  db.introns[strand == "-", `:=`(
    donorSeqStart = end - 6, donorSeqStop = end + 3,
    AcceptorSeqStart = start - 4, AcceptorSeqStop = start + 19
  )]

  ## Remove rows with unresolved coordinates (e.g. strand == "*") before writing BED
  n_before <- nrow(db.introns)
  resolved_rows <- !is.na(db.introns$donorSeqStart) & !is.na(db.introns$donorSeqStop) &
    !is.na(db.introns$AcceptorSeqStart) & !is.na(db.introns$AcceptorSeqStop)
  db_unresolved <- NULL
  if (keep.unannotated) db_unresolved <- db.introns[which(!resolved_rows)]
  db.introns <- db.introns[which(resolved_rows)]
  
  n_removed <- n_before - nrow(db.introns)
  if (n_removed > 0) {
    if (keep.unannotated) {
      logger::log_info(paste0(n_removed, " row(s) with missing/unresolved strand kept WITHOUT MaxEntScan scores."))
    } else {
      logger::log_info(paste0(n_removed, " row(s) removed due to missing/unresolved strand or coordinates."))
    }
  }
  
  db.introns[1,]
  
  # Fix coordinates at source - cast to integer in data.table BEFORE building to.BED
  db.introns[, donorSeqStart := as.integer(donorSeqStart)]
  db.introns[, donorSeqStop  := as.integer(donorSeqStop)]
  db.introns[, AcceptorSeqStart := as.integer(AcceptorSeqStart)]
  db.introns[, AcceptorSeqStop  := as.integer(AcceptorSeqStop)]

  options(scipen = 999)

  ## 1. Get the genomic sequences for the DONOR splice sites ---------------------------------------------------

  to.BED <- data.frame(
    seqnames = db.introns$seqnames,
    starts   = as.integer(db.introns$donorSeqStart),
    ends     = as.integer(db.introns$donorSeqStop),
    names    = as.character(db.introns$junID),
    scores   = rep(".", nrow(db.introns)),
    strands  = db.introns$strand
  )

  donor_sequences_input <- GetSequencesBedtools(to.BED, bedtools.path, hs.fasta.path, num.cores) %>%
    mutate(junID = gsub("::.*$", "", as.character(V1)))

  # Sanity check
  stopifnot(identical(as.character(donor_sequences_input$junID), as.character(db.introns$junID)))

  db.introns <- cbind(db.introns, donor_sequence = as.character(donor_sequences_input$V2))
  db.introns %>% head()
  
  ## Remove temporary files
  rm(to.BED)
  

  ## 2. Get the genomic sequences for the ACCEPTOR splice sites ---------------------------------------------------

  to.BED <- data.frame(seqnames  =  db.introns$seqnames,
                       starts    =  as.integer(db.introns$AcceptorSeqStart),
                       ends      =  as.integer(db.introns$AcceptorSeqStop),
                       names     =  as.character(db.introns$junID),
                       scores    =  c(rep(".", nrow(db.introns))),
                       strands   =  db.introns$strand)
  
  
  acceptor_sequences_input <- GetSequencesBedtools(to.BED, bedtools.path, hs.fasta.path, num.cores) %>% mutate(junID = gsub("::.*$", "", as.character(V1)))
  
  head(acceptor_sequences_input)
  head(donor_sequences_input)
  
  ## Replaces everything (.*) from the '::' until the end of the string '$'
  # Sanity check
  stopifnot(identical(as.character(acceptor_sequences_input$junID), as.character(db.introns$junID)))
  db.introns <- cbind(db.introns, acceptor_sequence = as.character(acceptor_sequences_input$V2))
  db.introns %>% head()
  
  
  ## Remove temporary files
  rm(to.BED)
  

  #========================================================================
  # GENERATE THE MAXENTSCORE
  #========================================================================
  
  ## 2. Generate the MaxEntScore --------------------------------------------------------------------
  logger::log_info("Generating MaxEntScan score for the donor sequences...")
  
  ## get the sequences
  tmp.file <- tempfile()
  ## get the maxentscan for the 5' splice site
  
  ## check how many sequences contain "N"
  length(grep("N",as.character(db.introns$donor_sequence)))
  
  write.table(gsub("N","A",as.character(db.introns$donor_sequence)),file=tmp.file,row.names=F,col.names=F,quote=F)
  setwd(max.ent.tool.path)
  ss5score <- read.delim(pipe(paste0("perl ", max.ent.tool.path, "/score5.pl ", tmp.file)), header = F)
  identical(as.character(ss5score$V1), gsub("N","A",as.character(db.introns$donor_sequence)))
  db.introns <- cbind(db.introns, ss5score = ss5score$V2)


  logger::log_info("Generating MaxEntScan score for the acceptor sequences...")
  ## get the maxentscan for the 3' splice site
  length(grep("N",as.character(db.introns$acceptor_sequence)))
  
  write.table(gsub("N","A",as.character(acceptor_sequences_input$V2)),file=tmp.file,row.names=F,col.names=F,quote=F)
  ss3score <- read.delim(pipe(paste0("perl ", max.ent.tool.path, "/score3.pl ", tmp.file)),header = F)
  identical(as.character(ss3score$V1),gsub("N","A",as.character(db.introns$acceptor_sequence)))
  db.introns <- cbind(db.introns, ss3score = ss3score$V2)
    
  rm(ss5score, ss3score, tmp.file)
    
  if (!is.null(db_unresolved) && nrow(db_unresolved) > 0) {
    db_unresolved[, `:=`(donor_sequence = NA_character_, acceptor_sequence = NA_character_,
                         ss5score = NA_real_, ss3score = NA_real_)]
    db.introns <- data.table::rbindlist(list(db.introns, db_unresolved), use.names = TRUE, fill = TRUE)
  }
  
  return(db.introns)
}
