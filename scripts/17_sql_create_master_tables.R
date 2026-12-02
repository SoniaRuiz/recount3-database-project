#' Title
#' Creates the 'intron' and 'novel' master tables
#' @param database.sqlite 
#' @param gtf.path 
#' @param database.folder 
#' @param results.folder 
#'
#' @return
#' @export
#'
#' @examples
SqlCreateMasterTables <- function(database.sqlite,
                                  gtf.path,
                                  database.folder,
                                  results.folder,
                                  dependencies.folder,
                                  recount3.project.IDs,
                                  max.ent.tool.path,
                                  bedtools.path,
                                  hs.fasta.path,
                                  phastcons.bw.path,
                                  cdts.bw.path, 
                                  mane.gtf.path,
                                  utr.introns.path,
                                  circRNA.path,
                                  miRNA.path,
                                  tmp.dir,
                                  discard.minor.introns = F) {
  
  
  ## A) CREATE MASTER 'METADATA' TABLE -----------------------------------------
  ## TODO if table exists and has data inside skip
  
  SqlCreateMasterTableMetadata(database.sqlite,
                               recount3.project.IDs,
                               results.folder)
  
  
  
  
  
  
  ## B) CREATE MASTER 'INTRON' TABLE -------------------------------------------
  
  SqlCreateMasterTableIntron(database.sqlite,
                             gtf.path,
                             database.folder,
                             results.folder,
                             dependencies.folder,
                             max.ent.tool.path,
                             bedtools.path,
                             hs.fasta.path,
                             phastcons.bw.path,
                             cdts.bw.path,
                             mane.gtf.path,
                             utr.introns.path,
                             circRNA.path,
                             miRNA.path,
                             discard.minor.introns)
  
  
  
  ## C) CREATE MASTER 'NOVEL' TABLE
  ## It contains novel 5' and 3' splicing events -------------------------------
  
  SqlCreateMasterTableNovel(database.sqlite,
                            gtf.path,
                            database.folder,
                            results.folder,
                            dependencies.folder,
                            max.ent.tool.path,
                            bedtools.path,
                            hs.fasta.path,
                            phastcons.bw.path,
                            cdts.bw.path,
                            miRNA.path,
                            discard.minor.introns)
  
  
  
  ## D) CREATE MASTER 'OTHER' TABLE 
  ## It contains novel OTHER splicing events -----------------------------------
  
  SqlCreateMasterTableOther(database.sqlite,
                            database.folder,
                            results.folder,
                            dependencies.folder,
                            max.ent.tool.path,
                            bedtools.path,
                            hs.fasta.path,
                            phastcons.bw.path = phastcons.bw.path,
                            cdts.bw.path = cdts.bw.path,
                            miRNA.path = miRNA.path,
                            tmp.dir = tmp.dir)
  
  
  ## E) CREATE BRIDGE COMBO-TRANSCRIPT TABLE N:N -------------------------------
  SqlCreateBridgeTablewTranscript(database.sqlite = database.sqlite,
                                  database.folder = database.folder,
                                  bridge.table.name = "bridge_other_transcript",
                                  origin.master.table = "other")
  
  
  
  
  
  ## F) CREATE BRIDGE INTRON-TRANSCRIPT TABLE N:N ------------------------------
  SqlCreateBridgeTablewTranscript(database.sqlite = database.sqlite,
                                  database.folder = database.folder,
                                  bridge.table.name = "bridge_intron_transcript",
                                  origin.master.table = "intron")
  
  
  
}



#' Title
#' Create metadata table
#' @param database.sqlite Local path to the .sqlite database
#' @param recount3.project.IDs List of recount3 projects 
#' @param results.folder Path to the local folder where the results to read from are stored
#'
#' @return
#' @export
#'
#' @examples
SqlCreateMasterTableMetadata <- function(database.sqlite,
                                         recount3.project.IDs,
                                         results.folder)  {
  
  
  ## Connect the database
  con <- dbConnect(RSQLite::SQLite(), database.sqlite)
  
  if (dbExistsTable(con, "metadata")) {
    logger::log_info("Table 'metadata' already exists!")
    
  } else {
    logger::log_info("WORKING ON 'METADATA' MASTER TABLE ... ")
    
    df_metadata <- map_df(recount3.project.IDs, function(project_id) {
      
      # project_id <- recount3.project.IDs[1]
      
      logger::log_info("getting metadata info from ", project_id, "...")
      
      if (file.exists(paste0(results.folder, "/", project_id, "/base_data/", project_id, "_clusters_used.rds"))) {
        
        if (str_detect(database.sqlite, pattern = "age")) {
          ## Age stratification
          metadata_file <- paste0(results.folder, "/", project_id, "/base_data/", project_id,"_age_samples_metadata.rds") 
        } else {
          if (file.exists(paste0(results.folder, "/", project_id, "/base_data/", project_id,"_samples_metadata.rds"))) {
            metadata_file <- paste0(results.folder, "/", project_id, "/base_data/", project_id,"_samples_metadata.rds")  
          } else {
            metadata_file <- paste0(results.folder, "/", project_id, "/base_data/", project_id,"_samples_raw_metadata.rds") 
          }        
        }
        
        if (file.exists(metadata_file)) {
          metadata_file <- readRDS(file = metadata_file) %>%
            mutate(SRA_project = project_id) 
          
          if (any(names(metadata_file) == "id")) {
            metadata_file <- metadata_file %>% dplyr::select(-id)
          }
          if (str_detect(database.sqlite, pattern = "ROSMAP")) {
            metadata_file <- metadata_file %>% 
              mutate(cluster = cogdx) %>%
              mutate(sample_id = synapseID)
            
          } 
          
          
          metadata_file %>% return()
          
        } else {
          return(NULL)
        }
      }
      
    }) %>% dplyr::select_if(~ !any(is.na(.)))
    
    
    
    
    
    # Generate the SQL string to create the db
    query <- paste0("CREATE TABLE 'metadata' ('id' INTEGER PRIMARY KEY, '",paste(str_replace(names(df_metadata), " ", "_"), collapse = "','"), "')")
    res <- DBI::dbSendQuery(conn = con, statement = query)
    
    # DBI::dbRemoveTable(conn = con, name = "metadata")
    DBI::dbClearResult(res)
    
    names(df_metadata) <- str_replace(names(df_metadata), " ", "_")
    
    ## Populate table ------------------------------------------------------
    DBI::dbAppendTable(conn = con, 
                       name = "metadata", 
                       value = df_metadata %>% tibble::rowid_to_column("id"))
    
    
    
    DBI::dbDisconnect(conn = con)
    logger::log_info(paste0("Table: 'metadata' created!"))
  }
  
}



#' Title
#' Creates the master 'Intron' table, which stores information about all annotated introns found
#' across all samples studied
#' @param database.sqlite 
#' @param gtf.path 
#' @param database.folder 
#' @param results.folder 
#' @param dependencies.folder 
#' @param discard.minor.introns 
#'
#' @return
#' @export
#'
#' @examples
SqlCreateMasterTableIntron <- function(database.sqlite,
                                       gtf.path,
                                       database.folder,
                                       results.folder,
                                       dependencies.folder,
                                       max.ent.tool.path,
                                       bedtools.path,
                                       hs.fasta.path,
                                       phastcons.bw.path,
                                       cdts.bw.path, 
                                       mane.gtf.path,
                                       utr.introns.path,
                                       circRNA.path,
                                       miRNA.path,
                                       discard.minor.introns = F) {
  
  
  ##########################################
  ## LOAD AND TIDY THE PAIR-WISE DISTANCES
  ##########################################
  ## Connect the database
  con <- dbConnect(RSQLite::SQLite(), database.sqlite)
  
  if (dbExistsTable(con, "intron")) {
    logger::log_info("Table 'intron' already exists!")
    
  } else {
    
    logger::log_info("WORKING ON 'INTRON' MASTER TABLE ... ")
    
    if (file.exists(file.path(database.folder, "all_jxn_correct_pairings.rds"))) {
      logger::log_info("Loading the pre-generated data...")
      df_all_distances_pairings <- readRDS(file = file.path(database.folder, "all_jxn_correct_pairings.rds"))
      #df_ambiguous_novel <- readRDS(file = file.path(database.folder, "all_jxn_ambiguous_pairings.rds"))
      df_introns_never <- readRDS(file = file.path(database.folder, "all_jxn_never_misspliced.rds"))
      df_introns_not_paired <- readRDS(file = file.path(database.folder, "all_jxn_not_paired.rds"))
    } else {
      stop("ERROR loading file dependencies!")
    }
    
    ####################################
    ## A) GET ALL INTRONS
    ####################################
    
    ## Get all annotated introns
    logger::log_info("getting the mis-spliced introns...")
    
    df_all_introns <- df_all_distances_pairings %>%
      distinct(ref_junID, .keep_all = T) %>%
      mutate(misspliced = TRUE) %>%
      dplyr::select(ref_junID, seqnames = ref_seq, start = ref_start, strand = ref_strand,
                    end = ref_end, gene_id, tx_id_junction, misspliced) %>%
      GRanges() %>% ## This is to get the width() as calculated by GRanges
      as_tibble()
    
    logger::log_info("getting never mis-spliced introns...")
    
    ## Remove potential * in the junID of the reference introns
    if (any(str_detect(string = df_introns_never$ref_junID, pattern = "\\*"))) {
      stop("ERROR! some never mis-spliced junctions still have an *!")
    }
    
    df_introns_never_tidy <- df_introns_never %>% as_tibble() %>% mutate(misspliced = FALSE) 
    
    logger::log_info("getting the not paired mis-spliced introns...")
    
    ## Remove potential * in the junID of the reference introns
    if (any(str_detect(string = df_introns_never$ref_junID, pattern = "\\*"))) {
      stop("ERROR! some never mis-spliced junctions still have an *!")
    }
    
    df_introns_not_paired_tidy <- df_introns_not_paired %>% as_tibble() %>% mutate(misspliced = FALSE) 
    
    if (intersect(df_introns_not_paired_tidy$ref_junID, df_all_introns$ref_junID) %>% length() > 0) {
      stop("ERROR! Non-paired introns classified as paired!")
    }
    
    # df_introns_parenting_ambiguous <- df_ambiguous_novel %>% 
    #   as_tibble() %>%
    #   mutate(misspliced = "Potentially") %>%
    #   dplyr::filter(!(ref_junID %in% df_all_introns$ref_junID)) %>%
    #   distinct(ref_junID, .keep_all=T)
    
    ## QC
    # if (intersect(df_introns_parenting_ambiguous$ref_junID, df_introns_not_paired_tidy$ref_junID) %>% length() > 0) {
    #   stop("ERROR! Introns parenting ambiguous junctions are classified as non-paired introns!")
    # }
    # if (intersect(df_introns_parenting_ambiguous$ref_junID, df_all_introns$ref_junID) %>% length() > 0) {
    #   stop("ERROR! Introns parenting ambiguous junctions are classified as paired introns!")
    # }
    if (any(df_all_introns$width %>% abs() < 25)) {
      stop("ERROR! some mis-spliced introns are shorter than 25bp!")
    }
    if (any(df_introns_never_tidy$width %>% abs() < 25)) {
      stop("ERROR! some never mis-spliced introns are shorter than 25bp!")
    }
    if (any(df_introns_not_paired_tidy$width %>% abs() < 25)) {
      stop("ERROR! some POTENTIALLY mis-spliced introns are shorter than 25bp!")
    }
    # if (any(df_introns_parenting_ambiguous$width %>% abs() < 25)) {
    #   stop("ERROR! some POTENTIALLY mis-spliced introns are shorter than 25bp!")
    # }
    if (intersect(df_introns_never_tidy$ref_junID, df_all_introns$ref_junID) %>% length() > 0) {
      stop("ERROR! some never mis-spliced introns are mis-spliced!")
    }
    if (intersect(df_introns_not_paired_tidy$ref_junID, df_all_introns$ref_junID) %>% length() > 0) {
      stop("ERROR! some POTENTIALLY mis-spliced introns are CLASSIFIED AS mis-spliced!")
    }
    ## END QC
    
    ## Merge the different types of annotated introns
    df_introns_introverse <- rbind(df_introns_never_tidy, 
                                   df_introns_not_paired_tidy,
                                   df_all_introns)
    
    if (any(str_detect(string = df_introns_introverse$ref_junID, pattern = "\\*" ))) {
      stop("ERROR! Some introns still have an ambiguous '*' strand!")
    }
    if (any(df_introns_introverse$ref_junID %>% duplicated())) {
      stop("ERROR! Duplicated IDs")
    }
    
    
    ######################################
    ## INTRONS - REMOVE AMBIGUOUS INTRONS
    ######################################
    
    logger::log_info("getting the ambiguous introns...")
    
    df_introns_introverse_tidy <- df_introns_introverse %>%
      distinct(ref_junID, .keep_all = T) %>% 
      rowwise() %>%
      mutate(ambiguous = ifelse(gene_id %>% unlist() %>% length() > 1, TRUE, F)) %>%
      ungroup()
    
    ## There should not be any ambiguous introns at this point
    if (any(df_introns_introverse_tidy %>% dplyr::filter(ambiguous == TRUE) %>% nrow() > 0)) {
      message("Removing ",df_introns_introverse_tidy %>% dplyr::filter(ambiguous == TRUE) %>% nrow()," ambiguous introns...")
      df_introns_introverse_tidy <- df_introns_introverse_tidy %>% dplyr::filter(!ambiguous)
    } 
    df_introns_introverse_tidy <- df_introns_introverse_tidy %>% dplyr::select(-ambiguous)
    
    
    logger::log_info(df_introns_introverse_tidy %>% distinct(ref_junID) %>% nrow(), " annotated introns TO BE STORED IN THE DATABASE...")
    
    ######################################
    ## GENES - CREATE GENE TABLE
    ######################################
    
    # Load additional info required to calculated all gene names across the database
    df_all_novel_combos <- readRDS(file = file.path(database.folder, "all_raw_novel_combos.rds"))
    #df_all_ambiguous <- readRDS(file = file.path(database.folder, "all_raw_ambiguous.rds"))
    df_all_unannotated <- readRDS(file = file.path(database.folder, "all_raw_novel_unannotated.rds"))
    
    all_gene_IDs <- c(df_introns_introverse_tidy %>% unnest(gene_id) %>% distinct(gene_id),
                      df_all_novel_combos %>% unnest(gene_id) %>% distinct(gene_id),
                      df_all_unannotated %>% unnest(gene_id) %>% distinct(gene_id)) %>% 
      unlist %>% unique() %>% sort
    
    all_tx_IDs <- c(df_introns_introverse_tidy %>% unnest(tx_id_junction) %>% distinct(tx_id_junction),
                    df_all_novel_combos %>% unnest(tx_id_junction) %>% distinct(tx_id_junction),
                    df_all_unannotated %>% unnest(tx_id_junction) %>% distinct(tx_id_junction)) %>% 
      unlist %>% unique() %>% sort()
    
    # logger::log_info("loading GRCh38 reference...")
    
    ## Only the transcript lines are needed for the 'gene' and 'transcript' tables.
    ## Chromosome names are converted to Ensembl style (1, 2, ..., X, Y, MT), as in the rest of the pipeline.
    hg38_all <- rtracklayer::import(con = gtf.path, format = "gtf", feature.type = "transcript")
    GenomeInfoDb::seqlevelsStyle(hg38_all) <- "Ensembl"
    hg38_all <- hg38_all %>% as_tibble()
    
    ## The junction tables carry the collapsed gene IDs (see CollapseGeneIds()), whereas every transcript
    ## keeps the gene_id of its own source record. The gene table must hold both, otherwise the transcripts
    ## whose gene was collapsed would be dropped when the foreign key to the gene table is added.
    all_gene_IDs <- union(all_gene_IDs,
                          hg38_all %>% dplyr::filter(transcript_id %in% all_tx_IDs) %>% dplyr::pull(gene_id) %>% unique()) %>% 
      sort()
    
    hg38_tidy <- hg38_all %>% dplyr::filter(gene_id %in% all_gene_IDs)
    rm(hg38_all)
    
    SqlCreateMasterTableGene(database.sqlite = database.sqlite, hg38 = hg38_tidy)
    
    ######################################
    ## TX_JUNCTION - CREATE TX TABLE
    ######################################
    
    SqlCreateMasterTableTranscript(database.sqlite = database.sqlite,
                                   hg38 = hg38_tidy,
                                   mane.gtf.path = mane.gtf.path,
                                   gene.ids = all_gene_IDs,
                                   dependencies.folder = dependencies.folder, 
                                   tx.ids = all_tx_IDs)
    
    rm(hg38_tidy)
    rm(all_tx_IDs)
    rm(all_gene_IDs)
    rm(df_all_unannotated)
    rm(df_all_novel_combos)
    gc()
    
    
    ######################################
    ## INTRONS - ADD miRNA INFO 
    ######################################
    logger::log_info("Adding microRNA info...")
    df_introns_introverse_gr <- AddMicroRNAInfo(df_introns_introverse_tidy %>% GRanges(),
                                                miRNA.path)
    message(df_introns_introverse_gr %>% as_tibble %>% filter(is_miRNA == TRUE) %>% nrow,
            " introns overlapping microRNA sequences")
    
    rm(df_introns_introverse_tidy)
    gc()
    
    ######################################
    ## INTRONS - ADD circular RNA INFO 
    ######################################
    
    logger::log_info("Adding circularRNA info...")
    df_introns_introverse_gr <- AddCircularRNAInfo(df_introns_introverse_gr,
                                                   circRNA.path)
    message(df_introns_introverse_gr %>% as_tibble %>% filter(is_ciRNA == T) %>% nrow,
            " introns overlapping cirRNA sequences")
    
    ######################################
    ## INTRONS - ADD UTR INFO 
    ######################################
    
    logger::log_info("Adding UTR info...")
    df_introns_introverse_gr <- AddUTRInfo(df_introns_introverse_gr, 
                                           utr.introns.path,
                                           gtf.path)
    
    message(df_introns_introverse_gr %>% as_tibble() %>% filter(is_utr == T) %>% nrow,
            " introns located within UTR sequences")
    
    
    
    df_introns_introverse_tb <- df_introns_introverse_gr %>% as_tibble()
    rm(df_introns_introverse_gr)
    gc()
    
    ######################################
    ## INTRONS - ADD MAXENTSCAN INFO 
    ######################################
    
    logger::log_info("adding MaxEntScan info ...")
    
    wd <- getwd()
    
    if (!file.exists(file.path(dependencies.folder, "Homo_sapiens.GRCh38.dna.primary_assembly.fa"))) {
      stop("ERROR! File dependency 'Homo_sapiens.GRCh38.dna.primary_assembly.fa' does not exist within the specified dependencies folder.")
    } 
    
    ## Add MaxEntScan score to the split reads
    df_introns_introverse_ME <- GenerateMaxEntScore(db.introns = df_introns_introverse_tb %>% dplyr::rename(junID = ref_junID) %>% distinct(junID, .keep_all = T),
                                                    max.ent.tool.path,
                                                    bedtools.path,
                                                    hs.fasta.path)
    rm(df_introns_introverse_tb)
    gc()
    
    df_introns_introverse_ME_gr <- df_introns_introverse_ME %>% 
      as_tibble() %>% 
      dplyr::select(-c(donorSeqStart, donorSeqStop, AcceptorSeqStart, AcceptorSeqStop)) %>%
      dplyr::rename(ref_donor_sequence = donor_sequence, ref_acceptor_sequence = acceptor_sequence) %>%
      GRanges()
    
    seqlevelsStyle(df_introns_introverse_ME_gr) <- "UCSC"
    mcols(df_introns_introverse_ME_gr)[["ref_junID"]] <- as.character(df_introns_introverse_ME_gr)
    
    setwd(wd)
    
    if ((setdiff(df_introns_introverse_ME_gr$junID, df_introns_introverse_ME_gr$ref_junID) %>% length()) > 0) {
      stop("ERROR! Junction coordinates have been mixed up!")}
    
    df_all_introns_gr <- df_introns_introverse_ME_gr %>% 
      as_tibble %>%
      dplyr::select(-one_of("junID", "ref_ss5score", "ref_ss3score")) %>% 
      dplyr::rename(ref_mes5ss = ss5score, ref_mes3ss = ss3score) %>%
      dplyr::relocate(ref_junID) %>%
      dplyr::relocate(c(ref_mes5ss, ref_mes3ss), .after = tx_id_junction ) %>% 
      distinct(ref_junID, .keep_all = T) %>% 
      dplyr::rename("junID" = "ref_junID") %>% 
      GRanges()
    
    ##rm(df_introns_introverse_ME_gr)
    #gc()
    
    ################################################
    ## INTRONS - ADD THE CONSERVATION AND CDTS INFO
    ################################################
    
    logger::log_info("adding CDTS and Conservation scores...")
    
    seqlevelsStyle(df_all_introns_gr) <- "UCSC"
    df_all_introns_w_scores_gr <- GenerateCdtsPhastconsScores(dependencies.folder = dependencies.folder,
                                                              phastcons.bw.path = phastcons.bw.path,
                                                              cdts.bw.path = cdts.bw.path,
                                                              db.introns = df_all_introns_gr,
                                                              intron.size = 100, 
                                                              phastcons.type = 17)
    options(width=170)
    df_all_introns_w_scores_tb <- df_all_introns_w_scores_gr %>% 
      as_tibble() %>% 
      dplyr::rename("ref_junID" = "junID") %>% 
      mutate_if(is.numeric, ~replace_na(., 0))
    
    rm(df_all_introns_w_scores_gr)
    gc()
    
    ######################################
    ## INTRONS - ADD CLINVAR DATA
    ######################################
    
    logger::log_info("adding the ClinVar data...")
    df_all_introns_gr <- AddClinvarData(db.introns = df_all_introns_w_scores_tb, dependencies.folder = dependencies.folder)
    df_all_introns_gr %>% as_tibble %>% dplyr::count(clinvar)
    rm(df_all_introns)
    gc()
    
    ######################################
    ## INTRONS - ADD THE INTRON TYPE
    ## This intron type corresponds to whether the intron is 
    ## spliced out by the minor or the major spliceosome
    ######################################
    
    logger::log_info("adding the IAOD intron data...")
    
    ## Load intron U12 type file and convert to GRanges
    u12_introns <- rtracklayer::import(file.path(dependencies.folder, "GRCh38_U12.bed"), format = "bed")
    u12_introns_gr <- as(u12_introns, "GRanges")
    seqlevelsStyle(u12_introns_gr) <- "UCSC"
    
    ## Add a new column to incorporate info about intron type
    elementMetadata(df_all_introns_gr)[, "u2_intron"] = T
    
    ## GET MINOR INTRON OVERLAP
    logger::log_info("Getting junctions spliced out by the minor spliceosome.")
    overlaps <- GenomicRanges::findOverlaps(query = u12_introns_gr,
                                            subject = df_all_introns_gr,
                                            maxgap = 1,
                                            ignore.strand = FALSE, 
                                            type = "equal")
    
    logger::log_info(queryHits(overlaps) %>% length(), " introns spliced by the minor spliceosome!")
    df_all_introns_gr[subjectHits(overlaps),]$u2_intron <- F
    
    if (which(df_all_introns_gr$u2_intron == F) %>% length() != (subjectHits(overlaps) %>% unique) %>% length()) {
      stop("ERROR! Minor spliceosomal introns have not been added adequately!")
    }
    
    ## Discard introns spliced out by the minor spliceosome. Comment out to avoid applying this filter.
    df_all_introns_tidy <- df_all_introns_gr %>% as_tibble()
    #rm(df_all_introns_gr)
    
    if (discard.minor.introns) {
      df_all_introns_tidy <- df_all_introns_tidy %>% filter(u2_intron == T) %>% dplyr::select(-u2_intron)
    }
    
    logger::log_info(df_all_introns_tidy$ref_junID %>% unique %>% length(), " introns to be stored!")
    
    
    #########################################
    ## INTRONS - ADD THE % TRANSCRIPT BIOTYPE
    ## Given that each intron might belong to multiple transcripts, we want to 
    ## check how many of them are protein coding
    #########################################
    
    df_biotype_junID <- readRDS(file = file.path(database.folder, "all_split_reads_qc_level1_PC_biotype.rds")) %>% as_tibble()
    
    #if (any(str_detect(df_biotype_junID$junID, pattern = "\\*"))) { stop("Still junctions with * as strand!") }
    
    df_all_introns_tidy <- df_all_introns_tidy %>%
      inner_join(y = df_biotype_junID %>% dplyr::select(junID, protein_coding),
                 by = c("ref_junID" = "junID"))
    
    logger::log_info(df_all_introns_tidy$ref_junID %>% unique %>% length(), " final introns to be stored!")
    
    ######################################
    ## INTRON MASTER TABLE 
    ## CREATE AND POPULATE THE TABLE
    ######################################
    
    df_all_introns_tidy %>% names()
    
    query <- paste0("CREATE TABLE IF NOT EXISTS 'intron'",
                    "(ref_junID NUMERIC PRIMARY KEY NOT NULL,
                    ref_coordinates TEXT NOT NULL, 
                    
                    seqnames TEXT NOT NULL,
                    start NUMERIC NOT NULL,
                    end NUMERIC NOT NULL,
                    strand TEXT NOT NULL, 
                    
                    ref_length INTEGER NOT NULL, 
                    ref_mes5ss DOUBLE NOT NULL, 
                    ref_mes3ss DOUBLE NOT NULL, 
                    
                    mean_phastCons17way5ss_100 DOUBLE NOT NULL, 
                    mean_phastCons17way3ss_100 DOUBLE NOT NULL, 
                    
                    mean_CDTS5ss_100 DOUBLE NOT NULL, 
                    mean_CDTS3ss_100 DOUBLE NOT NULL, 
                    
                    ref_donor_sequence TEXT NOT NULL,
                    ref_acceptor_sequence TEXT NOT NULL,
                    
                    u2_intron BOOL,
                    clinvar BOOL NOT NULL, 
                    protein_coding DOUBLE NOT NULL, 

                    is_miRNA BOOL NOT NULL,
                    is_ciRNA BOOL NOT NULL,
                    is_utr BOOL NOT NULL,
                    utr_type TEXT,

                    gene_id TEXT NOT NULL,
                    
                    misspliced BOOL NOT NULL)")
    
    
    # con <- DBI::dbConnect(drv = RSQLite::SQLite(), dbname = database.sqlite)
    
    # dbListTables(con)
    # DBI::dbRemoveTable(conn = con, 'intron')
    
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    logger::log_info("'Intron' table created!")
    
    
    
    ## POPULATE INTRON TABLE ----------------------------------------------------
    
    df_all_introns_tidy_final <- df_all_introns_tidy %>% 
      dplyr::rename(ref_length = width, ref_coordinates = ref_junID) %>%
      distinct(ref_coordinates, .keep_all = T) %>%
      dplyr::arrange(ref_coordinates) %>%
      tibble::rowid_to_column("ref_junID") %>% 
      unnest(gene_id)
    
    if (all(df_all_introns_tidy_final$misspliced == T)) {
      stop("ERROR! all introns classified as misspliced!")
    }
    
    # Don't store 'tx_id_junction' on the table, but keep it to store it later on on the object 'file.path(database.folder, "all_annotated_introns_stored.rds")'
    # that will be used in the N:N bridge table
    DBI::dbAppendTable(conn = con, name = "intron", value = df_all_introns_tidy_final %>% dplyr::select(-c(tx_id_junction)) )
    logger::log_info("'Intron' master table populated! ", df_all_introns_tidy_final %>% distinct(ref_junID) %>% nrow(), " annotated introns stored!" )
    
    
    ## CREATE INDEXES TO SPEED UP QUERIES ------------------------------------------
    
    query <- paste0("CREATE UNIQUE INDEX 'index_intron' ON 'intron'(ref_junID)");
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    query <- paste0("CREATE UNIQUE INDEX 'index_intron_coord' ON 'intron'(ref_coordinates)");
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    query <- paste0("CREATE UNIQUE INDEX 'index_intron_position' ON 'intron'(seqnames,start,end,strand)");
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    
    
    saveRDS(object = df_all_introns_tidy_final, file = file.path(database.folder, "all_annotated_introns_stored.rds"))
    
    DBI::dbDisconnect(con)
  }
}


#' Title
#' Creates the master table 'gene'
#' @param database.sqlite Local path to the .sqlite databse
#' @param hg38 Human genome. Needed to extract info about the transcripts to be stored.
#' @param gene.ids List of Ensembl gene IDs
#'
#' @return
#' @export
#'
#' @examples
SqlCreateMasterTableGene <- function(database.sqlite, 
                                     hg38) {
  
  
  con <- dbConnect(RSQLite::SQLite(), database.sqlite)
  
  if (dbExistsTable(con, "gene")) {
    logger::log_info("Table 'gene' already exists!")
    
  } else {
    logger::log_info("WORKING ON 'GENE' MASTER TABLE ... ")
    con <- dbConnect(RSQLite::SQLite(), database.sqlite)
    
    DBI::dbExecute(conn = con, statement = "PRAGMA foreign_keys=1")
    
    
    ## The URA GTF has no 'gene' lines: gene coordinates, name and biotype are derived from its transcript lines
    hg38_genes <- hg38 %>%
      dplyr::filter(type == "transcript") %>%
      dplyr::group_by(gene_id) %>%
      dplyr::summarise(n_chr_strand = dplyr::n_distinct(seqnames, strand),
                       seqnames = dplyr::first(seqnames),
                       strand = dplyr::first(strand),
                       start = min(start),
                       end = max(end),
                       gene_name = dplyr::first(gene_name),
                       gene_biotype = dplyr::first(gene_biotype),
                       n_transcripts = dplyr::n(),
                       .groups = "drop")
    
    if (any(hg38_genes$n_chr_strand > 1)) {
      stop("ERROR! Some genes have transcripts on different chromosomes or strands.")
    }
    
    hg38_tidy_final <- hg38_genes %>%
      dplyr::select(-n_chr_strand) %>%
      dplyr::mutate(width = end - start + 1L) %>%
      as_tibble() %>%
      arrange(seqnames, start, end) %>%
      dplyr::relocate(c(seqnames, start, end, strand, width)) %>% 
      tibble::rowid_to_column("id")
    
    
    rm(hg38_genes)
    gc()
    
    ## CREATE GENE_NAME TABLE
    sql_statement <- paste0("CREATE TABLE IF NOT EXISTS 'gene'", 
                            "(id INTEGER PRIMARY KEY NOT NULL,
                            seqnames TEXT NOT NULL,
                            start INTEGER NOT NULL,
                            end INTEGER NOT NULL, 
                            strand TEXT NOT NULL, 
                            width INTEGER NOT NULL,
                            gene_id TEXT NOT NULL,
                            gene_name TEXT,
                            n_transcripts INTEGER NOT NULL,
                            gene_biotype TEXT NOT NULL)")
    res <- DBI::dbSendQuery(con, sql_statement)
    DBI::dbClearResult(res)
    
    ## POPULATE GENE TABLE
    
    DBI::dbAppendTable(conn = con, name = "gene", value = hg38_tidy_final)
    
    logger::log_info("'Gene' table created and populated! ", hg38_tidy_final %>% nrow(), " genes stored.")
    
    # DBI::dbRemoveTable(conn = con, name = "gene")
    
    ## CREATE INDEXES ---------------------------------------------------
    
    query <- paste0("CREATE UNIQUE INDEX 'index_gene_id' ON 'gene'(id)");
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    
    query <- paste0("CREATE UNIQUE INDEX 'index_gene_ensembl_id' ON 'gene'(gene_id,gene_name)");
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    
    DBI::dbDisconnect(con)
  }
}


#' Title
#' Create master table 'transcript'
#' @param database.sqlite Local path to the .sqlite database
#' @param gene.ids List of gene Ensembl IDs
#' @param hg38 Human genome. Needed to extract info about the transcripts to be stored.
#' @param tx.ids List of transcript Ensembl IDs
#'
#' @return
#' @export
#'
#' @examples
SqlCreateMasterTableTranscript  <- function(database.sqlite,
                                            gene.ids,
                                            dependencies.folder,
                                            mane.gtf.path,
                                            hg38,
                                            tx.ids) {
  
  con <- dbConnect(RSQLite::SQLite(), database.sqlite)
  
  if (dbExistsTable(con, "transcript")) {
    logger::log_info("Table 'transcript' already exists!")
    
  } else {
    logger::log_info("WORKING ON 'TRANSCRIPT' MASTER TABLE ... ")
    
    
    ## Connect database ----------------------------------------------------------
    
    # con <- dbConnect(RSQLite::SQLite(), database.sqlite)
    DBI::dbListTables(conn = con)
    DBI::dbExecute(conn = con, statement = "PRAGMA foreign_keys=1")
    
    ## Load MANE transcripts -----------------------------------------------------
    
    hg_mane_transcripts <- rtracklayer::import(con = file.path(mane.gtf.path)) %>%
      as_tibble() %>%
      dplyr::select(-c(source, score, phase, gene_id, gene_type, tag, protein_id,
                       db_xref, transcript_type, exon_id, exon_number, width)) %>%
      mutate(transcript_id = transcript_id %>% str_sub(start = 1, end = 15)) %>%
      drop_na() %>%
      dplyr::filter(type == "transcript") %>%
      distinct(transcript_id) %>%
      mutate(MANE = T)
    
    
    
    ## The URA GTF has no transcript_support_level (it is an Ensembl-only attribute)
    if (!"transcript_support_level" %in% colnames(hg38)) {
      logger::log_warn("The GTF has no 'transcript_support_level': TSL is set to 10 for all transcripts.")
      hg38$transcript_support_level <- NA_character_
    }
    
    ## GET TRANSCRIPT ID
    hg38_transcripts_gene <- hg38 %>%
      as_tibble() %>%
      dplyr::filter(transcript_id %in% tx.ids, 
                    type == "transcript") %>%
      dplyr::select(seqnames, start, end, width, strand, 
                    transcript_id, TSL = transcript_support_level, gene_id, transcript_biotype) %>%
      mutate(TSL = str_sub(TSL, start = 1, end = 2) %>% as.integer())
    
    hg38_transcripts_gene[is.na(hg38_transcripts_gene[,"TSL"]),"TSL"] <- 10
    
    
    ## ADD MANE INFO
    ## MANE IDs are Ensembl IDs without version; GENCODE-derived URA transcripts carry a version, so match on the first 15 characters
    hg38_transcripts_gene_mane <- hg38_transcripts_gene %>%
      mutate(tx_key = str_sub(transcript_id, start = 1, end = 15)) %>%
      left_join(y = hg_mane_transcripts %>% dplyr::rename(tx_key = transcript_id), by = "tx_key") %>%
      dplyr::select(-tx_key)
    hg38_transcripts_gene_mane[is.na(hg38_transcripts_gene_mane[,"MANE"]),"MANE"] <- F
    
    
    ## ADD THE GENE FOREING KEY
    logger::log_info("Adding GENE foreing key to the transcripts...")
    
    
    ## Get genes from master gene table
    db_genes <- dbGetQuery(con, statement = paste0("SELECT id, gene_id FROM 'gene'")) %>% as_tibble()
    
    
    ## Add the GENE ID for the foreign key
    hg38_transcripts_final <- hg38_transcripts_gene_mane %>%
      inner_join(db_genes %>% dplyr::select(id, gene_id), by = "gene_id") %>%
      dplyr::select(-gene_id) %>%
      dplyr::rename(gene_id = id) %>% 
      tibble::rowid_to_column("id") 
    
    
    ####################################
    ## CREATE TRANSCRIPT TABLE AND POPULATE
    ####################################
    
    query <- paste0("CREATE TABLE IF NOT EXISTS 'transcript'",
                    "(id NUMERIC NOT NULL,
                    seqnames TEXT NOT NULL,
                    start INTEGER NOT NULL,
                    end INTEGER NOT NULL, 
                    strand TEXT NOT NULL, 
                    width INTEGER NOT NULL,
                    transcript_id TEXT NOT NULL,
                    TSL NUMERIC NOT NULL, 
                    MANE BOOL NOT NULL, 
                    transcript_biotype TEXT NOT NULL, 
                    gene_id INTEGER NOT NULL,
                    PRIMARY KEY (id),
                    FOREIGN KEY (gene_id) REFERENCES 'gene'(id))")
    
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    
    # logger::log_info("'Transcript' table created!")
    
    if (any(duplicated(hg38_transcripts_final$transcript_id))) {
      stop("ERROR! some novel junctions are duplicated")
    }
    DBI::dbAppendTable(conn = con, name = "transcript", value = hg38_transcripts_final)
    
    # logger::log_info("'Transcript' table populated!") 
    logger::log_info("'Transcript' table created and populated! ", hg38_transcripts_final %>% nrow(), " transcripts stored.")
    
    
    ## CREATE INDEXES ---------------------------------------------------
    
    query <- paste0("CREATE UNIQUE INDEX 'index_transcript_id' ON 'transcript'(id)");
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    
    query <- paste0("CREATE UNIQUE INDEX 'index_transcript_ensembl_id' ON 'transcript'(transcript_id)");
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    
    
    DBI::dbDisconnect(con)
  }
}



#' Title
#' Creates the master 'Novel' table, which stores information about all novel 5' and 3' splicing events found
#' across all samples studied
#' @param database.sqlite 
#' @param gtf.path 
#' @param database.folder 
#' @param results.folder 
#' @param dependencies.folder 
#' @param discard.minor.introns 
#'
#' @return
#' @export
#'
#' @examples
SqlCreateMasterTableNovel <- function(database.sqlite,
                                      gtf.path,
                                      database.folder,
                                      results.folder,
                                      dependencies.folder,
                                      max.ent.tool.path,
                                      bedtools.path,
                                      hs.fasta.path,
                                      phastcons.bw.path,
                                      cdts.bw.path, 
                                      miRNA.path,
                                      discard.minor.introns = F) {
  
  con <- dbConnect(RSQLite::SQLite(), database.sqlite)
  
  if (dbExistsTable(con, "novel")) {
    logger::log_info("Table 'novel' already exists!")
    
  } else {  
    
    logger::log_info("WORKING ON 'NOVEL' MASTER TABLE ... ")
    
    ## Load human ref transcriptome ----------------------------------------------
    hg38 <- rtracklayer::import(con = gtf.path)
    
    ## Connect to the database and get intron info -------------------------------
    db_introns <- dbGetQuery(con, "SELECT ref_junID, ref_coordinates FROM 'intron'") %>% as_tibble()
    
    
    ##########################################
    ## LOAD AND TIDY THE PAIR-WISE DISTANCES
    ##########################################
    
    if (file.exists(file.path(database.folder, "all_jxn_correct_pairings.rds"))) {
      logger::log_info("loading the pre-generated data...")
      df_all_distances_pairings <- readRDS(file = file.path(database.folder, "all_jxn_correct_pairings.rds"))
    } else {
      stop("ERROR loading file dependencies!")
    }
    
    
    
    ## Only keep novel junctions from annotated introns already stored on the database
    df_all_novel_raw_tidy <- df_all_distances_pairings %>%
      mutate(start = novel_start %>% as.integer(), end = novel_end %>% as.integer()) %>%
      dplyr::select(seqnames = novel_seq, start, end, strand = novel_strand,
                    novel_junID, ref_junID, novel_type = type, distance) %>%
      distinct(novel_junID, .keep_all = T) %>%
      filter(ref_junID %in% db_introns$ref_coordinates)
    
    
    ## Add MaxEntScan score to the split reads
    logger::log_info("Adding MaxEntScan scores to the NOVEL JUNCTONS...")
    wd <- getwd()
    
    df_all_novel_ME <- GenerateMaxEntScore(db.introns = df_all_novel_raw_tidy %>% dplyr::rename(junID = novel_junID) %>% distinct(junID, .keep_all = T),
                                           max.ent.tool.path,
                                           bedtools.path,
                                           hs.fasta.path)
    
    df_all_novel_ME_gr <- df_all_novel_ME %>% 
      dplyr::select(-c(donorSeqStart, donorSeqStop, AcceptorSeqStart, AcceptorSeqStop)) %>%
      dplyr::rename(novel_donor_sequence = donor_sequence, novel_acceptor_sequence = acceptor_sequence) %>%
      GRanges()
    setwd(wd)
    
    seqlevelsStyle(df_all_novel_ME_gr) <- "UCSC"
    mcols(df_all_novel_ME_gr)[["novel_junID"]] <- as.character(df_all_novel_ME_gr)
    
    if ((setdiff(df_all_novel_ME_gr$junID, df_all_novel_ME_gr$novel_junID) %>% length()) > 0) {
      stop("ERROR! Novel junctions have been analysed under different sorting.")
    }
    
    df_all_novels_gr <- df_all_novel_ME_gr %>% 
      as_tibble() %>%
      dplyr::select(-c(any_of(c("junID","novel_ss5score","novel_ss3score")))) %>% 
      dplyr::rename(novel_mes5ss = ss5score, novel_mes3ss = ss3score) %>%
      dplyr::relocate(ref_junID, novel_junID) %>%
      dplyr::relocate(c(novel_mes5ss, novel_mes3ss), .before = novel_type ) %>%
      distinct(novel_junID, .keep_all = T) %>% 
      dplyr::rename(junID = "novel_junID") %>% 
      GRanges()
    
    rm(df_all_novel_ME)
    rm(df_all_novel_ME_gr)
    gc()
    
    ################################################
    ## NOVEL - ADD THE CONSERVATION AND CDTS INFO
    ################################################
    
    logger::log_info("Adding CDTS and Conservation scores to the novel junctions ...")
    
    #seqlevelsStyle(df_all_novels_gr) <- "UCSC"
    df_all_novels_tidy <- GenerateCdtsPhastconsScores(dependencies.folder = dependencies.folder,
                                                      phastcons.bw.path = phastcons.bw.path,
                                                      cdts.bw.path = cdts.bw.path, 
                                                      db.introns = df_all_novels_gr,
                                                      intron.size = 100,
                                                      phastcons.type = 17) %>% 
      as_tibble() %>% 
      dplyr::rename("novel_junID" = "junID") %>% 
      mutate_if(is.numeric, ~replace_na(., 0))
    
    # df_all_novels_tidy %>% dplyr::count(novel_type)  
    # df_all_novels_tidy %>% 
    #   filter(novel_type == "novel_acceptor") %>%
    #   dplyr::select(novel_mes5ss, novel_mes3ss, mean_phastCons17way5ss_100, mean_phastCons17way3ss_100, mean_CDTS5ss_100, mean_CDTS3ss_100) %>%
    #   summary()
    
    rm(df_all_novels_gr)
    gc()
    
    ######################################
    ## NOVEL - ADD CLINVAR DATA
    ######################################
    
    logger::log_info("Adding the ClinVar data...")
    df_all_novels_tidy_gr <- AddClinvarData(db.introns = df_all_novels_tidy, dependencies.folder)
    
    
    ##############################################
    ## NOVEL - ADD INTRON FOREIGN KEY REFERENCE
    ##############################################
    
    logger::log_info("Adding the INTRON foreign key to the NOVEL JUNCTONS...")
    
    df_all_novels_tidy_final <- df_all_novels_tidy_gr %>% 
      as_tibble() %>%
      inner_join(y = db_introns %>% dplyr::select(ref_junID, ref_coordinates),
                 by = c("ref_junID" = "ref_coordinates" )) %>%
      dplyr::select(-ref_junID) %>%
      dplyr::rename(ref_junID = ref_junID.y) %>% 
      dplyr::relocate(ref_junID)
    
    rm(df_all_novels_tidy)
    rm(df_all_novels_tidy_gr)
    
    
    ######################################
    ## ADD miRNA INFO 
    ######################################
    logger::log_info("Adding microRNA info...")
    df_all_novels_tidy_final_gr <- AddMicroRNAInfo(df_all_novels_tidy_final %>% GRanges(),
                                                   miRNA.path)
    message(df_all_novels_tidy_final_gr %>% as_tibble %>% filter(is_miRNA == TRUE) %>% nrow,
            " novel junctions overlapping microRNA sequences")
    
    
    ####################################
    ## CREATE NOVEL JUNCTION TABLE
    ####################################
    
    # dbRemoveTable(conn = con, "novel")
    query <- paste0("CREATE TABLE IF NOT EXISTS 'novel'",
                    "(novel_junID NUMERIC NOT NULL,
                    ref_junID NUMERIC NOT NULL,

                    seqnames TEXT NOT NULL,
                    start NUMERIC NOT NULL,
                    end NUMERIC NOT NULL,
                    strand TEXT NOT NULL, 

                    novel_coordinates TEXT NOT NULL, 
                    novel_mes5ss DOUBLE NOT NULL, 
                    novel_mes3ss DOUBLE NOT NULL,
                    
                    mean_phastCons17way5ss_100 DOUBLE NOT NULL, 
                    mean_phastCons17way3ss_100 DOUBLE NOT NULL, 
                    
                    mean_CDTS5ss_100 DOUBLE NOT NULL, 
                    mean_CDTS3ss_100 DOUBLE NOT NULL,

                    clinvar BOOL NOT NULL, 

                    novel_donor_sequence TEXT NOT NULL,
                    novel_acceptor_sequence TEXT NOT NULL,
                
                    novel_length INTEGER NOT NULL, 
                    novel_type TEXT NOT NULL, 
                    distance INTEGER NOT NULL,
                    
                    is_miRNA BOOL NOT NULL,

                    PRIMARY KEY (ref_junID, novel_junID),
                    FOREIGN KEY (ref_junID) REFERENCES 'intron'(ref_junID))")
    
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    
    logger::log_info("'Novel' master table created!")
    
    df_all_novels_tidy_final <- df_all_novels_tidy_final_gr %>% 
      as_tibble() |>
      dplyr::rename(novel_coordinates = novel_junID ) %>%
      distinct(novel_coordinates, .keep_all = T) %>%
      dplyr::arrange(novel_coordinates) %>%
      tibble::rowid_to_column("novel_junID") %>%
      dplyr::rename(novel_length = width)
    
    
    if (any(duplicated(df_all_novels_tidy_final$novel_coordinates))) {
      stop("ERROR! some novel junctions are duplicated")
    }
    
    DBI::dbAppendTable(conn = con, name = "novel", value = df_all_novels_tidy_final)
    
    logger::log_info("'Novel' master table populated! ", df_all_novels_tidy_final %>% distinct(novel_junID) %>% nrow(), " novel junctions stored!" )
    
    
    
    ## CREATE INDEXES TO SPEED UP QUERIES ------------------------------------------
    
    res <- DBI::dbSendQuery(conn = con, statement = "CREATE UNIQUE INDEX 'index_novel' ON 'novel'(ref_junID,novel_junID)")
    DBI::dbClearResult(res)
    
    res <- DBI::dbSendQuery(conn = con, statement = "CREATE UNIQUE INDEX 'index_novel_coord' ON 'novel'(novel_coordinates)")
    DBI::dbClearResult(res)
    
    res <- DBI::dbSendQuery(conn = con, statement = "CREATE UNIQUE INDEX 'index_novel_position' ON 'novel'(seqnames,start,end,strand)")
    DBI::dbClearResult(res)
    
    #res <- DBI::dbSendQuery(conn = con, statement = "CREATE UNIQUE INDEX 'index_novel_onlyintron' ON 'novel'(ref_junID)")
    #DBI::dbClearResult(res)
    
    res <- DBI::dbSendQuery(conn = con, statement = "CREATE UNIQUE INDEX 'index_novel_onlynovel' ON 'novel'(novel_junID)")
    DBI::dbClearResult(res)
    
    DBI::dbDisconnect(con)
  }
}







#' Title
#' Creates the Master Novel Combo table, which stores information about all novel combination splicing events found
#' across the samples studied
#' @param database.sqlite Local path to the .sqlite database
#' @param recount3.project.IDs Vector with the ID of the recount3 projects to work with
#' @param database.folder Local path to the folder that contains the database
#' @param results.folder Local path to the folder that contains the result files
#'
#' @return
#' @export
#'
#' @examples
SqlCreateMasterTableOther <- function(database.sqlite,
                                      database.folder,
                                      results.folder,
                                      dependencies.folder,
                                      max.ent.tool.path,
                                      bedtools.path,
                                      hs.fasta.path,
                                      phastcons.bw.path,
                                      cdts.bw.path,
                                      miRNA.path,
                                      recount3.project.IDs = NULL,
                                      tmp.dir) {
  
  con <- dbConnect(RSQLite::SQLite(), database.sqlite)
  
  if (dbExistsTable(con, "other")) {
    
    logger::log_info("Table 'other' already exists!")
    
  } else {  
    
    logger::log_info("WORKING ON 'OTHER' MASTER TABLE ... ")
    
    #con <- dbConnect(RSQLite::SQLite(), database.sqlite)
    #tables <- DBI::dbListTables(conn = con)
    DBI::dbExecute(conn = con, statement = "PRAGMA foreign_keys=1")
    
    logger::log_info("SQL connection stablished!") 
    logger::log_info("Querying master tables ...")
    
    if (is.null(recount3.project.IDs)) {
      ## GET metadata FROM MASTER TABLE
      df_metadata <- dbGetQuery(con, "SELECT * FROM 'metadata'") 
      recount3.project.IDs <- (df_metadata$SRA_project %>% unique())
    }
    
    if (file.exists(file.path(database.folder, "all_raw_novel_combos.rds")) && 
        file.exists(file.path(database.folder, "all_raw_novel_unannotated.rds"))) {
      
      logger::log_info("Loading the pre-generated data...")
      df_all_novel_combos <- readRDS(file = file.path(database.folder, "all_raw_novel_combos.rds"))
      ## Unannotated junctions have no gene (empty gene_id list): keep them, with gene_id = NA
      df_all_novel_unannotated <- readRDS(file = file.path(database.folder, "all_raw_novel_unannotated.rds")) |> unnest(gene_id, keep_empty = TRUE)
      
      ## 'reads' is present in both tables: drop it from both so that the columns match
      df_all_novel_combos      <- df_all_novel_combos      %>% dplyr::select(-dplyr::any_of("reads"))
      df_all_novel_unannotated <- df_all_novel_unannotated %>% dplyr::select(-dplyr::any_of("reads"))
      df_all_novel <- rbind(df_all_novel_combos, df_all_novel_unannotated)
    } else {
      stop("ERROR loading file dependencies!")
    }
    
    # df_all_novel |> dplyr::count(type)
    
    ######################################
    ## ADD MAXENTSCAN INFO 
    ######################################
    
    logger::log_info("Adding the MaxEntScan info ...")
    
    wd <- getwd()
    if ( !file.exists(file.path(dependencies.folder, "Homo_sapiens.GRCh38.dna.primary_assembly.fa")) ) {
      stop("ERROR! File dependency 'Homo_sapiens.GRCh38.dna.primary_assembly.fa' does not exist within the specified dependencies folder.")
      
    }
    
    
    ## Add MaxEntScan score to the split reads
    all_split_read_novel_w_MES <- if (!file.exists(file.path(results.folder, "all_split_read_OTHER_w_MES.Rds"))) {
      
      all_split_read_w_MES <- GenerateMaxEntScore(db.introns = df_all_novel,
                                                  max.ent.tool.path,
                                                  bedtools.path,
                                                  hs.fasta.path,
                                                  tmp.dir,
                                                  keep.unannotated = TRUE) %>% as_tibble()
      
      all_split_read_w_MES <- all_split_read_w_MES %>% 
        dplyr::select(-c(donorSeqStart, donorSeqStop, AcceptorSeqStart, AcceptorSeqStop)) %>%
        dplyr::rename(ref_donor_sequence = donor_sequence, ref_acceptor_sequence = acceptor_sequence) %>%
        dplyr::rename(ref_mes5ss = ss5score, ref_mes3ss = ss3score) %>%
        dplyr::relocate(c(ref_mes5ss, ref_mes3ss), .before = tx_id_junction) %>% 
        as_tibble()
      
      saveRDS(all_split_read_w_MES, file.path(results.folder, "all_split_read_OTHER_w_MES.Rds"))
      all_split_read_w_MES %>% return()
      
    } else {
      logger::log_info("Reading MaxEntScan info ...")
      readRDS(file.path(results.folder, "all_split_read_OTHER_w_MES.Rds"))
    }
    
    # all_split_read_novel_w_MES |> dplyr::count(type)
    
    
    
    setwd(wd)
    
    ################################################
    ## ADD THE CONSERVATION AND CDTS INFO
    ################################################
    
    all_split_read_novel_w_MES_gr <- all_split_read_novel_w_MES %>% GRanges()
    
    logger::log_info("Adding CDTS and Conservation scores...")
    
    seqlevelsStyle(all_split_read_novel_w_MES_gr) <- "UCSC"
    all_split_read_novel_w_scores <- GenerateCdtsPhastconsScores(dependencies.folder = dependencies.folder,
                                                                 phastcons.bw.path = phastcons.bw.path,
                                                                 cdts.bw.path = cdts.bw.path,
                                                                 db.introns = all_split_read_novel_w_MES_gr,
                                                                 intron.size = 100,
                                                                 phastcons.type = 17) %>% as_tibble() %>% mutate_if(is.numeric, ~replace_na(., 0)) %>%
      dplyr::mutate(dplyr::across(dplyr::any_of(c("ref_mes5ss", "ref_mes3ss")), ~ifelse(strand == "*", NA_real_, .)))
    
    
    
    # all_split_read_novel_w_scores |> dplyr::count(type)
    
    #########################################
    ## ADD THE TRANSCRIPT BIOTYPE
    #########################################
    
    df_biotype_junID <- readRDS(file = file.path(database.folder, "all_split_reads_qc_level1_PC_biotype.rds")) %>% as_tibble()
    
    all_split_read_novel_w_scores_w_pc <- all_split_read_novel_w_scores %>% 
      left_join(y = df_biotype_junID %>% 
                  dplyr::select(junID, protein_coding), 
                by = c("junID"))
    
    # all_split_read_novel_w_scores_w_pc |> dplyr::count(type)
    logger::log_info(all_split_read_novel_w_scores_w_pc$junID %>% unique %>% length(), " 'novel combos' and 'unannotated' junctions to be stored!")
    
    
    ######################################
    ## ADD miRNA INFO 
    ######################################
    logger::log_info("Adding microRNA info...")
    all_split_read_novel_w_scores_w_pc_gr <- AddMicroRNAInfo(all_split_read_novel_w_scores_w_pc %>% GRanges(),
                                                             miRNA.path)
    message(all_split_read_novel_w_scores_w_pc_gr %>% as_tibble %>% filter(is_miRNA == TRUE) %>% nrow,
            " 'other' junctions overlapping microRNA sequences")
    
    
    #########################################################
    ## CREATE AND POPULATE MASTER 'NOVEL COMBO' TABLE
    #########################################################
    
    logger::log_info("Creating 'novel other' table ... ")
    
    
    ## 1. CREATE THE TABLE -------------------------------------------------------
    
    query <- paste0("CREATE TABLE IF NOT EXISTS 'other'", 
                    "(ref_junID NUMERIC PRIMARY KEY NOT NULL,
                    ref_coordinates TEXT NOT NULL, 
                    
                    seqnames TEXT NOT NULL,
                    start NUMERIC NOT NULL,
                    end NUMERIC NOT NULL,
                    strand TEXT NOT NULL, 
                    ref_length INTEGER NOT NULL,
                    
                    type TEXT NOT NULL, 
                    
                    ref_mes5ss DOUBLE, 
                    ref_mes3ss DOUBLE, 
                    
                    mean_phastCons17way5ss_100 DOUBLE NOT NULL, 
                    mean_phastCons17way3ss_100 DOUBLE NOT NULL, 
                    
                    mean_CDTS5ss_100 DOUBLE NOT NULL, 
                    mean_CDTS3ss_100 DOUBLE NOT NULL, 
                    
                    left_motif TEXT,
                    right_motif TEXT,
                    ref_donor_sequence TEXT,
                    ref_acceptor_sequence TEXT,
                    
                    is_miRNA BOOL NOT NULL,

                    gene_id TEXT,

                    protein_coding DOUBLE)")
    
    
    ## Connect the database 
    # con <- dbConnect(RSQLite::SQLite(), database.sqlite)
    DBI::dbExecute(conn = con, statement = "PRAGMA foreign_keys=1")
    
    ## Create the NOVEL OTHER table
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    
    # DBI::dbRemoveTable(conn = con, name = "other")
    
    logger::log_info("Table 'other' created!")
    
    ## 2. POPULATE THE NOVEL OTHER TABLE -----------------------------------------
    
    all_split_read_novel_w_scores_w_pc_final <- all_split_read_novel_w_scores_w_pc_gr %>%
      as_tibble() |>
      dplyr::rename(ref_coordinates = junID, ref_length = width) %>%
      dplyr::arrange(ref_coordinates) %>%
      tibble::rowid_to_column("ref_junID") %>%
      dplyr::select(-any_of(c("ambiguous","tx_id_junction", "original_ID", "blockStarts", "gene_name"))) %>%
      unnest_longer(gene_id, keep_empty = TRUE)
    
    DBI::dbAppendTable(conn = con, name = "other", value = all_split_read_novel_w_scores_w_pc_final)
    
    logger::log_info("'OTHER' master table populated! ", all_split_read_novel_w_scores_w_pc_final %>% nrow(), " novel 'OTHER' junctions stored!" )
    
    
    
    ## Disconnect the database
    DBI::dbDisconnect(conn = con)
    
    rm(all_split_read_novel_w_scores_w_pc_final)
    rm(all_split_read_novel_w_scores_w_pc_gr)
    rm(all_split_read_novel_w_scores_w_pc)
    rm(all_split_read_novel_w_scores)
    rm(all_split_read_novel_w_MES_gr)
    rm(all_split_read_novel_w_MES)
    rm(df_all_novel)
    gc()
  }
  
}


#' Title
#' Function to create a bridge table between the master tables 'intron' and 'transcript' due to their
#' N:N relationship
#' @param db.intron 
#' @param database.sqlite 
#'
#' @return
#' @export
#'
#' @examples
SqlCreateBridgeTablewTranscript <- function(database.sqlite,
                                            database.folder,
                                            origin.master.table,
                                            bridge.table.name) {
  
  
  logger::log_info("WORKING ON '",bridge.table.name,"' MASTER TABLE ... ")
  
  
  ## Connect to the databse ----------------------------------------------
  con <- DBI::dbConnect(RSQLite::SQLite(), database.sqlite)
  
  if (dbExistsTable(con, bridge.table.name) && 
      (dbGetQuery(con, paste0("SELECT count(*) from '", bridge.table.name, "'")) |> nrow() > 0)) {
    logger::log_info("Table '", bridge.table.name, "' already exists!")
    
  } else {
    
    if (dbExistsTable(con, bridge.table.name) && 
        (dbGetQuery(con, paste0("SELECT count(*) from '", bridge.table.name, "'")) |> nrow() == 0)) {
      DBI::dbRemoveTable(con, name = bridge.table.name)
    }
    
    DBI::dbExecute(conn = con, statement = "PRAGMA foreign_keys=1")
    
    ## Get data from master transcript table -------------------------------
    db_transcripts <- dbGetQuery(con, "SELECT id, transcript_id FROM 'transcript'") %>% as_tibble()
    
    
    ## Get data from master origin table -----------------------------------
    db_intron <- dbGetQuery(con, paste0("SELECT ref_junID, ref_coordinates 
                                      FROM '", origin.master.table, "'")) %>% as_tibble()
    
    ## Get all paired split reads -----------------------------------
    origin_data <- readRDS(file = file.path(database.folder, "all_split_reads_qc_level1.rds")) %>% 
      dplyr::select(ref_junID = junID, tx_id_junction) %>%
      unnest(tx_id_junction )
    
    
    db_intron_w_tx <- db_intron %>% 
      inner_join(y = origin_data, by = c("ref_coordinates"="ref_junID"))
    
    
    ## Add the transcript ID info to set the foreign key -------------------
    db_bridge_data_final <- db_intron_w_tx %>%
      left_join(db_transcripts, 
                by = c("tx_id_junction" = "transcript_id")) %>%
      dplyr::select(any_of(c("ref_junID", "junID")), transcript_id = id) %>% 
      tibble::rowid_to_column("id") |> 
      filter(!is.na(transcript_id))
    
    # if (db_bridge_data_final$ref_junID %>% unique %>% length != db_intron$ref_junID %>% unique %>% length) {
    #   stop("Some introns are lost during the data merge with the transcript information.")
    # }
    # rm(db_transcripts)
    
    
    ## Create bridge table -------------------------------------------------
    
    query <- paste0("CREATE TABLE ", bridge.table.name, "(
    id INTEGER PRIMARY KEY,
    ref_junID INTEGER NOT NULL,
    transcript_id INTEGER NOT NULL,
    FOREIGN KEY (ref_junID) REFERENCES ", origin.master.table, "(ref_junID),
    FOREIGN KEY (transcript_id) REFERENCES transcript(id));")
    
    res <- DBI::dbSendQuery(conn = con, statement = query)
    DBI::dbClearResult(res)
    logger::log_info("Bridge '", bridge.table.name, "' table created!")
    
    
    # 
    
    ## Populate table ------------------------------------------------------
    
    DBI::dbAppendTable(conn = con, 
                       name = bridge.table.name, 
                       value = db_bridge_data_final)
    
    logger::log_info("Bridge '", bridge.table.name, "' table populated! ", nrow(db_bridge_data_final), " records stored!")
    
    # return(db_bridge_data_final)
    
  }
  
}

AddMicroRNAInfo <- function(df_introns_introverse_gr,
                            miRNA.path) {
  
  # 1. Load microRNA info and coordinates
  
  # Curated database of microRNAs. GFF downloaded from https://mirgenedb.org/download
  
  miRNA_db_gr <- rtracklayer::import(file.path(miRNA.path))
  seqlevelsStyle(miRNA_db_gr) <- "Ensembl"
  
  miRNA_db_gr
  
  seqlevelsStyle(df_introns_introverse_gr) <- "Ensembl"
  
  
  #2. FindOverlaps
  # "within" as miRNAs are typically 20-22bp long, so it is expected to be nested within the intron
  miRNA_overlap_hits <- findOverlaps(query        = df_introns_introverse_gr,
                                     subject       = miRNA_db_gr,
                                     type          = "within",
                                     ignore.strand = FALSE)
  
  
  #3. Assign circular RNA hits to the introns
  
  mcols(df_introns_introverse_gr)[["is_miRNA"]] <- seq_along(df_introns_introverse_gr) %in% unique(queryHits(miRNA_overlap_hits))
  
  df_introns_introverse_gr %>% 
    return()
  
}

AddCircularRNAInfo <- function(df_introns_introverse_gr,
                               circRNA.path) {
  
  # 1. Load circularRNA info and coordinates
  # BED file downloaded from 'https://ngdc.cncb.ac.cn/circatlas/links1.php'
  cirRNA_db <- read.table(file.path(circRNA.path), header=T)
  cirRNA_db_gr <- cirRNA_db %>% as_tibble %>% 
    dplyr::rename(seqnames = Chro, start = Start, end = End, strand = Strand) %>% GRanges
  seqlevelsStyle(cirRNA_db_gr) <- "Ensembl"
  cirRNA_db_gr
  
  
  seqlevelsStyle(df_introns_introverse_gr) <- "Ensembl"
  #2. FindOverlaps
  # equal as it marks the back-splice donor-acceptor pair,
  ciRNA_overlap_hits <- findOverlaps(query         = df_introns_introverse_gr,
                                     subject       = cirRNA_db_gr,
                                     type          = c("equal"),
                                     ignore.strand = FALSE)
  
  #3. Get overlaps
  mcols(df_introns_introverse_gr)[["is_ciRNA"]] <- seq_along(df_introns_introverse_gr) %in% unique(queryHits(ciRNA_overlap_hits))
  
  # df_introns_introverse_gr %>% as_tibble() %>% filter(!is.na(is_ciRNA))
  df_introns_introverse_gr %>% return()
  
}


AddUTRInfo <- function(df_introns_introverse_gr, 
                       utr.introns.path,
                       gtf.path) {
  
  # 1. Load UTR information
  utr_introns <- if (!file.exists(utr.introns.path)) {
    stop("UTR introns file not found: ", utr.introns.path,
         ". The URA GTF has no UTR information; build the file with BuildUtrIntronsFromSources().")
  } else {
    readRDS(file.path(utr.introns.path))
  }
  utr_introns_gr <- utr_introns %>% GRanges()
  seqlevelsStyle(utr_introns_gr) <- "Ensembl"
  utr_introns_gr
  seqlevelsStyle(df_introns_introverse_gr) <- "Ensembl"
  
  # --------------------------------------------------------------------------
  # Find full UTR overlap hits - these are annotated introns
  # --------------------------------------------------------------------------
  
  # 2. Find 'full' Overlaps
  UTR_full_overlap_hits <- findOverlaps(query         = df_introns_introverse_gr,
                                        subject       = utr_introns_gr,
                                        type          = c("equal"),
                                        ignore.strand = FALSE)
  queryHits(UTR_full_overlap_hits) %>% unique %>% length
  utr_introns_gr[subjectHits(UTR_full_overlap_hits),]
  
  
  # 3. Add 'full' Overlaps UTR information into the dataframe
  mcols(df_introns_introverse_gr)[["is_utr"]] <- seq_along(df_introns_introverse_gr) %in% unique(queryHits(UTR_full_overlap_hits))
  
  mcols(df_introns_introverse_gr)[["utr_type"]] <- NA
  mcols(df_introns_introverse_gr[queryHits(UTR_full_overlap_hits),])[["utr_type"]] <- mcols(utr_introns_gr[subjectHits(UTR_full_overlap_hits),])[["utr_type"]] %>% as.character()
  
  # df_introns_introverse_gr %>% as_tibble %>% filter(is_utr == TRUE, seqnames == 14, start == 73136584, end == 73147794)
  df_introns_introverse_gr %>% 
    return()
  
}