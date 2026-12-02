SqlCreateChildTables <- function(database.sqlite,
                                 database.folder,
                                 results.folder,
                                 recount3.project.IDs = NULL) {
  
  
  # A) Create the child tables to store splicing activity information local to each cluster
  SqlCreateChildTableAlternative5ss3ss(database.sqlite,
                                       database.folder,
                                       results.folder,
                                       recount3.project.IDs)
  
}
#' Title
#' Creates two 'child' SQLITE tables per sample cluster to store i) the annotated introns that do not have evidence for mis-splicing activity 
#' (never-misspliced table) and the ii) annotated introns with evidence of mis-splicing at their donor or acceptor splice sites.
#' These are referred to as 'child' tables because they inherit information from the 'intron' and 'novel' master tables
#' @param database.sqlite Local path to the .sqlite database
#' @param recount3.project.IDs Vector with the ID of the recount3 projects to work with
#' @param database.folder Local path to the folder that contains the database
#' @param results.folder Local path to the folder that contains the result files
#'
#' @return
#' @export
#'
#' @examples
SqlCreateChildTableAlternative5ss3ss <- function(database.sqlite,
                                                 database.folder,
                                                 results.folder,
                                                 recount3.project.IDs = NULL) {
  
  
  ###########################
  ## LOAD DATA DEPENDENCIES
  ###########################
  
  if (!file.exists(file.path(database.folder, "all_split_reads_qc_level2.rds"))) {
    stop("ERROR! Second-filter level of split reads file not found!")
  } else {
    logger::log_info("Loading second-filter level of split reads file ...")
    all_split_reads_details <- readRDS(file = file.path(database.folder, "all_split_reads_qc_level2.rds")) %>% dplyr::select(junID, strand)
  }
  
  ###########################
  ## QUERY MASTER TABLES
  ###########################
  
  con <- dbConnect(RSQLite::SQLite(), database.sqlite)
  tables <- DBI::dbListTables(conn = con)
  DBI::dbExecute(conn = con, statement = "PRAGMA foreign_keys=1")
  
  logger::log_info("SQL connection stablished!") 
  logger::log_info("Querying master tables ...")
  
  ## GET FROM MASTER TABLE
  master_metadata <- dbGetQuery(con, "SELECT * FROM metadata") 
  
  ## GET FROM INTRON TABLE
  master_intron <- dbGetQuery(con, "SELECT ref_junID, ref_coordinates, misspliced FROM intron") %>% as_tibble()
  
  ## GET FROM NOVEL JUNCTION TABLE
  master_novel <- dbGetQuery(con, "SELECT ref_junID, novel_junID, novel_coordinates, novel_type FROM novel") %>% as_tibble()
  
  if (setdiff(master_novel$ref_junID, master_intron$ref_junID) %>% length() != 0) {
    stop("There are annotated introns in the master 'novel' table not stored in the 'intron' master table! ")
  }
  
  ## GET FROM OTHER TABLE
  master_other <- dbGetQuery(con, "SELECT ref_junID, ref_coordinates, type FROM other") %>% as_tibble()
  
  ## GET FROM GENE TABLE
  master_gene <- dbGetQuery(con, "SELECT * FROM gene") %>% as_tibble()
  
  ## GET FROM TRANSCRIPT TABLE
  master_transcript <- dbGetQuery(con, "SELECT * FROM transcript") %>% as_tibble()
  
  ## GET info from introns:transcripts (N:N relationship)
  bridge_intron_transcript <- dbGetQuery(con, "SELECT * FROM bridge_intron_transcript") %>% as_tibble()
  ## GET info from other:transcripts (N:N relationship)
  bridge_other_transcript <- dbGetQuery(con, "SELECT * FROM bridge_other_transcript") %>% as_tibble()
  
  
  
  if (DBI::dbExistsTable(con, name = paste0("local_splicing_activity"))) {
    stop("Table 'local_splicing_activity' already exists!")
  }
  
  DBI::dbDisconnect(conn = con) 
  
  ###########################
  ## CREATE CHILD TABLES
  ###########################
  
  
  child_splicing_data <- map_df(recount3.project.IDs, function(project_id) { 
    
    # project_id <- recount3.project.IDs[1]
    
    logger::log_info(" --> Initiating data process of '", project_id, "' ...")
    results_folder_local <- paste0(results.folder, "/", project_id, "/")
    
    # TODO: make sure metadata has the 'cluster' column
    clusters <- master_metadata %>% dplyr::filter(SRA_project == project_id) %>% distinct(cluster) %>% pull()
    
    map_df(clusters, function(cluster_id) { 
      
      # cluster_id <- clusters[1]
      
      logger::log_info(project_id, " --> ", cluster_id)
      
      ###############################
      ## PREPARE DATA
      ###############################
      # con <- dbConnect(RSQLite::SQLite(), database.sqlite)
      
      if (file.exists(file.path(results_folder_local, "junction_pairing", cluster_id, paste0(cluster_id, "_raw_distances_tidy.rds")))) {
        
        
        ## Load split read counts corresponding to the current cluster
        split_read_counts <- readRDS(file = file.path(results_folder_local, "base_data", paste0(project_id, "_", cluster_id, "_split_read_counts.rds"))) 
        
        ## Load samples corresponding to the current cluster
        samples <- readRDS(file = file.path(results_folder_local, "base_data", paste0(project_id, "_", cluster_id, "_samples_used.rds")))
        
        ## LOAD INTRONS AND NOVEL JUNCTIONS paired for the current tissue 
        df_cluster_distances <- readRDS(file = file.path(results_folder_local, "junction_pairing", cluster_id, paste0(cluster_id, "_raw_distances_tidy.rds"))) %>% as_tibble()
        
        if (is.null(names(split_read_counts))) {
          split_read_counts <- split_read_counts %>% as_tibble(rownames = "junID")
        }
        if (!identical(names(split_read_counts)[-1] %>% sort(), samples %>% sort())) {
          stop("The number of samples used does not correspond to the number of columns in the 'split_read_counts' object!")
        }
        
        
        db_introns_final <- getAnnotatedIntronMisSplicing(results_folder = results.folder,
                                                          results_folder_local = results_folder_local, 
                                                          project_id = project_id, 
                                                          cluster_id = cluster_id,
                                                          samples = samples,
                                                          split_read_counts = split_read_counts,
                                                          master_intron = master_intron, 
                                                          master_novel = master_novel, 
                                                          master_gene = master_gene, 
                                                          master_transcript = master_transcript, 
                                                          bridge_intron_transcript = bridge_intron_transcript) 
        
        # db_introns_final[[1]] %>% dplyr::distinct(ref_junID, .keep_all = T) %>% dplyr::count(ref_type)
        # db_introns_final[[1]] %>% dplyr::distinct(novel_junID, .keep_all = T) %>% dplyr::count(novel_type)
        
        
        db_introns_never_final <- getAnnotatedIntronNeverMisspliced(results_folder = results.folder, 
                                                                    results_folder_local = results_folder_local, 
                                                                    project_id = project_id, 
                                                                    cluster_id = cluster_id, 
                                                                    samples = samples,
                                                                    all_split_reads_details = all_split_reads_details,
                                                                    split_read_counts = split_read_counts,
                                                                    master_intron = master_intron,
                                                                    master_gene = master_gene, 
                                                                    master_transcript = master_transcript, 
                                                                    bridge_intron_transcript = bridge_intron_transcript,
                                                                    introns_misspliced = db_introns_final[[1]],
                                                                    introns_parent_ambigous = db_introns_final[[2]])
        
        # db_introns_never_final %>% dplyr::distinct(ref_junID, .keep_all = T) %>% dplyr::count(ref_type)
        
        
        db_novel_other_final <- getOtherSplicing(results_folder = results.folder, 
                                                 results_folder_local = results_folder_local, 
                                                 project_id = project_id,
                                                 cluster_id = cluster_id,
                                                 samples = samples,
                                                 master_other = master_other,
                                                 master_gene = master_gene,
                                                 master_transcript = master_transcript,
                                                 bridge_other_transcript = bridge_other_transcript) 
        
        # db_novel_other_final %>% dplyr::distinct(ref_junID, .keep_all = T) %>% dplyr::count(ref_type)
        
        
        # ----------------------------------------------------------------------
        if (length(intersect(db_introns_final[[1]]$ref_coordinates, db_introns_never_final$ref_coordinates)) > 0) {
          stop("Mis-spliced reference junctions have been stored as 'never mis-spliced'!")
        }
        if (length(intersect(db_introns_final[[1]]$ref_coordinates, db_novel_other_final$ref_coordinates)) > 0) {
          stop("Mis-spliced reference junctions have been stored as 'Other'!")
        }
        if (length(intersect(db_introns_never_final$ref_coordinates, db_novel_other_final$ref_coordinates)) > 0) {
          stop("Never mis-spliced reference junctions have been stored as 'other'!")
        }
        if (length(intersect(db_introns_final[[1]]$novel_coordinates, db_novel_other_final$ref_coordinates)) > 0) {
          stop("Novel 5'ss or 3'ss have been stored as 'other'!")
        }
        
        
        plyr::rbind.fill(db_introns_final[[1]] %>% mutate(mis_spliced = T), db_introns_never_final, db_novel_other_final) %>%
          mutate(project = project_id, cluster = cluster_id) %>% 
          as_tibble()
        
        # ----------------------------------------------------------------------
        
      } else {
        stop("ERROR! Critical dependency data doesn't exist!")
      }
    })
  })
  
  child_splicing_data %>% dplyr::count(novel_type)
  child_splicing_data %>% dplyr::count(ref_type)
  
  ## CREATE AND POPULATE TABLE
  CreateAndPopulateMissplicedChildTable(database.sqlite, 
                                        db.introns.final = child_splicing_data %>% 
                                        dplyr::arrange(ref_coordinates) %>%
                                        tibble::rowid_to_column("id") %>% 
                                        as_tibble())  
}


getAnnotatedIntronMisSplicing <- function(results_folder,
                                          results_folder_local, 
                                          project_id,
                                          cluster_id,
                                          samples,
                                          split_read_counts,
                                          master_intron,
                                          master_novel,
                                          master_gene,
                                          master_transcript,
                                          bridge_intron_transcript) {
  
  
  ## LOAD BASE DATA ONLY FOR THE CURRENT CLUSTER ID ----------------------------------------------------
  
  logger::log_info("'", cluster_id, "' loading base data ... ")
  
  
  
  ## LOAD INTRONS AND NOVEL JUNCTIONS paired for the current tissue 
  df_cluster_distances <- readRDS(file = file.path(results_folder_local, "junction_pairing", cluster_id, paste0(cluster_id, "_raw_distances_tidy.rds"))) %>% as_tibble()
  
  
  
  ## ADD EXPRESSION DATA TO THE PAIRED JUNCTIONS ----------------------------------------------------------
  
  ## Add total number of supporting split reads across samples to introns and novel junctions
  df_local_intron_pairings_w_counts <- AddCoverageToIntrons(df_cluster_distances, split_read_counts, samples)
  df_local_novel_pairings_w_counts <- AddCoverageToNovelJxn(df_cluster_distances, split_read_counts, samples)
  
  
  ## QC - remove star from IDs
  df_local_intron_pairings_w_counts <- QCReplaceStarID(db.introns = df_local_intron_pairings_w_counts)
  df_local_novel_pairings_w_counts <- QCReplaceStarID(db.introns = df_local_novel_pairings_w_counts)
  
  
  ## Merge introns and novel junctions with the coverage data added
  logger::log_info("Merging introns and novel junctions ... ")
  df_local_intron_w_novel_pairings <- df_local_novel_pairings_w_counts %>%
    dplyr::select(-c(seqnames, start, end, strand)) %>%
    inner_join(y = df_local_intron_pairings_w_counts %>% dplyr::select(-c(seqnames, start, end, strand)), by = "ref_junID")
  
  ## QC
  if (!identical(df_local_intron_w_novel_pairings %>% nrow(), df_cluster_distances %>% nrow())) {
    stop("ERROR: some junctions have been lost in the process of adding the coverage.")
  }
  if (any(str_detect(df_local_intron_w_novel_pairings$ref_junID,pattern = "//*"))) {
    stop("ERROR: some junction IDs assigned to annotated introns contain '*'")
  }
  if (any(str_detect(df_local_intron_w_novel_pairings$novel_junID,pattern = "//*"))) {
    stop("ERROR: some junction IDs assigned to novel junctions contain '*'")
  }
  if (any(df_local_intron_w_novel_pairings$ref_junID %>% is.na())) {
    stop("ERROR: There are missing reference introns!!")
  }
  
  ## ADD FOREIGN KEY FROM THE MASTER TABLES ------------------------------------------------------------------
  
  logger::log_info("Adding MASTER INTRON foreign key... ")
  
  ## JOIN data with MASTER INTRON table
  df_local_intron_w_novel_pairings_w_master <- df_local_intron_w_novel_pairings %>% 
    left_join(y = master_intron %>% dplyr::filter(misspliced == TRUE) %>% dplyr::select(ref_junID, ref_coordinates),
              by = c("ref_junID" = "ref_coordinates")) %>%
    dplyr::rename(ref_coordinates = ref_junID) %>%
    dplyr::rename(ref_junID = ref_junID.y) %>%
    dplyr::relocate(ref_junID)
  
  logger::log_info("Adding MASTER NOVEL foreign key... ")
  
  df_local_intron_w_novel_pairings_w_master <- df_local_intron_w_novel_pairings_w_master %>% 
    inner_join(y = master_novel,
               by = c("novel_junID" = "novel_coordinates", "ref_junID" = "ref_junID")) %>%
    dplyr::rename(novel_coordinates = novel_junID) %>%
    dplyr::rename(novel_junID = novel_junID.y) %>%
    dplyr::relocate(ref_junID, novel_junID)
  
  
  # QC
  if (setdiff(df_local_intron_w_novel_pairings_w_master$ref_coordinates, master_intron$ref_coordinates) %>% length() > 0) {
    stop(paste0("ERROR! Some introns detected in '", cluster_id, "' are not stored in the master intron table."))
  }
  if (which(str_detect(df_local_intron_w_novel_pairings_w_master$novel_coordinates,pattern = "//*")) %>% length() > 0) {
    stop("ERROR: some novel_junIDs contain '*'")
  }
  
  
  ## LOAD INTRONS PARENTING AMBIGUOUS NOVEL JXN --------------------------------------------------------------
  
  ## Novel junctions are ambiguous and we do not include them in the database.
  ## However, we do store annotated introns parenting them that have passed the QC (i.e. stored on the 'intron' master database)
  
  introns_parent_ambigous <- intersect(master_intron$ref_coordinates, 
                                       setdiff(df_local_intron_w_novel_pairings$ref_junID,
                                               df_local_intron_w_novel_pairings_w_master$ref_coordinates) %>% unique)
  
  
  ## TYPE 'MAYBE'
  introns_parent_ambigous <- data.frame(ref_junID = introns_parent_ambigous) %>% as_tibble() %>% mutate(ref_type = "maybe")
  
  logger::log_info(introns_parent_ambigous %>% distinct(ref_junID) %>% nrow(), " introns parenting ambiguous novel junctions that also passed the QC...")
  
  
  ## CHECK INTEGRITY WITH PARENT TABLES --------------------------------------------------------------------------
  
  df_local_novel <- master_novel %>%
    dplyr::filter(novel_junID %in% (df_local_intron_w_novel_pairings_w_master %>% pull(novel_junID))) %>% 
    dplyr::select(novel_coordinates) 
  
  if (!(identical(df_local_intron_w_novel_pairings_w_master$novel_coordinates %>% sort(), 
                  df_local_novel$novel_coordinates %>% sort()))) {
    stop("ERROR! Local mis-splicing tables and master novel table are not identical")
  } 
  
  #df_local_intron_w_novel_pairings_w_master <- df_local_intron_w_novel_pairings_w_master %>% dplyr::select(-novel_coordinates)
  
  
  ## QC - CHECK INTEGRITY WITH PARENT TABLE ----------------------------------------------------------------------
  
  df <- master_novel %>%
    dplyr::select(novel_junID, ref_junID) %>% arrange(novel_junID) %>% 
    inner_join(df_local_intron_w_novel_pairings_w_master %>% dplyr::select(novel_junID, ref_junID) %>% arrange(novel_junID),
               by = "novel_junID")
  
  diff <- df %>% dplyr::filter(ref_junID.x != ref_junID.y)
  
  if (diff %>% nrow() > 0) {
    stop("ERROR!: ", diff, " --> mismatch junctions.")
  } 
  
  
  ## CALCULATE MSR MEASURES --------------------------------------------------------------------------------------
  
  df_local_pairings_w_master_w_MSR <- AddMSRMeasures(db.introns = df_local_intron_w_novel_pairings_w_master)
  
  
  ## GET THE GENE TPM --------------------------------------------------------------------------------------------
  
  df_local_pairings_w_master_w_MSR_w_TPM <- AddMedianTPMValues(results.folder = results_folder,
                                                               cluster.samples = samples,
                                                               master.gene = master_gene, 
                                                               master.transcript = master_transcript,
                                                               bridge.transcript = bridge_intron_transcript,
                                                               project.id = project_id, 
                                                               cluster.id = cluster_id, 
                                                               db.introns = df_local_pairings_w_master_w_MSR) %>%
    distinct(ref_junID, novel_junID, .keep_all=T)
  
  
  
  ## ADD THE TYPE OF INTRON --------------------------------------------------------------------------------------
  # df_local_pairings_w_master_w_MSR_w_TPM <- AddIntronCategory(db.introns = df_local_pairings_w_master_w_MSR_w_TPM)   
  
  
  ## CREATE AND POPULATE CHILD 'MIS-SPLICED' INTRON TABLE --------------------------------------------------------
  
  df_introns_final <- df_local_pairings_w_master_w_MSR_w_TPM %>% dplyr::select(-novel_acceptor,-novel_donor)%>%
    dplyr::rename(MSR_D = MSR_Donor, MSR_A = MSR_Acceptor) %>%
    inner_join(y = df_local_intron_w_novel_pairings_w_master %>% dplyr::select(novel_junID, novel_type),
               by = "novel_junID") %>%
    mutate(ref_type = "annotated") 
  
  return(list(
    pairings = df_introns_final,
    introns_parent = introns_parent_ambigous
  ))
  
}


getAnnotatedIntronNeverMisspliced <- function(results_folder,
                                              results_folder_local, 
                                              project_id,
                                              cluster_id,
                                              samples,
                                              all_split_reads_details,
                                              split_read_counts,
                                              master_intron,
                                              master_gene,
                                              master_transcript,
                                              bridge_intron_transcript,
                                              introns_misspliced,
                                              introns_parent_ambigous) {
  
  
  ## LOAD NON PAIRED INTRONS ------------------------------------------------------------
  
  # These are the annotated introns that could not be paired
  ## These introns are not ambiguous and should be included with A MAYBE evidence of mis-splicing
  
  ## LOAD NON PAIRED INTRONS
  df_non_paired_introns <- readRDS(file = file.path(results_folder_local, "junction_pairing", cluster_id, "not-misspliced", 
                                                    paste0(cluster_id, "_all_misspliced_not_paired.rds")))
  never_additional_introns <- intersect(master_intron$ref_coordinates, df_non_paired_introns)
  logger::log_info("Additional never introns to be added: ", never_additional_introns %>% unique %>% length())     
  
  ## TYPE 'MAYBE'
  never_additional_introns <- data.frame(ref_junID = never_additional_introns) %>% as_tibble() %>% mutate(ref_type = "maybe")
  
  logger::log_info(never_additional_introns %>% distinct(ref_junID) %>% nrow(), " non-paried introns passing QC - type 'maybe'.")
  
  
  ## NEVER MISSPLICED INTRONS -------------------------------------------------------------  
  
  logger::log_info("getting never mis-spliced introns ... ")   
  
  ## LOAD NEVERMIS-SPLICED INTRONS - INTRON TYPE 'NONE'
  introns_never <- data.frame(ref_junID = readRDS(file = file.path(results_folder_local, "junction_pairing", cluster_id, "not-misspliced", 
                                                                   paste0(cluster_id, "_all_notmisspliced.rds")))) %>% 
    as_tibble() %>% 
    mutate(ref_type = "never")
  
  logger::log_info(introns_never %>% distinct(ref_junID) %>% nrow(), " 'never' type introns...")
  
  
  ## JOIN NEVER MISSPLICED AND MAYBE NOT MISSPLICED        
  df_introns_never <- rbind(introns_never, never_additional_introns, introns_parent_ambigous)  %>%
    inner_join(y = all_split_reads_details, by = c("ref_junID" = "junID")) %>%
    mutate(strand = strand %>% as.character()) %>%
    rowwise() %>%
    mutate(ref_junID = ifelse(str_detect(string = ref_junID, pattern = "\\*"), 
                              str_replace(string = ref_junID, pattern = "\\*", strand ),
                              ref_junID)) %>%
    dplyr::select(-strand)
  
  
  ## The introns not misspliced in this tissue, should have not been detected as spliced.
  ## Thus, this should be zero
  if (intersect(df_introns_never, 
                master_intron %>% 
                dplyr::filter(ref_junID %in% introns_misspliced$ref_junID) %>% 
                pull(ref_coordinates) %>% 
                unique()
  ) %>% length() > 0 ){
    stop("ERROR! Some never-misspliced introns have also been classified as mis-spliced.")
  }
  if (any(str_detect(string = df_introns_never$ref_junID, pattern = "\\*"))) {
    stop("ERROR! * in the IDs")
  }
  
  
  split_read_counts_intron_never <- GenerateCoverage(split.read.counts = split_read_counts,
                                                     samples = samples,
                                                     junID = df_introns_never$ref_junID) %>%
    dplyr::rename(ref_n_individuals = n_individuals, ref_sum_counts = sum_counts)      
  
  if (any(str_detect(split_read_counts_intron_never$junID,pattern = "\\*"))) {
    stop("ERROR! some never mis-spliced junctions without the number of individuals")
  }
  
  
  
  ## CALCULATE MSR MEASURES -----------------------------------------------------------------
  
  db_never_introns_final <- df_introns_never %>%
    inner_join(y = split_read_counts_intron_never, by = c("ref_junID" = "junID")) %>%
    mutate(MSR_D = 0, MSR_A = 0) %>% as_tibble()
  
  ## QC
  if ( any(db_never_introns_final$ref_n_individuals %>% is.na()) ) {
    stop("ERROR! some never mis-spliced junctions without the number of individuals")
  }
  if (any(str_detect(db_never_introns_final$ref_junID, pattern = "\\*"))) {
    stop("ERROR! * in the IDs")
  }
  
  
  ## TYPE 'MAYBE'
  logger::log_info("Junctions type 'maybe': ", db_never_introns_final %>% filter(ref_type == "maybe") %>% distinct(ref_junID) %>% nrow())
  
  ## TYPE 'NONE'
  logger::log_info("Junctions type 'never': ", db_never_introns_final %>% filter(ref_type == "never") %>% distinct(ref_junID) %>% nrow())
  
  
  
  ## ADD REFERENCE KEY TO THE MASTER INTRON TABLE ---------------------------------------------  
  
  logger::log_info("Adding the intron reference key to the never mis-spliced introns ... ")
  
  db_never_introns_final_w_tpm <- db_never_introns_final %>%
    inner_join(master_intron %>% dplyr::select(ref_junID, ref_coordinates),
               by = c("ref_junID" = "ref_coordinates")) %>%
    dplyr::filter(!is.na(ref_junID)) %>%
    dplyr::rename(ref_coordinates = ref_junID) %>% 
    dplyr::rename(ref_junID = ref_junID.y) %>%
    dplyr::relocate(ref_junID) %>%
    mutate(mis_spliced = F)
  
  
  if (db_never_introns_final_w_tpm %>% dplyr::filter(is.na(ref_junID)) %>% nrow > 0) {
    stop("ERROR! IDs are NA")
  }
  if ((intersect(db_never_introns_final_w_tpm$ref_junID, introns_misspliced$ref_junID) %>% length()) > 0) {
    stop("Error! Some never mis-spliced junctions have been stored as mis-spliced.")
  }
  if (any(duplicated(db_never_introns_final_w_tpm$ref_junID))) {
    stop("Error! Some never mis-spliced junctions are duplicated.")
  }   
  
  
  ## ADD GENE TPM --------------------------------------------------------------------------------  
  
  AddMedianTPMValues(results.folder = results_folder,
                     cluster.samples = samples,
                     master.gene = master_gene,
                     master.transcript = master_transcript,
                     bridge.transcript = bridge_intron_transcript,
                     project.id = project_id, 
                     cluster.id = cluster_id, 
                     db.introns = db_never_introns_final_w_tpm) %>%
    distinct(ref_junID, .keep_all=T) %>%
    return()
}



getOtherSplicing <- function(results_folder,
                             results_folder_local,
                             project_id,
                             cluster_id,
                             samples,
                             master_other,
                             master_gene,
                             master_transcript,
                             bridge_other_transcript) {
  
  ## LOAD AND PREPARE 'OTHER' SPLICING EVENTS ------------------------------------------------------
  
  ## Load split read counts
  split_read_counts_comnbos <- readRDS(file = paste0(results_folder_local, "/base_data/", project_id, "_", cluster_id, "_split_read_counts_combos.rds"))
  split_read_counts_unannotated <- readRDS(file = paste0(results_folder_local, "/base_data/", project_id, "_", cluster_id, "_split_read_counts_unannotated.rds"))
  split_read_counts_other <- plyr::rbind.fill(split_read_counts_comnbos,split_read_counts_unannotated) %>% as_tibble()
  
  logger::log_info(split_read_counts_other %>% nrow(), " split read counts loaded from '", cluster_id, "' cluster!")
  
  if (!identical(names(split_read_counts_other)[-1] %>% sort(), samples %>% sort())) {
    stop("The number of samples used does not correspond to the number of columns in the 'split_read_counts_other' object!")
  }
  
  ## Add coverage detected for the introns in the current tissue
  split_read_counts_other_w_coverage <- GenerateCoverage(split.read.counts = split_read_counts_other,
                                                         samples = samples,
                                                         junIDs = split_read_counts_other$junID) %>%
    dplyr::rename(ref_n_individuals = n_individuals, ref_sum_counts = sum_counts) %>% 
    rowwise() %>%
    mutate(junID = ifelse(str_detect(string = junID, pattern = "\\*"), str_replace(string = junID, pattern = "\\*", strand ), junID)) 
  
  split_read_counts_other_w_coverage %>% head()
  logger::log_info("Coverage calculated!")
  
  ## Merge counts and split reads from novel combos
  split_read_counts_other_all_details <- split_read_counts_other_w_coverage %>%
    inner_join(y = master_other, by = c("junID" = "ref_coordinates")) %>%
    dplyr::relocate(ref_junID) %>%
    dplyr::rename(ref_type = type)
  
  
  ## AD GENE TPM --------------------------------------------------------------------------------------
  df_other_w_master_w_MSR_w_TPM <- AddMedianTPMValues(results.folder = results_folder, 
                                                      cluster.samples = samples, 
                                                      master.gene = master_gene, 
                                                      master.transcript = master_transcript,
                                                      bridge.transcript = bridge_other_transcript,
                                                      project.id = project_id, 
                                                      cluster.id = cluster_id, 
                                                      db.introns = split_read_counts_other_all_details) %>%
    distinct(ref_junID, .keep_all=T)
  
  
  
  df_other_w_master_w_MSR_w_TPM %>%
    dplyr::relocate(ref_junID) %>%
    dplyr::select(-any_of(c("transcript_id"))) %>%
    distinct(ref_junID, .keep_all =T) %>%
    mutate(MSR_D = 0, MSR_A = 0) %>%
    dplyr::rename(ref_coordinates = junID) %>%
    return()
}

SqlCreateBridgeTablewMetadata <- function(db.intron,
                                          database.sqlite,
                                          origin.table,
                                          bridge.table.name) {
  
  
  
  # Melt the matrix into a long format (bridge table)
  bridge_table <- melt(as.data.table(db.intron),  value.name = "expression")
  
  # Optional: Filter out zero expressions if not needed
  bridge_table <- bridge_table[bridge_table$expression != 0, ] %>% 
    as_tibble() %>% 
    arrange(ref_junID) %>% 
    dplyr::rename(sample_id = variable) 
  print(bridge_table)
  
  
  ## Connect to the databse ----------------------------------------------
  con <- dbConnect(RSQLite::SQLite(), database.sqlite)
  DBI::dbExecute(conn = con, statement = "PRAGMA foreign_keys=1")
  
  
  ## Get Metadata --------------------------------------------------------------
  db_metadata <- dbGetQuery(con, paste0("SELECT id, sample_id FROM 'metadata'"))  %>% as_tibble()
  dbGetQuery(con, paste0("SELECT * FROM '",paste0(origin.table),"'"))  %>% as_tibble()
  
  
  bridge_table_final <- bridge_table %>%
    inner_join(y = db_metadata, by = "sample_id") %>%
    dplyr::select(-sample_id) %>%
    dplyr::rename(sample_id = id) %>%
    mutate(ref_junID = ref_junID %>% as.integer())
  
  
  
  ## Create bridge table -------------------------------------------------
  query <- paste0("CREATE TABLE IF NOT EXISTS '", bridge.table.name, "'", 
                  "(id INTEGER PRIMARY KEY,
                  ref_junID INTEGER NOT NULL,
                  sample_id TEXT NOT NULL,
                  expression INTEGER NOT NULL,
                  FOREIGN KEY (ref_junID) REFERENCES '", origin.table, "'(ref_junID),
                  FOREIGN KEY (sample_id) REFERENCES metadata(id));")
  
  res <- DBI::dbSendQuery(conn = con, statement = query)
  DBI::dbClearResult(res)
  
  
  # DBI::dbRemoveTable(con, name = bridge.table.name)
  
  
  
  ## Populate table ------------------------------------------------------
  DBI::dbAppendTable(conn = con, name = bridge.table.name, 
                     value = bridge_table_final %>% tibble::rowid_to_column("id"))
  
  
  
  
  
  logger::log_info("Bridge '", bridge.table.name, "' table created & populated!")
  DBI::dbDisconnect(conn = con)
  
  return(bridge_table_final)
  
}


## HELPER FUNCTIONS ------------------------------------------------------------------------------------



AddCoverageToIntrons <- function(df_cluster_distances, split_read_counts, samples) {
  
  ## 1. Obtain unique INTRONS from the pairings
  df_local_intron_pairings <- df_cluster_distances %>%
    distinct(ref_junID, .keep_all = T) %>%
    dplyr::select(ref_junID, 
                  seqnames = ref_seq, 
                  start = ref_start,
                  end = ref_end, 
                  strand = ref_strand)
  
  
  ## Add coverage detected for the introns in the current tissue
  split_read_counts_intron <- GenerateCoverage(split.read.counts = split_read_counts,
                                               samples = samples,
                                               junIDs = df_local_intron_pairings$ref_junID) %>%
    dplyr::rename(ref_n_individuals = n_individuals,
                  ref_sum_counts = sum_counts) %>% as_tibble()
  split_read_counts_intron %>% head()
  df_local_intron_pairings_w_counts <- df_local_intron_pairings %>%
    left_join(y = split_read_counts_intron,
              by = c("ref_junID" = "junID"))
  
  df_local_intron_pairings_w_counts %>% 
    return()
}

AddCoverageToNovelJxn <- function(df_cluster_distances, split_read_counts, samples) {
  
  ## Obtain NOVEL JUNCTIONS from the pairings
  df_local_novel_pairings <- df_cluster_distances %>%
    distinct(ref_junID, novel_junID, .keep_all = T) %>%
    dplyr::select(novel_junID, 
                  ref_junID, 
                  seqnames = novel_seq, 
                  start = novel_start, 
                  end = novel_end, 
                  strand = novel_strand)
  
  ## Add coverage detected for the introns in the current tissue
  split_read_counts_novel <- GenerateCoverage(split.read.counts = split_read_counts,
                                              samples = samples,
                                              junID = df_local_novel_pairings$novel_junID) %>%
    dplyr::rename(novel_n_individuals = n_individuals,
                  novel_sum_counts = sum_counts) %>% as_tibble()
  df_local_novel_pairings_w_counts <- df_local_novel_pairings %>%
    left_join(y = split_read_counts_novel,
              by = c("novel_junID" = "junID")) %>% as_tibble()
  
  
  df_local_novel_pairings_w_counts %>%
    return()
  
}

QCReplaceStarID <- function(db.introns) {
  
  
  if ( any(names(db.introns) == "ref_junID") ) {
    db.introns <- db.introns %>% 
      mutate(strand = strand %>% as.character()) %>%
      rowwise() %>%
      mutate(ref_junID = ifelse(str_detect(string = ref_junID, pattern = "\\*"), 
                                str_replace(string = ref_junID, pattern = "\\*", strand  ),
                                ref_junID)) 
  }
  if (any(names(db.introns) == "novel_junID")) {
    db.introns <- db.introns %>% 
      mutate(strand = strand %>% as.character()) %>%
      rowwise() %>%
      mutate(novel_junID = ifelse(str_detect(string = novel_junID, pattern = "\\*"), 
                                  str_replace(string = novel_junID, pattern = "\\*", strand ),
                                  novel_junID)) 
  }
  
  return(db.introns)
}

AddMSRMeasures <- function(db.introns) {
  
  logger::log_info("calculating MSR measures ... ")
  
  db.introns <- db.introns %>%
    group_by(ref_junID, novel_type) %>%
    mutate(MSR = sum(novel_sum_counts)/(sum(novel_sum_counts) + ref_sum_counts)) %>%
    ungroup()
  
  db.introns <- db.introns %>%
    spread(key = novel_type, value = MSR, fill = 0) %>%
    group_by(ref_junID) %>% 
    ## If the annotated intron is mis-spliced at both splice sites, it will have some rows MSR=0 and some rows MSR>0 at the 5' and at the 3'ss. 
    ## We select the highest value
    dplyr::mutate(MSR_Donor = max(novel_donor, na.rm = T)) %>%
    dplyr::mutate(MSR_Acceptor = max(novel_acceptor, na.rm = T)) %>%
    ungroup()
  
  
  db.introns %>% 
    return()
}

AddMedianTPMValues <- function(results.folder, 
                               cluster.samples, 
                               master.gene, 
                               master.transcript, 
                               project.id, 
                               cluster.id, 
                               db.introns,
                               bridge.transcript) {
  
  if (file.exists(file.path(results.folder, project.id, "tpm", 
                            paste0(project.id, "_", cluster.id, "_tpm.rds")))) {
    
    logger::log_info("Calculating TPM values ... ")
    
    tpm <- readRDS(file = file.path(results.folder, project.id, "tpm", paste0(project.id, "_", cluster.id, "_tpm.rds"))) %>% 
      dplyr::select(gene_id, all_of(cluster.samples))
    
    median_tpm <- tpm  %>%
      dplyr::mutate(tpm_median = matrixStats::rowMedians(x = as.matrix(.[2:(ncol(tpm))]))) %>%
      dplyr::select(gene_id, tpm_median) %>% 
      distinct(gene_id, .keep_all = T) %>%
      group_by(gene_id) %>% ## In case there are any duplicates, take the genes with the maximum tpms
      summarize_all(max) %>%
      ungroup()
    rm(tpm)
    
    ## The recount3 TPM values are keyed by Ensembl gene ID. Genes of the database with their own TPM value
    ## (Ensembl IDs) keep it. Genes without one (RefSeq-symbol or CHESS gene IDs) take the TPM of the genes
    ## with the same gene_name that have it (maximum, as for duplicated genes above).
    median_tpm_genes <- median_tpm %>%
      inner_join(y = master.gene %>% dplyr::select(id, gene_id, gene_name),
                 by = c("gene_id" = "gene_id"))
    
    median_tpm_by_symbol <- master.gene %>%
      dplyr::filter(!(id %in% median_tpm_genes$id), !is.na(gene_name)) %>%
      dplyr::select(id, gene_name) %>%
      inner_join(y = median_tpm_genes %>%
                   dplyr::filter(!is.na(gene_name)) %>%
                   dplyr::group_by(gene_name) %>%
                   dplyr::summarise(tpm_median = max(tpm_median), .groups = "drop"),
                 by = "gene_name")
    
    median_tpm_w_master_info <- dplyr::bind_rows(median_tpm_genes %>% dplyr::select(id, tpm_median),
                                                 median_tpm_by_symbol %>% dplyr::select(id, tpm_median)) %>%
      inner_join(y = master.transcript %>% dplyr::select(transcript_id = id, gene_id),
                 by = c("id" = "gene_id"),
                 multiple = "all") %>%
      dplyr::select(transcript_id, tpm_median) %>%
      left_join(y = bridge.transcript %>% dplyr::select(ref_junID, transcript_id),
                by = "transcript_id") %>% 
      drop_na()
    rm(median_tpm)
    
    
    db.introns <- db.introns %>%
      left_join(y = median_tpm_w_master_info, by = c("ref_junID")) %>% 
      dplyr::rename(gene_tpm = tpm_median) %>% 
      dplyr::select(-transcript_id)
    
  } else {
    stop("No TPM values found... ")
  } 
  
  return(db.introns)
}

AddIntronCategory <- function(db.introns) {
  
  db.introns[, "ref_type"] <- ""
  db.introns %>% head()
  
  ## TYPE 'BOTH'
  indx <- which(db.introns$MSR_Donor > 0 & db.introns$MSR_Acceptor > 0)
  db.introns[indx, "ref_type"] <- "both"
  logger::log_info("Introns type 'both': ",  db.introns[indx, ] %>% distinct(ref_junID) %>% nrow())
  
  
  ## TYPE 'DONOR'
  indx <- which(db.introns$MSR_Donor > 0 & db.introns$MSR_Acceptor == 0)
  db.introns[indx, "ref_type"] <- "donor"
  logger::log_info("Junctions type 'donor': ", db.introns[indx, ] %>% distinct(ref_junID) %>% nrow())
  
  
  ## TYPE 'ACCEPTOR'
  indx <- which(db.introns$MSR_Donor == 0 & db.introns$MSR_Acceptor > 0)
  db.introns[indx, "ref_type"] <- "acceptor"
  logger::log_info("Junctions type 'acceptor': ", db.introns[indx, ] %>% distinct(ref_junID) %>% nrow())
  
  
  # db.introns %>% nrow()
  # db.introns %>% distinct(ref_junID) %>% nrow()
  
  db.introns %>% 
    return()
}

CreateAndPopulateMissplicedChildTable <- function(database.sqlite, db.introns.final) {
  
  logger::log_info( "creating 'mis-spliced' table ... ")
  
  # dbRemoveTable(conn = con, "local_splicing_activity")
  query <- paste0("CREATE TABLE IF NOT EXISTS local_splicing_activity", 
                  "(id INTEGER NOT NULL,
                    ref_junID INTEGER NOT NULL,
                    novel_junID INTEGER,
                    ref_coordinates TEXT NOT NULL,
                    novel_coordinates TEXT,
                    ref_n_individuals INTEGER NOT NULL,
                    ref_sum_counts INTEGER NOT NULL,
                    novel_n_individuals INTEGER, 
                    novel_sum_counts INTEGER, 
                    MSR_D DOUBLE NOT NULL, 
                    MSR_A DOUBLE NOT NULL, 
                    gene_tpm DOUBLE,
                    novel_type TEXT,
                    ref_type TEXT NOT NULL,
                    mis_spliced BOOLEAN,
                    project TEXT NOT NULL,
                    cluster TEXT NOT NULL,
                    PRIMARY KEY (id))")
  
  ## Connect the database and set integrity
  con <- dbConnect(RSQLite::SQLite(), database.sqlite)
  DBI::dbExecute(conn = con, statement = "PRAGMA foreign_keys=1")
  
  ## Create the child table
  res <- DBI::dbSendQuery(conn = con, statement = query)
  DBI::dbClearResult(res)
  
  
  DBI::dbAppendTable(conn = con,
                     name = "local_splicing_activity", 
                     value = db.introns.final)
  
  ## CREATE INDEX
  #DBI::dbClearResult(DBI::dbSendQuery(conn = con, statement = "CREATE UNIQUE INDEX 'index_local_splicing_activity_novel_coordinates' ON 'local_splicing_activity'(novel_coordinates)"))
  #DBI::dbClearResult(DBI::dbSendQuery(conn = con, statement = "CREATE UNIQUE INDEX 'index_local_splicing_activity_ref_coordinates' ON 'local_splicing_activity'(ref_coordinates)"))
  DBI::dbClearResult(DBI::dbSendQuery(conn = con, statement = "CREATE UNIQUE INDEX 'index_local_splicing_activity_ref_junID' ON 'local_splicing_activity'(id)"))
  ## Disconnect the database
  DBI::dbDisconnect(conn = con)
  
  
  logger::log_info("'local_splicing_activity' table populated! ", db.introns.final %>% nrow(), " junctions stored!")
  
}

# CreateAndPopulateNeverMissplicedChildTable <- function(database.sqlite, cluster.id, project.id, db.introns.final){

#   logger::log_info( "creating 'never mis-spliced' table ... ")

#   query <- paste0("CREATE TABLE IF NOT EXISTS '", paste0(cluster.id, "_", project.id, "_nevermisspliced"), "'",
#                   "(ref_junID INTEGER NOT NULL,
#                   ref_n_individuals INTEGER NOT NULL,
#                   ref_sum_counts INTEGER NOT NULL,
#                   MSR_D DOUBLE NOT NULL,
#                   MSR_A DOUBLE NOT NULL,
#                   ref_type TEXT NOT NULL,
#                   gene_tpm DOUBLE,
#                   PRIMARY KEY (ref_junID),
#                   FOREIGN KEY (ref_junID) REFERENCES intron (ref_junID))")


#   ## Connect the database
#   con <- dbConnect(RSQLite::SQLite(), database.sqlite)
#   DBI::dbExecute(conn = con, statement = "PRAGMA foreign_keys=1")

#   ## Create the child table
#   res <- DBI::dbSendQuery(conn = con, statement = query)
#   DBI::dbClearResult(res)

#   ## POPULATE TABLE
#   DBI::dbAppendTable(conn = con,
#                      name = paste0(cluster.id, "_", project.id, "_nevermisspliced"),
#                      value = db.introns.final)

#   ## CREATE INDEX
#   query <- paste0("CREATE UNIQUE INDEX 'index_",
#                   paste0(cluster.id, "_", project.id, "_nevermisspliced"), "' ON '",
#                   paste0(cluster.id, "_", project.id, "_nevermisspliced"),"'(ref_junID)");

#   res <- DBI::dbSendQuery(conn = con, statement = query)
#   DBI::dbClearResult(res)

#   ## Disconnect the database
#   DBI::dbDisconnect(conn = con)

#   logger::log_info("'", cluster.id, "_", project.id, "_nevermisspliced' table populated! ",
#                    db.introns.final %>% nrow, " never mis-spliced introns stored!")

# }