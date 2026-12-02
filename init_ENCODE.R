
# source("/rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/recount3-database-project/init_ENCODE.R")


.libPaths( c( "/usr/local/Cluster-Apps/R/4.3.1-icelake/lib64/R/library",
              "/rds/user/sg2173/hpc-work/moved_from_home_dir/R/x86_64-pc-linux-gnu-library/4.3",
              .libPaths() ) )

suppressPackageStartupMessages({
  library(tidyverse)
  library(SummarizedExperiment)
  library(data.table)
  library(GenomicRanges)
  library(DBI, lib.loc = "/rds/user/sg2173/hpc-work/moved_from_home_dir/R/x86_64-pc-linux-gnu-library/4.3")
  
  library(RSQLite, lib.loc = "/rds/user/sg2173/hpc-work/moved_from_home_dir/R/x86_64-pc-linux-gnu-library/4.3")
  library(here)
  library(logger)
  library(foreach)
  library(doParallel)
  library(Biostrings)
  library(biomaRt)
  library(protr)
  library(optparse)
  library(doSNOW)
  library(reticulate)
  library(org.Hs.eg.db)
})

## .libPaths("~/R/x86_64-pc-linux-gnu-library/4.3")

#####################################
## SET MAIN VARIABLES
#####################################

## This is the Ensembl gtf transcriptome version 
gtf_version <- "URA"

## This is the name of the project producing the database
min_supporting_reads <- 1
analysis_type <- Sys.getenv("ENCODE_ANALYSIS_TYPE", unset = "CRISPR") ## "CRISPR" or "shRNA": sbatch slurm_init_ENCODE.sh <type>
stopifnot(analysis_type %in% c("CRISPR", "shRNA"))

main_project <- paste0("ENCODE_SR_", min_supporting_reads, "read_", analysis_type)

base_folder <- "/rds/user/sg2173/hpc-work/moved_from_home_dir/PROJECTS/srRNAseq/recount3-database-project/"

args <-
  list(
    replace = FALSE,
    num_cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "74")),
    
    base_folder = base_folder,
    dependencies_folder = file.path(base_folder, "dependencies"),
    
    gtf_version = gtf_version,
    gtf_path = "/home/sg2173/rds/rds-rytenlab-2Hstq49W5EY/sruiz/reference/URA/URA_tidy.gtf",
    
    tools_folder = file.path("/home/sg2173/tools"),
    
    database_folder = file.path(base_folder, "database", main_project, gtf_version),
    database_root_folder = file.path(base_folder, "database", main_project),
    
    results_folder = file.path(base_folder, "results", main_project, gtf_version),
    logs_folder = file.path(base_folder, "logs"),
    tpm_folder = file.path(base_folder, "results", main_project,gtf_version)
  )

dir.create(path = args$database_folder, recursive = T, showWarnings = F)
dir.create(path = args$database_root_folder, recursive = T, showWarnings = F)
dir.create(path = args$results_folder, recursive = T, showWarnings = F)
dir.create(path = args$logs, recursive = T, showWarnings = F)

dir.create(path = args$tpm_folder, recursive = T, showWarnings = F)
dir.create(path = args$tools_folder, recursive = T, showWarnings = F)



#####################################
## CREATE LOG
#####################################

log_file <- file.path(args$logs_folder, paste0("Splicing_Analysis_ENCODE_", gtf_version, "_", analysis_type, ".log"))
logger::log_appender(logger::appender_tee(log_file, append = T))
logger_layout <- logger::layout_glue_generator(format = '[{time}] [{level}] {msg}')
logger::log_layout(logger_layout)



#####################################
## LOAD SOURCE SCRIPTS
#####################################

files.sources = list.files(path = file.path(args$base_folder,"scripts"))
sapply(file.path(args$base_folder,"scripts", files.sources), source)


# logger::log_info("Source files loaded!")


#######################################################
## Load the ENCODE Metadata
## If the metadata file does not exists, then download
## the .bam files corresponding to each knockdown 
## experiment
#######################################################

metadata_path <- paste0(args$results_folder, "/metadata_", analysis_type, "_samples.tsv")

## 1. Download metadata per RBP from ENCODE
metadata <- if (!file.exists(metadata_path)) {
  metadata <- ENCODEDownloadMetadata(experiment_type = analysis_type,
                                     results_path = args$results_folder,
                                     dependencies_path = args$dependencies_folder)
  metadata$assay |> unique() |> print()
} else { readr::read_tsv(file = metadata_path, show_col_types = F) }

target_RBPs <- (metadata %>% dplyr::pull(target_gene) %>% unique())


## 2. Download WesternBlotting PCR efficiency per RBP
DownloadKnockdownEfficiencyWB(metadata, 
                              results.path = args$results_folder,
                              replace = args$replace,
                              num.cores = args$num_cores)



## 3. Download TPM gene data per RBP experiment
## Only for the RBPs whose TPM files are missing (the database child tables need them)
tpm_missing <- target_RBPs[!purrr::map_lgl(target_RBPs, function(rbp)
  all(file.exists(file.path(args$tpm_folder, rbp, "tpm", paste0(rbp, "_", c("case", "control"), "_tpm.rds")))))]
if (length(tpm_missing) > 0) {
  logger::log_info("Downloading the TPM values of ", length(tpm_missing), " RBPs ...")
  DownloadKnockdownEfficiencyTPM(metadata %>% dplyr::filter(target_gene %in% tpm_missing),
                                 results.path = args$tpm_folder,
                                 replace = TRUE,
                                 num.cores = min(args$num_cores, 16))
}


## 4. If not all sample experiments have been downloaded and their junctions extracted, download the .bam files
for (RBP in target_RBPs) {
  
  # RBP = target_RBPs[1]
  # RBP = "ADAR"
  
  if ((nrow(CheckDownloadedFiles(RBP.metadata = metadata %>% filter(target_gene == RBP), 
                                RBP.path = file.path(args$results_folder, RBP, "/"))) != 
      nrow(metadata %>% filter(target_gene == RBP)))) {
    
    ## Download .bam files
    ENCODEDownloadBams(metadata = metadata, 
                       results.path = args$results_folder,
                       regtools.path = file.path(args$tools_folder, "regtools/build/"),
                       samtools.path = file.path(args$tools_folder, "samtools-1.21/bin/"),
                       download.cores = args$num_cores,
                       samtools.threads = 1,
                       samtools.memory = "1G")
  } else {
    message(RBP, " - bam files already downloaded and junctions extracted!")
  }

}



#####################################
## INIT - DATABASE PROJECT
#####################################

  
  #################################################
  ## PREPARE JUNCTIONS FROM KNOCKDOWN EXPERIMENTS


  ## TRUE = regenerate junction reading, QC level 1, base data, pairing and database-level files in one go.
  ## Set to FALSE once these steps have completed.
  replace_pipeline <- as.logical(Sys.getenv("ENCODE_REPLACE_PIPELINE", unset = "TRUE"))

  logger::log_info("Starting 'PrepareEncodeData' function ...")
  PrepareEncodeData(metadata = metadata,
                    RBP.source.path = args$results_folder,
                    results.path = args$results_folder,
                    database.path = args$database_root_folder,
                    gtf.version = args$gtf_version,
                    blacklist.path = file.path(args$dependencies_folder, "hg38-blacklist.v2.bed"),
                    gtf.path = args$gtf_path,
                    ENCODE.silencing.series = analysis_type,
                    num.cores = args$num_cores,
                    replace = FALSE)
  
  
  
  
  #################################################
  ## JUNCTION PAIRING AND QC
  

  JunctionPairing(recount3.project.IDs = target_RBPs,
                  results.folder = args$results_folder,
                  num.cores = args$num_cores,
                  replace = FALSE)

  GetAllAnnotatedSplitReads(recount3.project.IDs = target_RBPs,
                            database.folder = args$database_folder,
                            results.folder = args$results_folder,
                            num.cores = args$num_cores,
                            replace = replace_pipeline)
  
  GetAllRawJxnPairings(recount3.project.IDs = target_RBPs,
                       database.folder = args$database_folder,
                       results.folder = args$results_folder,
                       num.cores = args$num_cores,
                       replace = replace_pipeline)
  
  GetAllRawNovelCombos(recount3.project.IDs = target_RBPs,
                       database.folder = args$database_folder,
                       results.folder = args$results_folder,
                       replace = replace_pipeline)
  
  GetAllRawUnannotated(recount3.project.IDs = target_RBPs,
                       database.folder = args$database_folder,
                       results.folder = args$results_folder,
                       replace = replace_pipeline)


  #################################################
  ## DATA BASE PREP


  all_final_projects_used <- readRDS(file.path(args$results_folder, "all_final_projects_used.rds"))

  
  TidyDataPriorSQL(recount3.project.IDs = all_final_projects_used,
                  database.folder = args$database_folder,
                  levelqc1.folder = args$database_folder,
                  results.folder = args$results_folder,
                  replace = replace_pipeline)
  
  
  GenerateTranscriptBiotypePercentage(gtf.path = args$gtf_path,
                                      dependencies.folder = args$dependencies_folder,
                                      database.folder = args$database_folder,
                                      replace = replace_pipeline)



  #################################################
  ## DATA BASE BUILD

  database_sqlite_file <- paste0(args$database_folder,  "/", main_project, ".sqlite")
  SqlDatabaseGeneration(database.sqlite = database_sqlite_file,
                        recount3.project.IDs = all_final_projects_used,
                        database.folder = args$database_folder,
                        results.folder = args$results_folder,
                        dependencies.folder = args$dependencies_folder,
                        gtf.path =  args$gtf_path,
                        max.ent.tool.path = file.path(args$dependencies_folder, "fordownload"),
                        bedtools.path = "/home/sg2173/rds/hpc-work/moved_from_home_dir/tools/bedtools2",
                        hs.fasta.path = file.path(args$dependencies_folder, "Homo_sapiens.GRCh38.dna.primary_assembly.fa"),
                        phastcons.bw.path = file.path(args$dependencies_folder, "hg38.phastCons17way.bw"),
                        cdts.bw.path = file.path(args$dependencies_folder, "CDTS_percentile_N7794_unrelated_all_chrs.bw"),
                        mane.gtf.path = file.path(args$dependencies_folder, "MANE.GRCh38.v1.5.ensembl_genomic.gtf"),
                        utr.introns.path = file.path(args$dependencies_folder, paste0("UTR_introns_hg38.", args$gtf_version, ".rds")),
                        circRNA.path = file.path(args$dependencies_folder, "circRNA_circAtlas_hg38_v3.txt"),
                        miRNA.path = file.path(args$dependencies_folder, "miRNA_mirgenedb_hg38.gff"),
                        replace = args$replace,
                        discard.minor.introns = FALSE,
                        remove.all = args$replace,
                        tmp.dir = args$tmp_folder)

