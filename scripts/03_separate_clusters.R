#' Title
#' Each recount3 project has a different data source, hence the metadata is structured differently
#' This function extracts the metadata (clusters, RIN, etc) from each recount3 project depending on its data source
#' @param project.metadata raw metadata object as provided by recount3 (https://rdrr.io/bioc/recount3/man/read_metadata.html)
#' @param data.source source of the project in recount3. It can be:
#' - "data_sources/sra"  
#' - "data_sources/gtex" 
#' - "data_sources/tcga"
#'
#' @return
#' an standardised metadata object 
#' @export
#'
#' @examples
SeparateClusters <- function(recount3.project.IDs,
                             project.metadata,
                             data.source) {
  
  
  if ( data.source == "data_sources/gtex" ) {
    
    project_metadata_tidy <- project.metadata %>%
      as_tibble()  %>%
      mutate(gtex.smrin = gtex.smrin %>% as.double()) %>%
      filter(gtex.smafrze != "EXCLUDE",
             #!(gtex.smtsd %in% c("Brain - Cortex", "Brain - Cerebellum")),
             gtex.smrin >= 6.0) ## Only fresh-frozen preserved tissues
    
    
    stopifnot(
      "Still there are samples with RIN < 6 and labelled as EXCLUDE" =
        !any(project_metadata_tidy$gtex.smrin < 6)
    )
    stopifnot(
      "Still there are samples labelled as EXCLUDE" =
        !any(project_metadata_tidy$gtex.smafrze == "EXCLUDE")
    )
    
    
    ## TODO same standard column names as with data_sources/sra projects
    project_metadata_tidy <- data.frame(sample_id =  project_metadata_tidy$external_id %>% as.character(),
                                        age = project_metadata_tidy$gtex.age %>% as.character(),
                                        rin = project_metadata_tidy$gtex.smrin %>% as.double(),
                                        gender = project_metadata_tidy$gtex.sex %>% as.character(),
                                        cluster = str_remove_all(project_metadata_tidy$gtex.smtsd, " "),
                                        smnabtcht = project_metadata_tidy$gtex.smnabtcht,
                                        smafrze = project_metadata_tidy$gtex.smafrze,
                                        avg_read_length = project_metadata_tidy$recount_seq_qc.avg_len,
                                        all_mapped_reads = project_metadata_tidy$recount_qc.star.all_mapped_reads,
                                        SRA_project = project_metadata_tidy$recount_project.project) 
    
    
    
    
  } else if (data.source == "data_sources/sra") {
    
    project_metadata_tidy <- project.metadata %>%
      as_tibble() %>%
      dplyr::select(external_id, 
                    sra.experiment_title, 
                    sra.sample_attributes, 
                    sra.experiment_attributes,
                    all_mapped_reads = recount_qc.star.all_mapped_reads) %>%
      mutate(rn = row_number()) %>%
      separate_rows(sra.sample_attributes, sep = "\\|\\s*") %>%
      separate(sra.sample_attributes, into = c('col1', 'col2'), sep = ";;") %>% 
      pivot_wider(names_from = col1, values_from = col2) %>% 
      dplyr::select(-rn) %>%
      as.data.frame() %>%
      dplyr::select(-any_of("sample_id")) %>%
      dplyr::rename(sample_id = external_id)
    
    
    
    if (recount3.project.IDs == "SRP158367") {
      
      project_metadata_tidy <- project_metadata_tidy %>%
        dplyr::rename(cluster = source_name)
      
    } else if (recount3.project.IDs == "ERP108653") {
      
      project_metadata_tidy <- project_metadata_tidy %>%
        mutate(cell_line = coalesce(cell_line, `cell line`),
               cell_type = coalesce(cell_type, `cell type`),
               single_cell_id = sub(".*single cell identifier;;", "", sra.experiment_attributes)) %>%
        select(sample_id, phenotype, cell_line, cell_type, genotype,
               single_cell_id, all_mapped_reads) %>%
        dplyr::rename(cluster = phenotype)
      
      table(project_metadata_tidy$cluster, useNA = "ifany")
      table(project_metadata_tidy$cell_line, useNA = "ifany")
      
    } else if (recount3.project.IDs == "ERP012552") {
      
      project_metadata_tidy <- project_metadata_tidy %>%
        mutate(cluster = gsub(" ", "_", `developmental stage`))
      
    } else if (recount3.project.IDs == "SRP214073") {
      
      table(project_metadata_tidy$sample_id %>% length())
      names(project_metadata_tidy)
      head(project_metadata_tidy)
     
      project_metadata_tidy <- project_metadata_tidy %>%
        dplyr::rename(genotype = `genotype/variation`) %>%
        mutate(gsm = sub(":.*", "", sra.experiment_title),
               cluster = gsub("/", "_", genotype))   # WT_WT, WT_H1047R, H1047R_H1047R
      
      table(project_metadata_tidy$cluster, useNA = "ifany")   # expect 12 each
      
    } else if (recount3.project.IDs == "SRP090306") {
      
      project_metadata_tidy <- project_metadata_tidy %>%
        mutate(title = sub("^GSM[0-9]+: ([^;]+);.*", "\\1", sra.experiment_title),
               cluster = ifelse(grepl("Primed|Reprimed", title), "primed", "naive"))
      table(project_metadata_tidy$cluster)   # expect naive 11, primed 3
      
    } else if (recount3.project.IDs == "SRP159458") {
      
      project_metadata_tidy <- project_metadata_tidy %>%
        mutate(gsm = sub("^(GSM[0-9]+):.*", "\\1", sra.experiment_title),
               cluster = case_when(
                 Stage == "pre-implantation stage"  ~ "ICM",
                 Stage == "peri-implantation stage" ~ "PICMI",
                 Stage == "post-implantation stage" ~ "hESC"))
      
      table(project_metadata_tidy$cluster, useNA = "ifany")   # expect 12 each, no NA
      table(project_metadata_tidy$gsm, project_metadata_tidy$cluster)
      
    } else if(recount3.project.IDs == "SRP062850") {
      
      project_metadata_tidy <- project_metadata_tidy %>%
        mutate(gsm = sub("^(GSM[0-9]+):.*", "\\1", sra.experiment_title),
               cluster = case_when(
                 `developmental stage` == "Immature oocyte"                          ~ "oocyte_immature",
                 `developmental stage` == "Mature oocyte"                            ~ "oocyte_mature",
                 `developmental stage` == "1-cell embryo"                            ~ "embryo_1cell",
                 `developmental stage` == "2-,4-,and 8-cell embryo"                  ~ "embryo_cleavage",
                 `developmental stage` == "Morula"                                   ~ "embryo_morula",
                 `developmental stage` == "Blastocyst; ICM and polar trophectoderm"  ~ "blastocyst_ICM",
                 `developmental stage` == "Blastocyst; mural trophectoderm"          ~ "blastocyst_TE"))
      
      table(project_metadata_tidy$cluster, useNA = "ifany")   # expect no NA, total 32
      table(project_metadata_tidy$gsm, project_metadata_tidy$cluster)
      
    } else if (recount3.project.IDs == "SRP050892") {

      project_metadata_tidy <- project_metadata_tidy %>%
        mutate(title = sub("^GSM[0-9]+: ([^;]+);.*", "\\1", sra.experiment_title),
               cluster = case_when(
                 grepl("^H1 +Human Embryonic", title)           ~ "H1_hESC",
                 grepl("^Day 13 NPC Only", title)               ~ "NPC_day13",
                 grepl("NPC \\+ EC \\+ MSC \\+ MG", title)      ~ "construct_day21_NPC_EC_MSC_MG",
                 grepl("^Day 21 NPC \\+ EC \\+ MSC", title)     ~ "construct_day21_NPC_EC_MSC",
                 grepl("^Day 16 un[0-9]", title)                ~ "screen_day16_untreated",
                 grepl("^Day 21 un[0-9]", title)                ~ "screen_day21_untreated",
                 grepl("^Day 16 [bct][0-9]", title)             ~ "screen_day16",
                 grepl("^Day 21 [bct][0-9]", title)             ~ "screen_day21"))
      
      table(project_metadata_tidy$cluster, useNA = "ifany")
      
    } else if (recount3.project.IDs == "SRP108121") {
      
      project_metadata_tidy <- project_metadata_tidy %>%
        mutate(state = gsub(" ", "_", `sampled time point`),
               geno  = sub("-/-", "_KO", `genotype/variation`, fixed = TRUE),
               geno  = sub(" \\+", "_plus_", geno),
               geno  = gsub(" ", "_", geno),
               cluster = paste(state, geno, sep = "_"))
      
      length(unique(project_metadata_tidy$cluster))   # expect 44
      table(project_metadata_tidy$cluster, useNA = "ifany")
      
    } else if(recount3.project.IDs == "SRP096016") {
  
      project_metadata_tidy <- project_metadata_tidy %>%
        mutate(ttl = sub("^GSM[0-9]+: ([^;]+);.*", "\\1", sra.experiment_title),
               cluster = case_when(
                 grepl("gonad", ttl)               ~ "fetal_gonad_germ_cells",
                 grepl("4i PGCLC", ttl)            ~ "4i_PGCLC",
                 grepl("4i WIS2", ttl)             ~ "4i_hESC",
                 grepl("PGCLC with SCF", ttl)      ~ "PGCLC_with_SCF",
                 grepl("PGCLC without SCF", ttl)   ~ "PGCLC_without_SCF",
                 grepl("iMeLC", ttl)               ~ "iMeLC",
                 grepl("hESC", ttl)                ~ "hESC"))
      
      table(project_metadata_tidy$cluster, useNA = "ifany")
      
    } else if(recount3.project.IDs == "SRP113012") {
      
      project_metadata_tidy <- project_metadata_tidy %>%
        mutate(cluster = case_when(
          `cell type` == "human embryonic stem cells" ~ "hESC",
          `cell type` == "definitive endoderm"        ~ "definitive_endoderm",
          `cell type` == "splanchnic mesoderm"        ~ "splanchnic_mesoderm",
          `cell type` == "neural progenitor cells"    ~ "neural_progenitor",
          `cell type` == "pre-neural crest cells"     ~ "pre_neural_crest"))
      
      table(project_metadata_tidy$cluster, useNA = "ifany")   # expect 6, 4, 4, 4, 4; no NA
      
    }
    
    
    
    names(project_metadata_tidy) <- gsub(" ", "_", names(project_metadata_tidy))
    
    
    project_metadata_tidy <- project_metadata_tidy %>%
      mutate(cluster = cluster %>% as.factor(),
             #rin_score = rin_score %>% as.double(),
             avg_read_length = project.metadata %>% as_tibble %>% filter(external_id %in% project_metadata_tidy$sample_id) %>% pull(recount_seq_qc.avg_len),
             SRA_project = project.metadata %>% as_tibble %>% filter(external_id %in% project_metadata_tidy$sample_id) %>% pull(recount_project.project) )
    
    
  } else if (data.source == "data_sources/tcga") {
    
    
      project_metadata_tidy <- project.metadata %>%
        as_tibble()
      
      # project_metadata_tidy %>% dplyr::count(tcga.cgc_sample_sample_type)
      # project_metadata_tidy[1:2,] %>% gather(key = "rail_id") %>% view
      # project_metadata_tidy$tcga.gdc_cases.samples.sample_type_id
      
      if ( any(is.na(project_metadata_tidy$tcga.cgc_sample_sample_type)) ) {
        project_metadata_tidy <- project_metadata_tidy[-which(is.na(project_metadata_tidy$tcga.cgc_sample_sample_type)),]
      }
      if ( any(project_metadata_tidy$tcga.cgc_sample_sample_type == "") ) {
        
        message(project_metadata_tidy$recount_project.project %>% unique," has empty tcga.cgc_sample_sample_type! Replacing...")
         
        idx <- which(project_metadata_tidy$tcga.cgc_sample_sample_type == "")
        project_metadata_tidy[idx,"tcga.cgc_sample_sample_type"] <- project_metadata_tidy[idx,"tcga.gdc_cases.samples.sample_type"][[1]]
      
        if (any(project_metadata_tidy$tcga.cgc_sample_sample_type == "") ) {
          message("ERROR...still some clusters are detected as string empty ''")
          break;
        }
         
      }
      
      # project_metadata_tidy %>% dplyr::count(tcga.cgc_sample_sample_type)
      
      project_metadata_tidy <- data.frame(sample_id =  project_metadata_tidy$external_id %>% as.character(),
                                          
                                          age = (project_metadata_tidy$tcga.gdc_cases.demographic.year_of_death - 
                                                  project_metadata_tidy$tcga.gdc_cases.demographic.year_of_birth) %>% as.character(),
                                          
                                          #rin = project_metadata_tidy$gtex.smrin %>% as.double(),
                                          gender = project_metadata_tidy$tcga.gdc_cases.demographic.gender |> as.character(),
                                          ethnicity =  project_metadata_tidy$tcga.gdc_cases.demographic.ethnicity |> as.character(),
                                          race = project_metadata_tidy$tcga.gdc_cases.demographic.race |> as.character(),
                                          
                                          individual_id = project_metadata_tidy$tcga.gdc_cases.submitter_id %>% as.character(),
                                          
                                          cluster = str_remove_all(project_metadata_tidy$tcga.cgc_sample_sample_type |> as.character(), pattern = " "),
                                          tumor = project_metadata_tidy$tcga.gdc_cases.project.name |> as.character(),
                                          site = project_metadata_tidy$tcga.cgc_case_primary_site |> as.character(),
                                          sample_type = project_metadata_tidy$tcga.gdc_cases.samples.sample_type_id ,
                                          
                                          smnabtcht = project_metadata_tidy$tcga.cgc_case_batch_number,
                                          #smafrze = project_metadata_tidy$gtex.smafrze,
                                          avg_read_length = project_metadata_tidy$recount_qc.star.average_input_read_length,
                                          all_mapped_reads = project_metadata_tidy$recount_qc.star.all_mapped_reads,
                                          SRA_project = project_metadata_tidy$recount_project.project) 
  }
  
  return(project_metadata_tidy)
  
}


####################################
# Previous SRA projects processed: 
####################################

# if ( recount3.project.IDs == "SRP151040" ) {
#   
#   project_metadata_tidy <- project_metadata_tidy %>%
#     rowwise() %>%
#     dplyr::mutate(cluster = paste0(`cell type`, " - " ,`disease state`) %>% 
#                     str_remove_all(pattern = "\\'") %>% 
#                     str_remove(" ")) %>%
#     ungroup()
#   
# } else if ( recount3.project.IDs == "SRP100948" ) {
#   
#   project_metadata_tidy <- project_metadata_tidy %>%
#     rowwise() %>%
#     dplyr::mutate(cluster = diagnosis %>% str_remove_all(pattern = "\\'")) %>%
#     dplyr::mutate(cluster = cluster %>% str_remove(pattern = " ")) %>%
#     ungroup() %>%
#     mutate(rin_score = if (exists('rin_score', where = project_metadata_tidy)) rin_score else NA) %>%
#     mutate_at(vars(one_of('rin_score')), as.double) %>%
#     dplyr::rename(age = "age at death",
#                   rin = "rin_score",
#                   gender = if (exists('Sex', where = project_metadata_tidy)) "Sex" else "gender") %>%
#     mutate(age = age %>% as.integer()) %>%
#     as_tibble()
#   
# } else if ( recount3.project.IDs == "SRP181886" ) {
#   
#   project_metadata_tidy <- project_metadata_tidy %>%
#     rowwise() %>%
#     dplyr::mutate(cluster = diagnosis %>% str_remove_all(pattern = "\\'")) %>%
#     dplyr::mutate(cluster = cluster %>% str_remove(pattern = " ")) %>%
#     ungroup() %>%
#     mutate(rin_score = if (exists('rin_score', where = project_metadata_tidy)) rin_score else NA) %>%
#     mutate_at(vars(one_of('rin_score')), as.double) %>%
#     dplyr::rename(rin = "rin_score",
#                   gender = if (exists('Sex', where = project_metadata_tidy)) "Sex" else "gender") %>%
#     mutate(age = age %>% as.integer()) %>%
#     as_tibble()
#   
# } else if ( recount3.project.IDs == "SRP058181" ) {
#   
#   project_metadata_tidy <- project_metadata_tidy %>%
#     mutate(cluster = ifelse( test = str_detect(sra.experiment_title, pattern="P"),
#                              yes = "ParkinsonsDisease",
#                              no = "Control")) %>%
#     mutate(rin_score = if (exists('rin_score', where = project_metadata_tidy)) rin_score else NA) %>%
#     mutate_at(vars(one_of('rin_score')), as.double) %>%
#     dplyr::rename(age = "age at death",
#                   rin = "rin_score",
#                   gender = if (exists('Sex', where = project_metadata_tidy)) "Sex" else "gender") %>%
#     mutate(age = age %>% as.integer()) %>%
#     as_tibble()
# } else if ( recount3.project.IDs == "SRP103588" ) {
#   
#   project_metadata_tidy <- project_metadata_tidy %>%
#     rowwise() %>%
#     dplyr::mutate(cluster = ifelse( test = str_detect(sra.experiment_title, pattern="CTRL"),
#                              yes = "Control",
#                              no = "FamilialAD")) %>%
#     ungroup() 
# } else if ( recount3.project.IDs == "SRP083135" ) {
#   
#   project_metadata_tidy <- project_metadata_tidy %>%
#     #separate_rows(sra.experiment_title, sep = "\\:\\s*") %>%
#     separate(sra.experiment_title, into = c('col1', 'organism', 'library'), sep = ";") %>% 
#     dplyr::rename(cluster = source_name) |>
#     separate(col1, into = c('GSM', 'source'), sep = ":") 

# } else