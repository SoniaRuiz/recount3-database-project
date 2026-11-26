
#' Title
#'
#' @param cluster 
#' @param samples 
#' @param folder.name 
#'
#' @return
#' @export
#'
#' @examples
ExtractDistances <- function(cluster,
                             samples,
                             folder.name,
                             replace) {
  
  
  if (replace || !file.exists(file.path(folder.name, paste0(cluster, "_raw_distances_tidy.rds")))) {
    
    ## Obtain the distances across all samples
    df_all <- map_df(samples, function(sample) {
      
      file_name <- paste0(folder.name, "/", cluster, "_", sample, "_distances.rds")
      
      if (file.exists(file_name)) {
        df <- readRDS(file = file_name)
        logger::log_info(paste0("sample: ", sample, " - ", nrow(df), " split read pairings!"))
        return(df)
      } else {
        logger::log_info(paste0("sample: ", sample, " doesn't exist!"))
        return(NULL)
      }
    })
    
    saveRDS(object = df_all %>% distinct(novel_junID, ref_junID, .keep_all = T) %>% mutate(tissue = cluster),
            file = paste0(folder.name, "/", cluster, "_raw_distances_tidy.rds") )
    
   } else {
     logger::log_info(paste0("Sample '", cluster, "_raw_distances_tidy.rds' exists!"))
    }
  
  ## RELEASE SOME MEMORY
  rm(df_all)
  gc()
  
}
