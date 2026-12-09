# Combines z-scores for similar cell types usin Stouffer's method
# Hailey Napier
# 8/6/26

library(dplyr)
library(stringr)

stouffer_cellTypes <- function(fullDF, pattern, MYA = NULL){
  # TRUE for rows whose cellType matches every pattern
  keep <- Reduce(`&`, lapply(pattern, function(p) str_detect(fullDF$cellType, p)))
  tmp <- filter(fullDF, keep)
  
  nSubtypes <- n_distinct(tmp$cellType)
  
  outDF <- tmp %>%
    group_by(node) %>%
    summarize(combZscore = sum(zscore) / sqrt(nSubtypes), .groups = "drop") %>%
    mutate(cellType = paste(pattern, collapse = "_"))
  
  if(!is.null(MYA)){
    outDF$MYA <- MYA
  }
  return(outDF)
}