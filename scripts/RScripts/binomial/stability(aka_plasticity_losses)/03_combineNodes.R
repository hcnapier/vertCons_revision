## 0.1 Load packages ----
require(dplyr)
require(tidyr)

## 0.2 Load data ----
setwd("~/Work/VertGenLab/Projects/vertCons/code/vertCons_revision/scripts/RScripts/rData")
nodeLosses <- readRDS("nodeLosses.rds")

# 1.0 Combine nodes -1-3 ----
nLossMat <- nodeLosses %>%
  select(CellType, nSuccess, Node) %>%
  pivot_wider(
    names_from = Node,   
    values_from = nSuccess 
  ) 
toCombine <- c("0", "1", "2", "3")
combinedNodes <- nLossMat[, toCombine, drop = FALSE]
H_3 <- rowSums(combinedNodes)
keep <- nLossMat[, !(colnames(nLossMat) %in% toCombine), drop = FALSE]
keep <- as.data.frame(keep)
rownames(keep) <- keep$CellType
keep$CellType <- NULL
nLossMat_combNodes <- cbind(H_3, keep)
nLossMat_combNodes <- as.matrix(nLossMat_combNodes)
nLossLong_combNodes <- as.data.frame(as.table(nLossMat_combNodes))
names(nLossLong_combNodes) <- c("CellType", "Node", "nLosses")
nregions <- nodeLosses %>%
  dplyr::filter(Node == 1) %>%
  select(nRegions)
nLossLong_combNodes$nRegions <- rep(nregions$nRegions, 14)
nLossLong_combNodes$nSuccess <- nLossLong_combNodes$nLosses
# Save 
setwd("~/Work/VertGenLab/Projects/vertCons/code/vertCons_revision/scripts/RScripts/rData")
saveRDS(nLossLong_combNodes, "nLossLong_combNodes.rds")

# Get other datasets ----
# Get total losses per node
totalNodeLosses_combNodes <- nLossLong_combNodes %>%
  select(Node, nLosses) %>%
  group_by(Node) %>%
  summarize(nLosses = sum(nLosses))

totalNodeRegions_losses_combNodes <- nLossLong_combNodes %>%
  select(Node, nRegions) %>%
  group_by(Node) %>%
  summarize(nRegions = sum(nRegions))
totalNodeRegions_losses_combNodes$name <- paste("Node", totalNodeRegions_losses_combNodes$Node, sep = "")
setwd("~/Work/VertGenLab/Projects/vertCons/code/vertCons_revision/scripts/RScripts/rData")
saveRDS(totalNodeRegions_losses_combNodes, "totalNodeRegions_losses_combNodes.rds")

# Get total losses per node
totalNodeLosses_combNodes <- nLossLong_combNodes %>%
  select(Node, nSuccess) %>%
  group_by(Node) %>%
  summarize(nLosses = sum(nSuccess))


# 1.0 Binomial test, all cell types ----
## 1.1 Set up output data structures ----
nodeNames_losses <- c("H_3", "Node4", "Node5", "Node6", "Node7", "Node8", "Node9", "Node10", "Node11", "Node12", "Node13", "Node14", "Node15", "Node16")
nNodes <- nrow(totalNodeRegions_losses_combNodes)
nCellTypes <- nrow(totalCellTypeRegions_losses)
binomPrMat_loss_combNodes <- matrix(ncol = nNodes, nrow = nCellTypes)
colnames(binomPrMat_loss_combNodes) <- c(nodeNames_losses)
rownames(binomPrMat_loss_combNodes) <- totalCellTypeRegions_losses_combNodes$CellType
nullPrMat_loss_combNodes <- matrix(ncol = nNodes, nrow = nCellTypes)
colnames(nullPrMat_loss_combNodes) <- nodeNames_losses
rownames(nullPrMat_loss_combNodes) <- totalCellTypeRegions_losses$CellType

enrichMat_loss_combNodes <- matrix(ncol = nNodes, nrow = nCellTypes)
colnames(enrichMat_loss_combNodes) <- nodeNames_losses
rownames(enrichMat_loss_combNodes) <- totalCellTypeRegions_losses$CellType

binomPvalMat_loss_combNodes <- matrix(ncol = nNodes, nrow = nCellTypes)
colnames(binomPvalMat_loss_combNodes) <- nodeNames_losses
rownames(binomPvalMat_loss_combNodes) <- totalCellTypeRegions_losses$CellType

## 1.2 Run binomial test for all cell types ----
nodes <- totalNodeLosses_combNodes$Node %>% unique
for(currNode in nodes){
  currNodeName <- totalNodeRegions_losses_combNodes$name[which(totalNodeRegions_losses_combNodes$Node == currNode)]
  if(currNodeName == "NodeH_3"){
    currNodeName = "H_3"
  }
  print(currNodeName)
  totalOlderNodeRegions <- totalNodeRegions_losses_combNodes$nRegions[which(totalNodeRegions_losses_combNodes$Node == currNode)]
  for(i in 1:nCellTypes){
    currCellType <- totalCellTypeRegions_losses$CellType[i]
    cellTypeDF <- nLossLong_combNodes %>%
      dplyr::filter(CellType == currCellType)
    nTrials <- cellTypeDF$nRegions[which(cellTypeDF$Node == currNode)]
    numerator <- totalNodeLosses_combNodes$nLosses[which(totalNodeLosses_combNodes$Node == currNode)] - cellTypeDF$nSuccess[which(cellTypeDF$Node == currNode)] # All success regions for node of interest - success regions in current cell type
    denominator <- totalOlderNodeRegions - nTrials  # All regions available at current node - 
    nSuccesses = cellTypeDF$nSuccess[which(cellTypeDF$Node == currNode)]
    nullPr <- numerator/denominator
    nullPrMat_loss_combNodes[currCellType,currNodeName] <- nullPr
    test <- binom.test(nSuccesses, nTrials, nullPr, alternative = "two.sided")
    binomPrMat_loss_combNodes[currCellType, currNodeName] <- test$estimate[[1]]
    binomPvalMat_loss_combNodes[currCellType, currNodeName] <- test$p.value[[1]]
    enrichMat_loss_combNodes[currCellType, currNodeName] <- (nSuccesses/nTrials)/nullPr
  }
}
binomSigMat_loss_combNodes <- binomPvalMat_loss_combNodes < 0.05
sum(binomSigMat_loss_combNodes)
colOrder <- c("H_3", "Node4", "Node5", "Node6", "Node7", "Node8", "Node9", "Node10", "Node11", "Node12", "Node13", "Node14", "Node15", "Node16")
binomSigMat_loss_combNodes <- binomSigMat_loss_combNodes[, colOrder]
binomPvalMat_loss_combNodes <- binomPvalMat_loss_combNodes[, colOrder]
binomPrMat_loss_combNodes <- binomPrMat_loss_combNodes[, colOrder]

setwd("~/Work/VertGenLab/Projects/vertCons/code/vertCons_revision/scripts/RScripts/rData")
saveRDS(binomPrMat_loss_combNodes, "binomPrMat_loss_combNodes.rds")
saveRDS(binomPvalMat_loss_combNodes, "binomPvalMat_loss_combNodes.rds")
saveRDS(nullPrMat_combNodes, "nullPrMat_loss_combNodes.rds")


# 2.0 Run binomial test for individual cell types
## 2.1 Neurons ----
neuronTypes <- c("excitatoryneuron", "inhibitoryneuron")
neuronGroupBinom_loss_combNodes <- subsetAndBinomCellTypeList(cellTypeList = neuronTypes, 
                                                    fullDF = nLossLong_combNodes, 
                                                    totalNodeRegions = totalNodeRegions_losses_combNodes,
                                                    totalNodeLosses = totalNodeLosses_combNodes,
                                                    nodeNames = nodeNames_losses, 
                                                    groupName = "Neurons", 
                                                    MYA = MYA_losses, 
                                                    type = "loss")
# Combine for plotting
neuron_binom_loss_combNodes <- do.call(rbind, neuronGroupBinom_loss_combNodes)
setwd("~/Work/VertGenLab/Projects/vertCons/code/vertCons_revision/scripts/RScripts/rData")
saveRDS(neuron_binom_loss_combNodes, "neuron_bionm_loss.rds")

## 2.2 Innate immune -----
immuneTypes <- c("macrophage", "microglia", "mast", "naturalkillert")
innateImmuneGroupBinom_loss_combNodes <- subsetAndBinomCellTypeList(cellTypeList = immuneTypes, 
                                                              fullDF = nLossLong_combNodes, 
                                                              totalNodeRegions = totalNodeRegions_losses_combNodes,
                                                              totalNodeLosses = totalNodeLosses_combNodes,
                                                              nodeNames = nodeNames_losses, 
                                                              groupName = "InnateImmune", 
                                                              MYA = MYA_losses, 
                                                              type = "loss")
# Combine for plotting
innateImmune_binom_loss_combNodes <- do.call(rbind, innateImmuneGroupBinom_loss_combNodes)
setwd("~/Work/VertGenLab/Projects/vertCons/code/vertCons_revision/scripts/RScripts/rData")
saveRDS(innateImmune_binom_loss_combNodes, "innateImmune_binom_loss_combNodes.rds")

## 2.3 Muscle ----
stageList <- c("developing", "adult")
muscleTypes <- c("smoothmuscle", "cardiomyocyte", "skeletalmyocyte")
muscleGroupBinom_loss_combNodes <- subsetAndBinomCellTypeList(stageList = stageList, 
                                                                    cellTypeList = muscleTypes, 
                                                                    fullDF = nLossLong_combNodes, 
                                                                    totalNodeRegions = totalNodeRegions_losses_combNodes,
                                                                    totalNodeLosses = totalNodeLosses_combNodes,
                                                                    nodeNames = nodeNames_losses, 
                                                                    groupName = "Muscle", 
                                                                    MYA = MYA_losses, 
                                                                    type = "loss")

# Combine for plotting
muscle_binom_loss_combNodes <- do.call(rbind, muscleGroupBinom_loss_combNodes)
setwd("~/Work/VertGenLab/Projects/vertCons/code/vertCons_revision/scripts/RScripts/rData")
saveRDS(muscle_binom_loss_combNodes, "muscle_binom_loss_combNodes.rds")
