# 1.0 Setup ----
## 0.1 Load packages ----
.libPaths(c("~/R/packages/4.6.1"))
options(repos = c(CRAN = "https://cloud.r-project.org")) 
require(dplyr)
require(ggplot2)
require(ggsignif)
require(ape)
set.seed(42)

## 0.2 Load data ----
#setwd("/work/hcn4/260630_vertCons_wd/scTrx/uce_distances/uce_distances_pairwise")
#setwd("/work/hcn4/260630_vertCons_wd/scTrx/uce_distances/uce_distances/center_pairwise")
#mac <- read.csv(gzfile("pairwise_mac.csv.gz"))
#endo <- read.csv(gzfile("pairwise_endothelial.csv.gz"))
#troph <- read.csv(gzfile("pairwise_trophoblast.csv.gz"))
#setwd("/work/hcn4/260630_vertCons_wd/scTrx/uce_distances")
#subtypePairwise <- read.csv(gzfile("261005_center_pairwise.csv.gz"))
setwd("/work/hcn4/260630_vertCons_wd/scTrx/uce_distances")
#all <- read.csv(gzfile("261009_studyCenter_pairwise_broad.csv.gz"))
all <- read.csv(gzfile("261207_studyCenter_cellSubset_pairwise_broad.csv.gz"))
#all <- read.csv(gzfile("261208_studyCenter_stbSubset_pairwise_broad.csv.gz"))

## 0.3 Load functions ----
setwd("/hpc/group/vertgenlab/hailey/vertCons/code/vertCons_revision/scripts/RScripts/functions")
source("downsampleUCEDistances.R")
source("plotPairwiseUCEDist.R")

# 1.0 Data processing ----
## 1.1 Filter out same species comparisons ----
all_filt <- all %>%
  filter(species1 != species2)

## 1.2 Cell type subsetting ----
macFilt <- all_filt %>%
  filter(broad_cell_type == "macrophage")
endoFilt <- all_filt %>% 
  filter(broad_cell_type == "endothelial")
trophFilt <- all_filt %>%
  filter(broad_cell_type == "trophoblast")

## 1.2 Downsample to 100 cells per species ----
macDown <- downsampleUCEDistances(macFilt, 100)
endoDown <- downsampleUCEDistances(endoFilt, 100)
trophDown <- downsampleUCEDistances(trophFilt, 100)

## 1.3 Merge into one dataframe ----
macDown$cellType <- "Macrophage"
endoDown$cellType <- "Endothelial Cell"
trophDown$cellType <- "Trophoblast"
macDown$color <- "#88CCEE"
endoDown$color <- "#999933"
trophDown$color <- "#DDAA33"
uceDist <- bind_rows(macDown, endoDown)
uceDist <- bind_rows(uceDist, trophDown)
legendKey <- uceDist %>%
  distinct(color, cellType) %>%
  arrange(cellType)


# 2.0 Get difference in means ----
anova_model <- aov(distance ~ cellType, data = uceDist)
summary(anova_model) # there is a difference in the means 
TukeyHSD(anova_model) # each cell type mean is different from the others


# 3.0 BW plot ----
uceDist_bwPlot <- ggplot(data = uceDist, aes(x = cellType, y = distance)) + 
  geom_violin(aes(color = color, fill = color), alpha = 0.1) + 
  geom_boxplot(aes(color = color), width = 0.5) + 
  scale_color_identity() + 
  scale_fill_identity() + 
  theme_minimal() + 
  geom_signif(
    comparisons = list(c("Trophoblast", "Macrophage")), 
    map_signif_level = TRUE, textsize = 6, color = "azure4", y_position = 1.85) +
  geom_signif(
    comparisons = list(c("Endothelial Cell", "Macrophage")), 
    map_signif_level = TRUE, textsize = 6, y_position = 1.7, color = "azure4") +
  labs(y = "UCE Embedding Distance", 
       x = "Placental Cell Type") + 
  ylim(0, 2.1) + 
  theme(text = element_text(family = "Helvetica"))
uceDist_bwPlot
setwd("/hpc/group/vertgenlab/hailey/vertCons/code/vertCons_revision/figures/fig4")
ggsave("uceDist_bwPlot.png", uceDist_bwPlot, width = 6, height = 4, bg = "transparent")


# 4.0 Line plot -----
## All trophoblasts together ----
uceMeans <- uceDist %>%
  group_by(color) %>%
  summarise(meanDist = mean(distance, na.rm = TRUE)) 

# Test for normality
macTest <- downsampleUCEDistances(macFilt, 5)
endoTest <- downsampleUCEDistances(endoFilt, 5)
trophTest <- downsampleUCEDistances(trophFilt, 5)
shapiro.test(macTest$distance)
shapiro.test(endoTest$distance)
shapiro.test(trophTest$distance)

# Pairwise tests on mean distance between colors
pw <- pairwise.wilcox.test(uceDist$distance, uceDist$color,
                           p.adjust.method = "BH", paired = TRUE)

sigDF <- as.data.frame(as.table(pw$p.value)) %>%
  filter(!is.na(Freq)) %>%
  transmute(g1 = as.character(Var1), g2 = as.character(Var2), p = Freq) %>%
  mutate(stars = case_when(p < 0.001 ~ "***",
                           p < 0.01  ~ "**",
                           p < 0.05  ~ "*",
                           TRUE      ~ "ns")) %>%
  left_join(uceMeans, by = c("g1" = "color")) %>% rename(x1 = meanDist) %>%
  left_join(uceMeans, by = c("g2" = "color")) %>% rename(x2 = meanDist)

# Place brackets above the tallest density curve
maxDens <- uceDist %>%
  group_by(color) %>%
  summarise(peak = max(density(distance, na.rm = TRUE)$y)) %>%
  pull(peak) %>% max()
step <- 0.08 * maxDens

sigDF <- sigDF %>%
  mutate(xmin = pmin(x1, x2), xmax = pmax(x1, x2)) %>%
  arrange(xmax - xmin) %>%                 # short brackets lowest
  mutate(y = maxDens + step * row_number())

allPairwiseUCEDist_line <- ggplot(data = uceDist, aes(x = distance)) + 
  geom_density(aes(color = color, fill = color), alpha = 0.25) + 
  geom_vline(data = uceMeans,
             aes(xintercept = meanDist, color = color),
             linetype = "dashed", linewidth = 0.8, show.legend = FALSE) +
  # brackets: horizontal bar + end ticks + stars
  geom_segment(data = sigDF, aes(x = xmin, xend = xmax, y = y, yend = y),
               inherit.aes = FALSE) +
  geom_text(data = sigDF, aes(x = (xmin + xmax) / 2, y = y, label = stars),
            vjust = -0.1, size = 3, inherit.aes = FALSE) +
  scale_color_identity(guide = "legend",
                       breaks = legendKey$color,
                       labels = legendKey$cellType,
                       name = "Placental Cell Type") + 
  scale_fill_identity(guide = "legend",
                      breaks = legendKey$color,
                      labels = legendKey$cellType,
                      name = "Placental Cell Type") +
  theme_minimal() + 
  labs(y = "Density", x = "UCE Embedding Distance", title = "All Pairwise Embedding Distances") + 
  theme(text = element_text(family = "Helvetica"), 
        axis.title.x = element_text(face = "bold", size = 12),   
        axis.title.y = element_text(face = "bold", size = 12), 
        legend.title = element_text(face = "bold", size = 10),
        legend.text = element_text(face = "bold"),
        axis.text.y = element_text(face = "bold"), 
        axis.text.x = element_text(face = "bold"), 
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5)) +
  scale_x_continuous(limits = c(0, 1.7), breaks = seq(0, 1.7, 0.5)) 

allPairwiseUCEDist_line
setwd("/hpc/group/vertgenlab/hailey/vertCons/code/vertCons_revision/figures/fig4")
ggsave("allPairwiseUCEDist_line.png", allPairwiseUCEDist_line, width = 6, height = 4, bg = "transparent")

## Extravillous trophoblasts ----
evt <- all %>%
  filter(cell_type1 %in% c("evt", "invasive")) %>%
  filter(cell_type2 %in% c("evt", "invasive")) %>%
  filter(species1 != species2)
evtDown <- downsampleUCEDistances(evt, 100)
evtDown$color <- "#DDAA33"
uceDist <- bind_rows(macDown, endoDown)
uceDist <- bind_rows(uceDist, evtDown)

uceMeans <- uceDist %>%
  group_by(color) %>%
  summarise(meanDist = mean(distance, na.rm = TRUE)) 

# Pairwise tests on mean distance between colors
pw <- pairwise.wilcox.test(uceDist$distance, uceDist$color,
                           p.adjust.method = "BH")

sigDF <- as.data.frame(as.table(pw$p.value)) %>%
  filter(!is.na(Freq)) %>%
  transmute(g1 = as.character(Var1), g2 = as.character(Var2), p = Freq) %>%
  mutate(stars = case_when(p < 0.001 ~ "***",
                           p < 0.01  ~ "**",
                           p < 0.05  ~ "*",
                           TRUE      ~ "ns")) %>%
  left_join(uceMeans, by = c("g1" = "color")) %>% rename(x1 = meanDist) %>%
  left_join(uceMeans, by = c("g2" = "color")) %>% rename(x2 = meanDist)

# Place brackets above the tallest density curve
maxDens <- uceDist %>%
  group_by(color) %>%
  summarise(peak = max(density(distance, na.rm = TRUE)$y)) %>%
  pull(peak) %>% max()
step <- 0.08 * maxDens

sigDF <- sigDF %>%
  mutate(xmin = pmin(x1, x2), xmax = pmax(x1, x2)) %>%
  arrange(xmax - xmin) %>%                 # short brackets lowest
  mutate(y = maxDens + step * row_number())

ggplot(data = uceDist, aes(x = distance)) + 
  geom_density(aes(color = color, fill = color), alpha = 0.25) + 
  geom_vline(data = uceMeans,
             aes(xintercept = meanDist, color = color),
             linetype = "dashed", linewidth = 0.8, show.legend = FALSE) +
  # brackets: horizontal bar + end ticks + stars
  geom_segment(data = sigDF, aes(x = xmin, xend = xmax, y = y, yend = y),
               inherit.aes = FALSE) +
  geom_text(data = sigDF, aes(x = (xmin + xmax) / 2, y = y, label = stars),
            vjust = -0.1, size = 5, inherit.aes = FALSE) +
  scale_color_identity(guide = "legend",
                       breaks = legendKey$color,
                       labels = legendKey$cellType,
                       name = "Placental Cell Type") + 
  scale_fill_identity(guide = "legend",
                      breaks = legendKey$color,
                      labels = legendKey$cellType,
                      name = "Placental Cell Type") +
  theme_minimal() + 
  labs(y = "Density", x = "UCE Embedding Distance", title = "All Pairwise Embedding Distances") + 
  theme(axis.title.x = element_text(face = "bold", size = 12),   
        axis.title.y = element_text(face = "bold", size = 12), 
        legend.title = element_text(face = "bold", size = 10),
        legend.text = element_text(face = "bold"),
        axis.text.y = element_text(face = "bold"), 
        axis.text.x = element_text(face = "bold"), 
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5)) 


## Syncytiotrophoblasts ----
stb <- all %>%
  filter(cell_type1 %in% c("stb")) %>%
  filter(cell_type2 %in% c("stb")) %>%
  filter(species1 != species2)
stbDown <- downsampleUCEDistances(stb, 100)
stbDown$color <- "#DDAA33"
uceDist <- bind_rows(macDown, endoDown)
uceDist <- bind_rows(uceDist, stbDown)

uceMeans <- uceDist %>%
  group_by(color) %>%
  summarise(meanDist = mean(distance, na.rm = TRUE)) 

# Pairwise tests on mean distance between colors
pw <- pairwise.wilcox.test(uceDist$distance, uceDist$color,
                           p.adjust.method = "BH")

sigDF <- as.data.frame(as.table(pw$p.value)) %>%
  filter(!is.na(Freq)) %>%
  transmute(g1 = as.character(Var1), g2 = as.character(Var2), p = Freq) %>%
  mutate(stars = case_when(p < 0.001 ~ "***",
                           p < 0.01  ~ "**",
                           p < 0.05  ~ "*",
                           TRUE      ~ "ns")) %>%
  left_join(uceMeans, by = c("g1" = "color")) %>% rename(x1 = meanDist) %>%
  left_join(uceMeans, by = c("g2" = "color")) %>% rename(x2 = meanDist)

# Place brackets above the tallest density curve
maxDens <- uceDist %>%
  group_by(color) %>%
  summarise(peak = max(density(distance, na.rm = TRUE)$y)) %>%
  pull(peak) %>% max()
step <- 0.08 * maxDens

sigDF <- sigDF %>%
  mutate(xmin = pmin(x1, x2), xmax = pmax(x1, x2)) %>%
  arrange(xmax - xmin) %>%                 # short brackets lowest
  mutate(y = maxDens + step * row_number())

ggplot(data = uceDist, aes(x = distance)) + 
  geom_density(aes(color = color, fill = color), alpha = 0.25) + 
  geom_vline(data = uceMeans,
             aes(xintercept = meanDist, color = color),
             linetype = "dashed", linewidth = 0.8, show.legend = FALSE) +
  # brackets: horizontal bar + end ticks + stars
  geom_segment(data = sigDF, aes(x = xmin, xend = xmax, y = y, yend = y),
               inherit.aes = FALSE) +
  geom_text(data = sigDF, aes(x = (xmin + xmax) / 2, y = y, label = stars),
            vjust = -0.1, size = 5, inherit.aes = FALSE) +
  scale_color_identity(guide = "legend",
                       breaks = legendKey$color,
                       labels = legendKey$cellType,
                       name = "Placental Cell Type") + 
  scale_fill_identity(guide = "legend",
                      breaks = legendKey$color,
                      labels = legendKey$cellType,
                      name = "Placental Cell Type") +
  theme_minimal() + 
  labs(y = "Density", x = "UCE Embedding Distance", title = "All Pairwise Embedding Distances") + 
  theme(axis.title.x = element_text(face = "bold", size = 12),   
        axis.title.y = element_text(face = "bold", size = 12), 
        legend.title = element_text(face = "bold", size = 10),
        legend.text = element_text(face = "bold"),
        axis.text.y = element_text(face = "bold"), 
        axis.text.x = element_text(face = "bold"), 
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5)) +
  scale_x_continuous(limits = c(0, 1.7), breaks = seq(0, 1.7, 0.5))
  


## Trophoblasts only, colored by subtype ----
ctb <- all %>%
  filter(cell_type1 %in% c("ctb")) %>%
  filter(cell_type2 %in% c("ctb")) %>%
  filter(species1 != species2)
ctb$color <- "#F8650c"
evt$color <- "#FFB238"
stb$color <- "#FFC917"
ctb$broad_cell_type <- "Cytotrophoblast"
stb$broad_cell_type <- "Syncytiotrophoblast"
evt$broad_cell_type <- "Extravillous Trophoblast"
evtDown <- downsampleUCEDistances(evt, 100)
ctbDown <- downsampleUCEDistances(ctb, 100)
stbDown <- downsampleUCEDistances(stb, 100)
uceDist <- bind_rows(ctbDown, stbDown)
uceDist <- bind_rows(uceDist, evtDown)
uceMeans <- uceDist %>%
  group_by(color) %>%
  summarise(meanDist = mean(distance, na.rm = TRUE)) 
legendKey_troph <- uceDist %>%
  distinct(color, broad_cell_type) %>%
  arrange(broad_cell_type)

# Pairwise tests on mean distance between colors
pw <- pairwise.wilcox.test(uceDist$distance, uceDist$color,
                           p.adjust.method = "BH")

sigDF <- as.data.frame(as.table(pw$p.value)) %>%
  filter(!is.na(Freq)) %>%
  transmute(g1 = as.character(Var1), g2 = as.character(Var2), p = Freq) %>%
  mutate(stars = case_when(p < 0.001 ~ "***",
                           p < 0.01  ~ "**",
                           p < 0.05  ~ "*",
                           TRUE      ~ "ns")) %>%
  left_join(uceMeans, by = c("g1" = "color")) %>% rename(x1 = meanDist) %>%
  left_join(uceMeans, by = c("g2" = "color")) %>% rename(x2 = meanDist)

# Place brackets above the tallest density curve
maxDens <- uceDist %>%
  group_by(color) %>%
  summarise(peak = max(density(distance, na.rm = TRUE)$y)) %>%
  pull(peak) %>% max()
step <- 0.08 * maxDens

sigDF <- sigDF %>%
  mutate(xmin = pmin(x1, x2), xmax = pmax(x1, x2)) %>%
  arrange(xmax - xmin) %>%                 # short brackets lowest
  mutate(y = maxDens + step * row_number())

troph_PairwiseUCEDist <- ggplot(data = uceDist, aes(x = distance)) + 
  geom_density(aes(color = color, fill = color), alpha = 0.25) + 
  geom_vline(data = uceMeans,
             aes(xintercept = meanDist, color = color),
             linetype = "dashed", linewidth = 0.8, show.legend = FALSE) +
  # brackets: horizontal bar + end ticks + stars
  geom_segment(data = sigDF, aes(x = xmin, xend = xmax, y = y, yend = y),
               inherit.aes = FALSE) +
  geom_text(data = sigDF, aes(x = (xmin + xmax) / 2, y = y, label = stars),
            vjust = -0.1, size = 5, inherit.aes = FALSE) +
  scale_color_identity(guide = "legend",
                       breaks = legendKey_troph$color,
                       labels = legendKey_troph$broad_cell_type,
                       name = "Trophoblast Subtype") + 
  scale_fill_identity(guide = "legend",
                      breaks = legendKey_troph$color,
                      labels = legendKey_troph$broad_cell_type,
                      name = "Trophoblast Subtype") +
  theme_minimal() + 
  labs(y = "Density", x = "UCE Embedding Distance", title = "All Pairwise Embedding Distances") + 
  theme(axis.title.x = element_text(face = "bold", size = 12),   
        axis.title.y = element_text(face = "bold", size = 12), 
        legend.title = element_text(face = "bold", size = 10),
        legend.text = element_text(face = "bold"),
        axis.text.y = element_text(face = "bold"), 
        axis.text.x = element_text(face = "bold"), 
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5)) +
  scale_x_continuous(limits = c(0, 1.7), breaks = seq(0, 1.7, 0.5))
setwd("/hpc/group/vertgenlab/hailey/vertCons/code/vertCons_revision/figures/fig4")
ggsave("troph_PairwiseUCEDist_line.png", troph_PairwiseUCEDist, width = 6, height = 4, bg = "transparent")

## 4.1 human-macaque pairwise ----
plotPairwiseUCEDist("human", "macaque", nCellsPerSpecies = 200)
humanMac_UCEDist_400 <- plotPairwiseUCEDist("human", "macaque", nCellsPerSpecies = 400)

## 4.2 human-rat pairwise ----
plotPairwiseUCEDist("human", "rat", nCellsPerSpecies = 200)
humanRat_UCEDist_400 <- plotPairwiseUCEDist("human", "rat", nCellsPerSpecies = 400)

## 4.3 human-mouse pairwise ----
# Can't do with 400 cells per species because don't even ecnough macrophage cells from mouse
plotPairwiseUCEDist("human", "mouse", nCellsPerSpecies = 200)

## 4.4 human-rabbit pairwise ----
plotPairwiseUCEDist("human", "rabbit", nCellsPerSpecies = 200)
humanRabbit_UCEDist_400 <- plotPairwiseUCEDist("human", "rabbit", nCellsPerSpecies = 400)

## 4.4 human-goat pairwise ----
plotPairwiseUCEDist("human", "goat", nCellsPerSpecies = 200)
humanGoat_UCEDist_400 <- plotPairwiseUCEDist("human", "goat", nCellsPerSpecies = 400)

## 4.5 human-pig pairwise ----
plotPairwiseUCEDist("human", "pig", nCellsPerSpecies = 200)
humanPig_UCEDist_400 <- plotPairwiseUCEDist("human", "pig", nCellsPerSpecies = 400)

## 4.4 human-dog pairwise ----
plotPairwiseUCEDist("human", "dog", nCellsPerSpecies = 200)
humanDog_UCEDist_400 <- plotPairwiseUCEDist("human", "dog", nCellsPerSpecies = 400)

## 4.5 human-human pairwise ----
mac <- all %>%
  filter(broad_cell_type == "macrophage")
endo <- all %>% 
  filter(broad_cell_type == "endothelial")
troph <- all %>%
  filter(broad_cell_type == "trophoblast")
plotPairwiseUCEDist("human", "human", MacFilt = mac, EndoFilt = endo, TrophFilt = troph, nCellsPerSpecies = 200)
humanHuman_UCEDist_400 <- plotPairwiseUCEDist("human", "human", MacFilt = mac, EndoFilt = endo, TrophFilt = troph, nCellsPerSpecies = 400)

## 4.6 Save pairwise comparison plots ----
setwd("/hpc/group/vertgenlab/hailey/vertCons/code/vertCons_revision/figures/fig4")
ggsave("humanHuman_UCEDist_400_line.png", humanHuman_UCEDist_400, width = 6, height = 4, bg = "transparent")
ggsave("humanMac_UCEDist_400_line.png", humanMac_UCEDist_400, width = 6, height = 4, bg = "transparent")
ggsave("humanRat_UCEDist_400_line.png", humanRat_UCEDist_400, width = 6, height = 4, bg = "transparent")
ggsave("humanRabbit_UCEDist_400_line.png", humanRabbit_UCEDist_400, width = 6, height = 4, bg = "transparent")
ggsave("humanGoat_UCEDist_400_line.png", humanGoat_UCEDist_400, width = 6, height = 4, bg = "transparent")
ggsave("humanPig_UCEDist_400_line.png", humanPig_UCEDist_400, width = 6, height = 4, bg = "transparent")
ggsave("humanDog_UCEDist_400_line.png", humanDog_UCEDist_400, width = 6, height = 4, bg = "transparent")


## 5.0 Pairwise comparisons with only stbs ----
stb_filt <- all %>%
  filter(cell_type1 %in% c("stb")) %>%
  filter(cell_type2 %in% c("stb")) %>%
  filter(species1 != species2)

## 5.1 human-macaque pairwise ----
plotPairwiseUCEDist("human", "macaque", nCellsPerSpecies = 200, TrophFilt = stb_filt)
plotPairwiseUCEDist("human", "macaque", nCellsPerSpecies = 400, TrophFilt = stb_filt)

## 5.2 human-rat pairwise ----
plotPairwiseUCEDist("human", "rat", nCellsPerSpecies = 200, TrophFilt = stb_filt)
plotPairwiseUCEDist("human", "rat", nCellsPerSpecies = 400, TrophFilt = stb_filt)

## 5.3 human-mouse pairwise ----
# Can't do with 400 cells per species because don't even ecnough macrophage cells from mouse
plotPairwiseUCEDist("human", "mouse", nCellsPerSpecies = 200, TrophFilt = stb_filt)

## 5.4 human-rabbit pairwise ----
plotPairwiseUCEDist("human", "rabbit", nCellsPerSpecies = 200, TrophFilt = stb_filt)
plotPairwiseUCEDist("human", "rabbit", nCellsPerSpecies = 400, TrophFilt = stb_filt)

## 5.4 human-goat pairwise ----
plotPairwiseUCEDist("human", "goat", nCellsPerSpecies = 200, TrophFilt = stb_filt)
plotPairwiseUCEDist("human", "goat", nCellsPerSpecies = 400, TrophFilt = stb_filt)

## 5.4 human-dog pairwise ----
plotPairwiseUCEDist("human", "dog", nCellsPerSpecies = 200, TrophFilt = stb_filt)
plotPairwiseUCEDist("human", "dog", nCellsPerSpecies = 400, TrophFilt = stb_filt)

# 6.0 Dendrogram ----
# Phylogenetic dendrogram: human, macaque, rat, mouse, rabbit, goat, dog
# Divergence times (million years ago) are approximate median estimates from TimeTree (timetree.org).
newick <- "(((Human:29,Macaque:29):61,((Mouse:12,Rat:12):70,Rabbit:82):8):6,((Goat:62,Pig:62):14,Dog:76):20);"
tree <- read.tree(text = newick)

plot_tree <- function() {
  par(mar = c(1, 1, 1, 1))
  # Bare dendrogram: no tip labels, node labels, axis, title or legend
  plot(tree, type = "phylogram", direction = "rightwards",
       show.tip.label = FALSE, edge.width = 2)
}

plot_tree()


# 7.0 Plot turnover magnitude vs embedding distance ----
## 6.1 Compute turnover magnitude score ----
setwd("/hpc/group/vertgenlab/hailey/vertCons/code/vertCons_revision/data/dataToPlot")
gainLoss <- readRDS("gainLoss.rds")
### Within placental mammals for placental cell types
### Compute turnover magnitude score ----
placentaPts <- filter(gainLoss, placenta == TRUE)
placentaPts$turnoverMag_mult <- placentaPts$lossEnrich * placentaPts$gainEnrich
placentaPts$turnoverMag_add <- placentaPts$lossEnrich + placentaPts$gainEnrich
placentaPts$colMYA <- NA
placentaPts$broadCell_MYA <- paste(placentaPts$legendLabel, placentaPts$MYA, sep = "_")
placentaPts <- placentaPts %>% 
  group_by(broadCell_MYA) %>% 
  mutate(avg_turnMag_add = mean(turnoverMag_add, na.rm = TRUE)) %>% 
  ungroup()

placentaPts <- placentaPts %>% 
  group_by(broadCell_MYA) %>% 
  mutate(avg_turnMag_mult = mean(turnoverMag_mult, na.rm = TRUE)) %>% 
  ungroup()

### Subset to include only nodes within placental mammals ----
recentPlacentaPts <- placentaPts %>%
  filter(MYA < 100) %>%
  select(c(legendLabel, avg_turnMag_add, pointColor, colMYA, MYA, avg_turnMag_mult)) %>%
  distinct()

turnoverMeans <- recentPlacentaPts %>%
  group_by(legendLabel) %>%
  summarise(meanTurnover = mean(avg_turnMag_add, na.rm = TRUE))
names(turnoverMeans) <- c("cellType", "meanTurnover")
turnoverMeans <- turnoverMeans %>%
  filter(cellType %in% c("Endothelial Cell", "Macrophage", "Trophoblast"))

## 6.2 Compute UCE distances ----
cellTypeMeans <- uceDist %>%
  group_by(cellType) %>%
  summarise(meanDist = mean(distance, na.rm = TRUE))

## 6.3 Merge ----
turnoverDist <- full_join(cellTypeMeans, turnoverMeans)
turnoverDist$ptColor <- c("#999933", "#88CCEE", "#DDAA33")

### LM ----
model <- lm(meanDist ~ meanTurnover, data = turnoverDist)
adjR2 <- summary(model)$adj.r.squared

## 6.4 Plot ----
legendKey <- turnoverDist %>%
  distinct(ptColor, cellType) %>%
  arrange(cellType)

turnover_Distance_dotplot <- ggplot(data = turnoverDist) + 
  geom_smooth(data = turnoverDist, aes(x = meanTurnover, y = meanDist), method = "lm", color = "azure3", fill = "azure3",se = FALSE) + 
  #annotate("text", x = 3.5, y =0.6,
           #label = sprintf('bold("Adj." ~ R^2 == "%.3f")', adjR2),
           #parse = TRUE) +
  geom_point(aes(x = meanTurnover, y = meanDist, color = ptColor), size = 5) + 
  theme_minimal() + 
  labs(x = "Mean pCRE Turnover within Placental Mammals", 
       y = "Mean UCE Embedding Distance", 
       title = "pCRE Turnover and UCE Distance within Placental Mammals") +
  scale_color_identity(guide = "legend",
                       breaks = legendKey$ptColor,
                       labels = legendKey$cellType,
                       name = "Placental Cell Type") +
  theme(axis.title.x = element_text(face = "bold", size = 12),   
        axis.title.y = element_text(face = "bold", size = 12), 
        legend.title = element_text(face = "bold", size = 10),
        legend.text = element_text(face = "bold"),
        axis.text.y = element_text(face = "bold"), 
        axis.text.x = element_text(face = "bold"), 
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5), 
        text = element_text(family = "Helvetica")) 
turnover_Distance_dotplot
setwd("/hpc/group/vertgenlab/hailey/vertCons/code/vertCons_revision/figures/fig4")
ggsave("turnover_distance_dotplot.png", turnover_Distance_dotplot, width = 8, height = 4, bg = "transparent")

## 6.5 Discretized ----
turnoverDist$turnoverMagnitude <- c("Low Turnover", "Moderate Turnover", "High Turnover")
turnoverDist$turnoverMagnitude <- factor(turnoverDist$turnoverMagnitude, levels = c("Low Turnover", "Moderate Turnover", "High Turnover"))
turnover_distance_barPlot <- ggplot(data = turnoverDist) + 
  geom_col(data = turnoverDist, aes(x = turnoverMagnitude, y = meanDist, fill = ptColor)) + 
  theme_minimal() + 
  labs(x = "Turnover Magnitude within Placental Mammals", 
       y = "Mean UCE Embedding Distance") +
  scale_fill_identity(guide = "legend",
                      breaks = legendKey$ptColor,
                      labels = legendKey$cellType,
                      name = "Placental Cell Type") + 
  theme(axis.title.x = element_text(face = "bold", size = 12),   
        axis.title.y = element_text(face = "bold", size = 12), 
        legend.title = element_text(face = "bold", size = 10),
        legend.text = element_text(face = "bold"),
        axis.text.y = element_text(face = "bold"), 
        axis.text.x = element_text(face = "bold"), 
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5), 
        text = element_text(family = "Helvetica")) 
ggsave("turnover_distance_barplot.png", turnover_distance_barPlot, width = 8, height = 4, bg = "transparent")
