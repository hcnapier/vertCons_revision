# 1.0 All Nodes----
## FACET WRAP ----
### Neurons ----
neuron_binom_loss$MYA <- MYA_losses
labels = c("excitatoryneuron" = "Excitatory Neuron", 
           "inhibitoryneuron" = "Inhibitory Neuron")
ggplot(neuron_binom_loss, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI), fill = "darkgray", alpha = 0.8) +
  geom_line(linewidth = 1) + 
  theme_minimal() + 
  scale_x_reverse() +
  geom_point(aes(shape = sig), size = 3) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_color_discrete(labels = labels) +
  labs(title = "Loss, Binomial Enrichment, Neurons",
       x = "Million Years Ago (MYA)", 
       y = "Enrichment", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12)) +
  facet_wrap(~cellType, 
             ncol = 1, 
             labeller = as_labeller(labels)) 

### Cardiomyocytes ----
cardio_binom_loss$MYA <- MYA_losses
labels = c("cardiomyocyte_adult" = "Cardiomyocyte, Adult", 
           "cardiomyocyte_developing" = "Cardiomyocyte, Developing")
ggplot(cardio_binom_loss, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI), fill = "darkgray", alpha = 0.8) +
  geom_line(linewidth = 1) + 
  theme_minimal() + 
  scale_x_reverse() +
  geom_point(aes(shape = sig), size = 3) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_color_discrete(labels = labels) +
  labs(title = "Loss, Binomial Enrichment, Cardiomyocytes",
       x = "Million Years Ago (MYA)", 
       y = "Enrichment", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12)) + 
  facet_wrap(~cellType, 
             ncol = 1, 
             labeller = as_labeller(labels)) 

### All Muscle ----
muscle_binom_loss$MYA <- MYA_losses
labels = c("cardiomyocyte_adult" = "Cardiomyocyte, Adult", 
           "cardiomyocyte_developing" = "Cardiomyocyte, Developing", 
           "skeletalmyocyte_adult" = "Skeletal Myocyte, Adult", 
           "skeletalmyocyte_developing" = "Skeletal Myocyte, Developing", 
           "smoothmuscle_adult" = "Smooth Muscle, Adult")
ggplot(muscle_binom_loss, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI), fill = "darkgray", alpha = 0.8) +
  geom_line(linewidth = 1) + 
  theme_minimal() + 
  scale_x_reverse() +
  geom_point(aes(shape = sig), size = 3) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_color_discrete(labels = labels) +
  labs(title = "Loss, Binomial Enrichment, Muscle",
       x = "Million Years Ago (MYA)", 
       y = "Enrichment", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12)) + 
  facet_wrap(~cellType, 
             ncol = 2, 
             labeller = as_labeller(labels)) 

### All Innate Immune ----
innateImmune_binom_loss$MYA <- MYA_losses
labels = c("macrophage_adult" = "Macrophage, Adult", 
           "macrophage_developing" = "Macrophage, Developing", 
           "mast_adult" = "Mast Cell, Adult", 
           "microglia_adult" = "Microglia, Adult", 
           "naturalkillert_adult" = "Natural Killer T Cell, Adult")
ggplot(innateImmune_binom_loss, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI), fill = "darkgray", alpha = 0.8) +
  geom_line(linewidth = 1) + 
  theme_minimal() + 
  scale_x_reverse() +
  geom_point(aes(shape = sig), size = 3) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_color_discrete(labels = labels) +
  labs(title = "Loss, Binomial Enrichment, Innate Immune Cells",
       x = "Million Years Ago (MYA)", 
       y = "Enrichment", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12)) + 
  facet_wrap(~cellType, 
             ncol = 2, 
             labeller = as_labeller(labels)) 

### Placenta ----
placenta_binom_loss$MYA <- MYA_losses
labels = c("placentalNeuron" = "Placental Neuron", 
           "fibroPlacental" = "Placental Fibroblast", 
           "macrophagePlacental" = "Placental Macrophage", 
           "extravillousTrophoblast" = "Extravillous Trophoblast", 
           "syncitiotrophoblastCytotrophoblast" = "Syncitiotrophoblast and Cytotrophoblast", 
           "endothelialPlacental" = "Placental Endothelial")
ggplot(placenta_binom_loss, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_vline(xintercept = 100, linetype = "dotted") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI), fill = "darkgray", alpha = 0.8) +
  geom_line(linewidth = 1) + 
  theme_minimal() + 
  scale_x_reverse() +
  geom_point(aes(shape = sig), size = 3) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_color_discrete(labels = labels) +
  labs(title = "Loss, Binomial Enrichment, Placenta",
       x = "Million Years Ago (MYA)", 
       y = "Enrichment", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12)) + 
  facet_wrap(~cellType, 
             ncol = 2, 
             labeller = as_labeller(labels)) 



## NO FACET ----
### Neurons ----
neuron_binom_loss$MYA <- MYA_losses
labels = c("excitatoryneuron" = "Excitatory Neuron", 
           "inhibitoryneuron" = "Inhibitory Neuron")
ggplot(neuron_binom_loss, aes(x = MYA, y = enrich, color = cellType)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI, fill = cellType), alpha = 0.25, linetype = 0) +
  geom_line(linewidth = 1) + 
  theme_minimal() + 
  scale_x_reverse() +
  scale_color_discrete(labels = labels) +
  geom_point(aes(shape = sig), size = 3) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_color_discrete(labels = labels) +
  labs(title = "Loss, Binomial Enrichment, Neurons",
       x = "Million Years Ago (MYA)", 
       y = "Enrichment", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))

### Muscle ----
labels = c("cardiomyocyte_adult" = "Cardiomyocyte, Adult", 
           "cardiomyocyte_developing" = "Cardiomyocyte, Developing", 
           "skeletalmyocyte_adult" = "Skeletal Myocyte, Adult", 
           "skeletalmyocyte_developing" = "Skeletal Myocyte, Developing", 
           "smoothmuscle_adult" = "Smooth Muscle, Adult")
ggplot(muscle_binom_loss, aes(x = MYA, y = enrich, color = cellType)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI, fill = cellType), alpha = 0.25, linetype = 0) +
  geom_line(linewidth = 1) + 
  theme_minimal() + 
  scale_x_reverse() +
  scale_color_discrete(labels = labels) +
  geom_point(aes(shape = sig), size = 3) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_color_discrete(labels = labels) +
  labs(title = "Loss, Binomial Enrichment, Muscle",
       x = "Million Years Ago (MYA)", 
       y = "Enrichment", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))

### Innate immune ----
labels = c("macrophage_adult" = "Macrophage, Adult", 
           "macrophage_developing" = "Macrophage, Developing", 
           "mast_adult" = "Mast Cell, Adult", 
           "microglia_adult" = "Microglia, Adult", 
           "naturalkillert_adult" = "Natural Killer T Cell, Adult")
ggplot(innateImmune_binom_loss, aes(x = MYA, y = enrich, color = cellType)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI, fill = cellType), alpha = 0.25, linetype = 0) +
  geom_line(linewidth = 1) + 
  theme_minimal() + 
  scale_x_reverse() +
  scale_color_discrete(labels = labels) +
  geom_point(aes(shape = sig), size = 3) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_color_discrete(labels = labels) +
  labs(title = "Loss, Binomial Enrichment, Innate Immune Cells",
       x = "Million Years Ago (MYA)", 
       y = "Enrichment", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))




# Innate immune plot for supplement ----
innateImmune_binom_loss_combNodes$MYA <- c(20,  30,  45,  75,  85,  87,  95, 100, 160, 180, 320, 350, 415, 430)
innateImmune_binom_loss_combNodes$col <- NA
for(currNode in innateImmune_binom_loss_combNodes$Node){
  if(currNode == "H_3"){
    innateImmune_binom_loss_combNodes$col[which(innateImmune_binom_loss_combNodes$Node == currNode)] <- zissou_15[15]
  }else{
    innateImmune_binom_loss_combNodes$col[which(innateImmune_binom_loss_combNodes$Node == currNode)] <- zissou_15[18-as.numeric(currNode)]
  }
}
immuneSubset <- innateImmune_binom_loss_combNodes %>%
  filter(cellType %in% c("macrophage", "mast", "naturalkillert")) %>% 
  arrange(cellType, desc(MYA))
labels = c("macrophage" = "Macrophage, Adult", 
           "mast" = "Mast Cell, Adult", 
           "naturalkillert" = "Natural Killer T Cell, Adult")
legend_df <- immuneSubset %>%
  distinct(MYA, col) %>%
  arrange(desc(MYA))
innateImmune_subtype_lossPlot <- ggplot(immuneSubset, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI, fill = "95% CI"), alpha = 0.8) +
  scale_x_reverse() +
  theme_light() +
  geom_path(aes(group = cellType, color = col), linewidth = 2) + 
  geom_point(aes(shape = sig, color = col), size = 3, stroke = 2) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_fill_manual(name = NULL, values = c("95% CI" = "gray70")) +
  scale_y_continuous(breaks = seq(0.75, 1.25, by=0.25), limits=c(0.60, 1.40)) + 
  scale_color_discrete(labels = labels) +
  scale_color_identity(guide = "legend",
                       name = "MYA",
                       breaks = legend_df$col,
                       labels = legend_df$MYA) +
  labs(title = "Regulatory Losses, Innate Immune Cells", 
       x = "Million Years Ago (MYA)", 
       y = "pCRE Loss Score", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16), 
        axis.text.y = element_text(size = 15, face = "bold"), 
        axis.text.x = element_text(size = 15, face = "bold"), 
        axis.title.x = element_text(size = 15, face = "bold"), 
        axis.title.y = element_text(size = 15, face = "bold"),
        strip.text = element_text(face = "bold", color = "black", size = 15, hjust = 0.5),
        #strip.background = element_rect(fill = "gray70", color = "white", linewidth = 1),
        legend.position = "none")+ 
  facet_wrap(~cellType, 
             ncol = 1, 
             labeller = as_labeller(labels)) 
innateImmune_subtype_lossPlot

save_fig3_panels <- function(p, file, panel_w = 5, panel_h = 1.25) {
  g <- set_panel_size(p, width = unit(panel_w, "in"), height = unit(panel_h, "in"))
  w <- convertWidth(sum(g$widths), "in", valueOnly = TRUE)
  h <- convertHeight(sum(g$heights), "in", valueOnly = TRUE)
  ggsave(file, g, width = w, height = h, bg = "transparent")
}
setwd("/Users/haileynapier/Work/VertGenLab/Projects/vertCons/figures/lossLinePlots")
save_fig3_panels(innateImmune_subtype_lossPlot, "innateImmune_subtype_lossPlot.png")


# Muscle plot for supplement ----
muscle_binom_loss_combNodes$MYA <- c(20,  30,  45,  75,  85,  87,  95, 100, 160, 180, 320, 350, 415, 430)
muscle_binom_loss_combNodes$col <- NA
for(currNode in muscle_binom_loss_combNodes$Node){
  if(currNode == "H_3"){
    muscle_binom_loss_combNodes$col[which(muscle_binom_loss_combNodes$Node == currNode)] <- zissou_15[15]
  }else{
    muscle_binom_loss_combNodes$col[which(muscle_binom_loss_combNodes$Node == currNode)] <- zissou_15[18-as.numeric(currNode)]
  }
}
muscleSubset <- muscle_binom_loss_combNodes %>%
  filter(cellType %in% c("cardiomyocyte_adult", "cardiomyocyte_developing", 
                         "skeletalmyocyte_adult", "skeletalmyocyte_developing", 
                         "smoothmuscle_adult")) %>% 
  arrange(cellType, desc(MYA))
labels = c("cardiomyocyte_adult" = "Cardiomyocyte, Adult", 
           "cardiomyocyte_developing" = "Cardiomyocyte, Developing", 
           "skeletalmyocyte_adult" = "Skeletal Myocyte, Adult", 
           "skeletalmyocyte_developing" = "Skeletal Myocyte, Developing", 
           "smoothmuscle_adult" = "Smooth Muscle, Adult")
legend_df <- muscleSubset %>%
  distinct(MYA, col) %>%
  arrange(desc(MYA))
muscle_subtype_lossPlot <- ggplot(muscleSubset, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI, fill = "95% CI"), alpha = 0.8) +
  scale_x_reverse() +
  theme_light() +
  geom_path(aes(group = cellType, color = col), linewidth = 2) + 
  geom_point(aes(shape = sig, color = col), size = 3, stroke = 2) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_fill_manual(name = NULL, values = c("95% CI" = "gray70")) +
  scale_y_continuous(breaks = seq(0.75, 1.25, by=0.25), limits=c(0.75, 1.25)) + 
  scale_color_discrete(labels = labels) +
  scale_color_identity(guide = "legend",
                       name = "MYA",
                       breaks = legend_df$col,
                       labels = legend_df$MYA) +
  labs(title = "Regulatory Losses, Muscle", 
       x = "Million Years Ago (MYA)", 
       y = "pCRE Loss Score", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16), 
        axis.text.y = element_text(size = 15, face = "bold"), 
        axis.text.x = element_text(size = 15, face = "bold"), 
        axis.title.x = element_text(size = 15, face = "bold"), 
        axis.title.y = element_text(size = 15, face = "bold"),
        strip.text = element_text(face = "bold", color = "black", size = 15, hjust = 0.5),
        #strip.background = element_rect(fill = "gray70", color = "white", linewidth = 1),
        legend.position = "none")+ 
  facet_wrap(~cellType, 
             ncol = 1, 
             labeller = as_labeller(labels)) 
muscle_subtype_lossPlot
setwd("/Users/haileynapier/Work/VertGenLab/Projects/vertCons/figures/lossLinePlots")
save_fig3_panels(muscle_subtype_lossPlot, "muscle_subtype_lossPlot.png")


# Neuron plot for supplement ----
neuron_binom_loss_combNodes$MYA <- c(20,  30,  45,  75,  85,  87,  95, 100, 160, 180, 320, 350, 415, 430)
neuron_binom_loss_combNodes$col <- NA
for(currNode in neuron_binom_loss_combNodes$Node){
  if(currNode == "H_3"){
    neuron_binom_loss_combNodes$col[which(neuron_binom_loss_combNodes$Node == currNode)] <- zissou_15[15]
  }else{
    neuron_binom_loss_combNodes$col[which(neuron_binom_loss_combNodes$Node == currNode)] <- zissou_15[18-as.numeric(currNode)]
  }
}
neuronSubset <- neuron_binom_loss_combNodes %>%
  filter(cellType %in% c("excitatoryneuron", "inhibitoryneuron")) %>% 
  arrange(cellType, desc(MYA))
labels = c("excitatoryneuron" = "Excitatory (Glutamatergic)", 
           "inhibitoryneuron" = "Inhibitory (GABAergic)")
legend_df <- neuronSubset %>%
  distinct(MYA, col) %>%
  arrange(desc(MYA))
neuron_subtype_lossPlot <- ggplot(neuronSubset, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI, fill = "95% CI"), alpha = 0.8) +
  scale_x_reverse() +
  theme_light() +
  geom_path(aes(group = cellType, color = col), linewidth = 2) + 
  geom_point(aes(shape = sig, color = col), size = 3, stroke = 2) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_fill_manual(name = NULL, values = c("95% CI" = "gray70")) +
  scale_y_continuous(breaks = seq(0.5, 1.5, by=0.5), limits=c(0.5, 1.5)) + 
  scale_color_discrete(labels = labels) +
  scale_color_identity(guide = "legend",
                       name = "MYA",
                       breaks = legend_df$col,
                       labels = legend_df$MYA) +
  labs(title = "Regulatory Losses, Neurons", 
       x = "Million Years Ago (MYA)", 
       y = "pCRE Loss Score", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16), 
        axis.text.y = element_text(size = 15, face = "bold"), 
        axis.text.x = element_text(size = 15, face = "bold"), 
        axis.title.x = element_text(size = 15, face = "bold"), 
        axis.title.y = element_text(size = 15, face = "bold"),
        strip.text = element_text(face = "bold", color = "black", size = 15, hjust = 0.5),
        #strip.background = element_rect(fill = "gray70", color = "white", linewidth = 1),
        legend.position = "none")+ 
  facet_wrap(~cellType, 
             ncol = 1, 
             labeller = as_labeller(labels)) 
neuron_subtype_lossPlot
setwd("/Users/haileynapier/Work/VertGenLab/Projects/vertCons/figures/lossLinePlots")
save_fig3_panels(neuron_subtype_lossPlot, "neuron_subtype_lossPlot.png")
