# 0.0 Setup ----
## 0.1 Load packages ----
require(ggplot2)
require(wesanderson)
require(egg)
require(grid)
require(ggh4x)


## 0.2 Load data ----
setwd("~/Work/VertGenLab/Projects/vertCons/code/vertCons_revision/scripts/RScripts/rData")
neuron_binom_combNodes <- readRDS("neuron_binom_combNodes.rds")
muscle_binom_combNodes <- readRDS("muscle_binom_combNodes.rds")
innateImmune_binom_combNodes <- readRDS("innateImmune_binom_combNodes.rds")

# 1.0 Generate a 15-color continuous Zissou1 palette ----
zissou_15 <- wes_palette("Zissou1", 15, type = "continuous")
# View the hex codes
zissou_15 %>% as.character()
# Plot a quick color swatch to see them
image(1:15, 1, as.matrix(1:15), col = zissou_15, xlab = "Zissou 15-color", ylab = "", yaxt = "n")

# 2.0 Plots for Fig 2 ----
setwd("/Users/haileynapier/Work/VertGenLab/Projects/vertCons/figures/enrichmentLinePlots")
## 2.A Muscle ----
muscle_binom_combNodes$col <- NA
for(currNode in muscle_binom_combNodes$Node){
  if(currNode == "H_3"){
    muscle_binom_combNodes$col[which(muscle_binom_combNodes$Node == currNode)] <- zissou_15[15]
  }else{
    muscle_binom_combNodes$col[which(muscle_binom_combNodes$Node == currNode)] <- zissou_15[18-as.numeric(currNode)]
  }
}
muscleSubset <- muscle_binom_combNodes %>%
  filter(cellType %in% c("cardiomyocyte_adult", "smoothmuscle_adult")) %>% 
  arrange(cellType, desc(MYA))
labels = c("cardiomyocyte_adult" = "Cardiomyocyte, Adult", 
           "smoothmuscle_adult" = "Smooth Muscle, Adult")
legend_df <- muscleSubset %>%
  distinct(MYA, col) %>%
  arrange(desc(MYA))
muscle_subtype_enrichPlot <- ggplot(muscleSubset, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI, fill = "95% CI"), alpha = 0.8) +
  scale_x_reverse() +
  theme_light() +
  geom_path(aes(group = cellType, color = col), linewidth = 2) + 
  geom_point(aes(shape = sig, color = col), size = 3, stroke = 2) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_fill_manual(name = NULL, values = c("95% CI" = "gray70")) +
  scale_color_discrete(labels = labels) +
  scale_color_identity(guide = "legend",
                       name = "MYA",
                       breaks = legend_df$col,
                       labels = legend_df$MYA) +
  labs(title = "Regulatory Gains, Muscle", 
       x = "Million Years Ago (MYA)", 
       y = "pCRE Gain Score", 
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
             labeller = as_labeller(labels), 
             scales = "free_y") + 
  facetted_pos_scales(
    y = list(
      scale_y_continuous(limits = c(0, 2), breaks = c(0, 1, 2)),
      scale_y_continuous(limits = c(0.5, 1.5), breaks = c(0.5, 1, 1.5))
    )
  )
muscle_subtype_enrichPlot

### Separate plots for smooth muscle and cardiomyocytes ----
# --- plotting function for a single cell type ---
make_muscle_plot <- function(data, cell_type, plot_title, y_limits, y_breaks) {
  
  plot_df <- data %>%
    filter(cellType == cell_type) %>%
    arrange(desc(MYA))
  
  legend_df <- plot_df %>%
    distinct(MYA, col) %>%
    arrange(desc(MYA))
  
  ggplot(plot_df, aes(x = MYA, y = enrich)) + 
    geom_hline(yintercept = 1, linetype = "longdash") + 
    geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI, fill = "95% CI"), alpha = 0.8) +
    geom_path(aes(color = col, group = 1), linewidth = 2) + 
    geom_point(aes(shape = sig, color = col), size = 3, stroke = 2) +
    scale_x_reverse() +
    scale_y_continuous(limits = y_limits, breaks = y_breaks) +
    scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                       labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
    scale_fill_manual(name = NULL, values = c("95% CI" = "gray70")) +
    scale_color_identity(guide = "legend",
                         name = "MYA",
                         breaks = legend_df$col,
                         labels = legend_df$MYA) +
    labs(title = plot_title, 
         x = "Million Years Ago (MYA)", 
         y = "pCRE Gain Score", 
         shape = paste0("p < ", 0.05)) + 
    theme_light() +
    theme(plot.title   = element_text(hjust = 0.5, face = "bold", size = 16), 
          axis.text.y  = element_text(size = 15, face = "bold"), 
          axis.text.x  = element_text(size = 15, face = "bold"),
          axis.title.x = element_text(size = 15, face = "bold"), 
          axis.title.y = element_text(size = 15, face = "bold"),
          legend.position = "none")
}

# --- cardiomyocyte plot ---
cardiomyocyte_enrichPlot <- make_muscle_plot(
  data       = muscle_binom_combNodes,
  cell_type  = "cardiomyocyte_adult",
  plot_title = "Regulatory Gains, Cardiomyocyte (Adult)",
  y_limits   = c(0, 2),
  y_breaks   = c(0, 1, 2)
)

# --- smooth muscle plot ---
smoothmuscle_enrichPlot <- make_muscle_plot(
  data       = muscle_binom_combNodes,
  cell_type  = "smoothmuscle_adult",
  plot_title = "Regulatory Gains, Smooth Muscle (Adult)",
  y_limits   = c(0.5, 1.5),
  y_breaks   = c(0.5, 1, 1.5)
)

cardiomyocyte_enrichPlot
smoothmuscle_enrichPlot

### 2.A.X Sup figure ----
labels = c("cardiomyocyte_adult" = "Cardiomyocyte, Adult", 
           "cardiomyocyte_developing" = "Cardiomyocyte, Developing", 
           "skeletalmyocyte_adult" = "Skeletal Myocyte, Adult", 
           "skeletalmyocyte_developing" = "Skeletal Myocyte, Developing", 
           "smoothmuscle_adult" = "Smooth Muscle, Adult")
muscle_suppPlot <- ggplot(muscle_binom_combNodes, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI), fill = "gray", alpha = 0.5) +
  geom_line(linewidth = 1, color = "black") + 
  scale_x_reverse() +
  theme_bw() + 
  geom_point(aes(shape = sig), size = 3) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_y_continuous(breaks = seq(0, 2.25, by=0.5), limits=c(0,2.25)) + 
  scale_color_discrete(labels = labels) +
  labs(title = "Regulatory Gains, Muscle", 
       x = "Million Years Ago (MYA)", 
       y = "pCRE Gain Score", 
       shape = paste0("p < ", 0.05)) + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12), 
        legend.position = "bottom", 
        axis.text.y = element_text(size = 15, face = "bold"), 
        axis.text.x = element_text(size = 15, face = "bold")) + 
  facet_wrap(~cellType, 
             ncol = 2, 
             labeller = as_labeller(labels)) 
muscle_suppPlot
setwd("/Users/haileynapier/Work/VertGenLab/Projects/vertCons/figures/enrichmentLinePlots")
ggsave("muscle_suppPlot.png", plot = muscle_suppPlot, bg = "transparent", width = 9, height = 5)

## 2.B Neurons ----
neuron_binom_combNodes$col <- NA
for(currNode in neuron_binom_combNodes$Node){
  if(currNode == "H_3"){
    neuron_binom_combNodes$col[which(neuron_binom_combNodes$Node == currNode)] <- zissou_15[15]
  }else{
    neuron_binom_combNodes$col[which(neuron_binom_combNodes$Node == currNode)] <- zissou_15[18-as.numeric(currNode)]
  }
}
neuron_binom_combNodes <- neuron_binom_combNodes %>%
  arrange(cellType, desc(MYA))
labels = c("excitatoryneuron" = "Excitatory (Glutamatergic)", 
           "inhibitoryneuron" = "Inhibitory (GABAergic)")
legend_df <- neuron_binom_combNodes %>%
  distinct(MYA, col) %>%
  arrange(desc(MYA))
neuron_subtype_enrichPlot <- ggplot(neuron_binom_combNodes, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI, fill = "95% CI"), alpha = 0.8) +
  scale_x_reverse() +
  theme_light() +
  geom_path(aes(group = cellType, color = col), linewidth = 2) + 
  geom_point(aes(shape = sig, color = col), size = 3, stroke = 2) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_fill_manual(name = NULL, values = c("95% CI" = "gray70")) +
  scale_y_continuous(breaks = seq(0.50, 1.5, by=0.5), limits=c(0.46,1.5)) + 
  scale_color_discrete(labels = labels) +
  scale_color_identity(guide = "legend",
                       name = "MYA",
                       breaks = legend_df$col,
                       labels = legend_df$MYA) +
  labs(title = "Regulatory Gains, Neurons", 
       x = "Million Years Ago (MYA)", 
       y = "pCRE Gain Score", 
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
neuron_subtype_enrichPlot

## 2.C Innate Immune ----
innateImmune_binom_combNodes$col <- NA
for(currNode in innateImmune_binom_combNodes$Node){
  if(currNode == "H_3"){
    innateImmune_binom_combNodes$col[which(innateImmune_binom_combNodes$Node == currNode)] <- zissou_15[15]
  }else{
    innateImmune_binom_combNodes$col[which(innateImmune_binom_combNodes$Node == currNode)] <- zissou_15[18-as.numeric(currNode)]
  }
}
immuneSubset <- innateImmune_binom_combNodes %>%
  filter(cellType %in% c("macrophage_adult", "mast_adult", "naturalkillert_adult")) %>% 
  arrange(cellType, desc(MYA))
labels = c("macrophage_adult" = "Macrophage, Adult", 
           "mast_adult" = "Mast Cell, Adult", 
           "naturalkillert_adult" = "Natural Killer T Cell, Adult")
legend_df <- immuneSubset %>%
  distinct(MYA, col) %>%
  arrange(desc(MYA))
innateImmune_subtype_enrichPlot <- ggplot(immuneSubset, aes(x = MYA, y = enrich)) + 
  geom_hline(yintercept = 1, linetype = "longdash") + 
  geom_ribbon(aes(ymin = enrLowerCI, ymax = enrUpperCI, fill = "95% CI"), alpha = 0.8) +
  scale_x_reverse() +
  theme_light() +
  geom_path(aes(group = cellType, color = col), linewidth = 2) + 
  geom_point(aes(shape = sig, color = col), size = 3, stroke = 2) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Significant", "FALSE" = "Not significant")) +
  scale_fill_manual(name = NULL, values = c("95% CI" = "gray70")) +
  scale_y_continuous(breaks = seq(0.5, 1.5, by=0.5), limits=c(0.285,1.715)) + 
  scale_color_discrete(labels = labels) +
  scale_color_identity(guide = "legend",
                       name = "MYA",
                       breaks = legend_df$col,
                       labels = legend_df$MYA) +
  labs(title = "Regulatory Gains, Innate Immune Cells", 
       x = "Million Years Ago (MYA)", 
       y = "pCRE Gain Score", 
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
innateImmune_subtype_enrichPlot

# 3.0 Save panels for fig 2 ----
save_fig2_panels <- function(p, file, panel_w = 5, panel_h = 1.25) {
  # Count panel rows/columns (1 x 1 for an un-facetted plot)
  g      <- ggplotGrob(p)
  panels <- g$layout[grepl("^panel", g$layout$name), ]
  n_cols <- length(unique(panels$l))
  n_rows <- length(unique(panels$t))
  
  if (utils::packageVersion("ggplot2") >= "4.0.0") {
    # Let ggplot2 size the panels itself
    p <- p + theme(panel.widths  = rep(unit(panel_w, "in"), n_cols),
                   panel.heights = rep(unit(panel_h, "in"), n_rows))
    g <- ggplotGrob(p)
  } else {
    # Older ggplot2: edit the gtable directly
    g$widths[unique(panels$l)]  <- rep(unit(panel_w, "in"), n_cols)
    g$heights[unique(panels$t)] <- rep(unit(panel_h, "in"), n_rows)
  }
  
  w <- convertWidth(sum(g$widths),   "in", valueOnly = TRUE)
  h <- convertHeight(sum(g$heights), "in", valueOnly = TRUE)
  
  ggsave(file, plot = g, width = w, height = h, units = "in", bg = "transparent")
  invisible(g)
}
setwd("/Users/haileynapier/Work/VertGenLab/Projects/vertCons/figures/enrichmentLinePlots")
save_fig2_panels(innateImmune_subtype_enrichPlot, "innateImmune_subtype_enrichPlot.png")
save_fig2_panels(neuron_subtype_enrichPlot, "neuron_subtype_enrichPlot.png")
save_fig2_panels(muscle_subtype_enrichPlot, "muscle_subtype_enrichPlot.png")
save_fig2_panels(smoothmuscle_enrichPlot, "smoothMuscle_enrichPlot.png")
save_fig2_panels(cardiomyocyte_enrichPlot, "cardiomyocyte_enrichPlot.png")
