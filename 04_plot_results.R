# Project: NOTACS missing DAH90 project 
# Script Purpose: this R script creates plots from results of simulation study 
# Author: Mia Tackney 
# Date: 2026-03-16
# GitHub: https://github.com/mst1g15/Missing_DAH

library(knitr)
library(kableExtra)
library(scales)

source("00_init.R")

#combine results from all all settings------------------------------------------
all_results <- c()
for (i in 1:16){
    result_i <- readRDS(paste0("Results/results_equal_gp_new/result", i, ".RDS"))
  
    print(max(result_i$sim))
    all_results <- rbind(all_results, result_i)
}

saveRDS(all_results, "Results/results_12Feb2025.RDS")
#-------------------------------------------------------------------------------
all_results <- readRDS("Results/results_12Feb2025.RDS")

#check if all simulation runs produced results 
View(all_results %>% group_by(miss, method, scenario) %>% count())
#all results complete 


nsim=10000
#get means, sds, type i error
results_aggregate <- all_results %>% group_by(miss, method, scenario) %>%
  summarise(mean_pval = mean(p), sd_pval=sd(p), mean_typei = mean(p<0.05), 
            mean_statistic=mean(theta), sd_statistic=sd(theta),
            mean_mediandiff=mean(median_diff), sd_mediandiff=sd(median_diff))

#edit names
results_aggregate$sd_typei <- sqrt(results_aggregate$mean_typei*(1-results_aggregate$mean_typei))
results_aggregate$method[results_aggregate$method=="MI_partial"] <- "MI component (binomial)"
results_aggregate$method[results_aggregate$method=="cc"] <- "Complete Cases"
results_aggregate$method[results_aggregate$method=="cc_derived"] <- "Complete Cases (derived)"
results_aggregate$method[results_aggregate$method=="MI_norm_composite"] <- "MI composite (norm)"
results_aggregate$method[results_aggregate$method=="MI_PMM_composite_5"] <- "MI composite (PMM 5 donors)"
results_aggregate$method[results_aggregate$method=="MI_PMM_composite_10"] <- "MI composite (PMM 10 donors)"
results_aggregate$method[results_aggregate$method=="MI_norm_component"] <- "MI component (norm)"
results_aggregate$method[results_aggregate$method=="MI_PMM_component_5"] <- "MI component (PMM 5 donors)"
results_aggregate$method[results_aggregate$method=="MI_PMM_component_10"] <- "MI component (PMM 10 donors)"


results_aggregate$method <- factor(results_aggregate$method, levels=rev(c("Fully observed", "Complete Cases", "Complete Cases (derived)",
     "MI composite (norm)", "MI composite (PMM 5 donors)", "MI composite (PMM 10 donors)", "MI component (norm)", 
      "MI component (PMM 5 donors)", "MI component (PMM 10 donors)", "MI component (binomial)")))


results_aggregate_plot <- results_aggregate %>% pivot_longer(
  cols = starts_with(c("mean", "sd")),
  names_to = c(".value", "metric"),
  names_pattern = "(mean|sd)_(.*)"
)


true_vals <- results_aggregate_plot %>% group_by(miss, method, metric) %>%
  dplyr::filter(method == "Fully observed") %>%
  dplyr::mutate(
    xmin = mean - 1.96*sd/sqrt(nsim),
    xmax = mean + 1.96*sd/sqrt(nsim)
  ) %>%
  dplyr::select(scenario, miss, mean, xmin, xmax, metric)



results_aggregate_plot$miss <- factor(results_aggregate_plot$miss, levels=c( "MCAR", "MAR_Age_low", "MAR_Age_mid", "MAR_Age",  "MAR_Age_high",
                                                                   "MAR_Sex", "MAR_Age_Sex", "MNAR_Age"))

#table 1: main results (supp file)-----------------------------------------------------------------
results_aggregate_table <- results_aggregate_plot %>% filter(metric=="typei" & miss %in% c("MCAR",  "MAR_Age",
                                                                                           "MAR_Sex", "MAR_Age_Sex", "MNAR_Age")) %>%
  pivot_wider(
  names_from = scenario,
  values_from = c(mean, sd)
) %>% arrange(miss, desc(method)) %>% select(-metric)

colnames(results_aggregate_table) <- c("Missing Data Mechanism", "Method", "Type I error (mean)", "Type I error (sd)", 
                                       "Power (mean)", "Power (sd)")

results_aggregate_table %>%
  kable(format = "latex", booktabs = TRUE) %>%
  kable_styling(latex_options = "scale_down")

#table 2: additional results for age gradation (supp file)----------------------

results_aggregate_table <- results_aggregate_plot %>% filter(metric=="typei" & miss %in% c("MAR_Age_low", "MAR_Age_mid", "MAR_Age",  "MAR_Age_high")) %>%
  pivot_wider(
    names_from = scenario,
    values_from = c(mean, sd)
  ) %>% arrange(miss, desc(method)) %>% select(-metric)

colnames(results_aggregate_table) <- c("Missing Data Mechanism", "Method", "Type I error (mean)", "Type I error (sd)", 
                                       "Power (mean)", "Power (sd)")

results_aggregate_table %>%
  kable(format = "latex", booktabs = TRUE) %>%
  kable_styling(latex_options = "scale_down")


#plot prop hypothesis rejected (main text result)---------------------------------------

p <- ggplot(results_aggregate_plot%>% filter(metric=="typei" & miss %in% c("MCAR", "MAR_Age", "MAR_Sex", "MAR_Age_Sex", "MNAR_Age")) , aes(y=method, x=mean)) + 
  geom_point() + geom_linerange(aes(xmin=mean-1.96*sd/sqrt(nsim),
                                    xmax=mean+1.96*sd/sqrt(nsim)))+ 
  theme_bw()+facet_grid(miss~scenario, scales="free", space = "free_y", 
                        switch="y")+ 
  geom_rect(data = true_vals %>% filter(metric == "typei" & miss %in% c("MCAR", "MAR_Age", "MAR_Sex", "MAR_Age_Sex", "MNAR_Age")),
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE,
            fill = "blue", alpha = 0.3) +
  coord_cartesian(clip = "off") +
  theme(
    strip.background = element_blank(),
    axis.text.y = element_text(
      hjust = 0,
      margin = margin(l = 0, r = 0)),
    strip.text.y.left = element_blank(), 
    strip.placement = "outside",
    strip.text.x = element_text(
      hjust=0, 
      angle = 0, 
      face = "bold", 
      color = "black"
    ), 
    legend.position = "none",
    panel.spacing.y = unit(1.5, "lines"),
    axis.title.y = element_blank())+
  xlab("Mean Proportion of Rejected Hypotheses") + ylab("") 

p

ggsave(paste0("Results/Plots/Rejected_Null_main.png"), plot = p, width = 7, height = 9, dpi = 900)


#plot prop hypothesis rejected for additional settings (appendix result)---------------------------------------

p <- ggplot(results_aggregate_plot%>% filter(metric=="typei" & miss %in% c("MAR_Age_low", "MAR_Age_mid", "MAR_Age", "MAR_Age_high")) , aes(y=method, x=mean)) + 
  geom_point() + geom_linerange(aes(xmin=mean-1.96*sd/sqrt(nsim),
                                    xmax=mean+1.96*sd/sqrt(nsim)))+ 
  theme_bw()+facet_grid(miss~scenario, scales="free", space = "free_y", 
                        switch="y")+ 
  geom_rect(data = true_vals %>% filter(metric == "typei" & miss %in% c("MAR_Age_low", "MAR_Age_mid", "MAR_Age", "MAR_Age_high")),
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE,
            fill = "blue", alpha = 0.3) +
  coord_cartesian(clip = "off") +
  theme(
    strip.background = element_blank(),
    axis.text.y = element_text(
      hjust = 0,
      margin = margin(l = 0, r = 0)),
    strip.text.y.left = element_blank(), 
    plot.margin = margin(t = 5, r = 5, b = 5, l = 40),
    strip.placement = "outside",
    strip.text.x = element_text(
      hjust=0, 
      angle = 0, 
      face = "bold", 
      color = "black"
    ), 
    legend.position = "none",
    panel.spacing.y = unit(2, "lines"),

    axis.title.y = element_blank())+
  xlab("Mean Proportion of Rejected Hypotheses") + ylab("") 

p


ggsave(paste0("Results/Plots/Rejected_Null_AGE.png"), plot = p, width = 9, height = 7, dpi = 900)



#results for estimands (appendix result)--------------------------------------------

p <- ggplot(results_aggregate_plot %>% filter(metric == "statistic" & miss %in% c("MCAR", "MAR_Age", "MAR_Sex", "MAR_Age_Sex", "MNAR_Age")),
            aes(y=method, x=mean)) + 
  geom_point() + geom_linerange(aes(xmin=mean-1.96*sd/sqrt(nsim),
                                    xmax=mean+1.96*sd/sqrt(nsim)))+ 
  theme_bw()+facet_grid(miss~scenario, scales="free",  space="free_y")+ 
  geom_rect(data = true_vals %>% filter(metric=="statistic" & miss %in% c("MCAR", "MAR_Age","MAR_Sex", "MAR_Age_Sex",  "MNAR_Age")),
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE,
            fill = "blue", alpha = 0.3) + 
  scale_x_continuous(labels = label_number(accuracy = 0.01))+
  theme(
    strip.background = element_blank(),
    axis.text.y = element_text(
      hjust = 0,
      margin = margin(l = 0, r = 0)),
    strip.text.y.left = element_blank(), 
    strip.placement = "outside",
    strip.text.x = element_text(
      hjust=0, 
      angle = 0, 
      face = "bold", 
      color = "black"
    ), 
    legend.position = "none",
    panel.spacing.y = unit(2, "lines"),
    axis.title.y = element_blank())+
 ylab("") + xlab(bquote("Mean of " ~ hat(theta))) 


p
ggsave(paste0("Results/Plots/theta-stat.png"), plot = p, width = 9, height = 9, dpi = 900)





p <- ggplot(results_aggregate_plot %>% filter(metric == "mediandiff" & miss %in% c("MCAR", "MAR_Age", "MAR_Sex", "MAR_Age_Sex", "MNAR_Age")), aes(y=method, x=mean)) + 
  geom_point() + geom_linerange(aes(xmin=mean-1.96*sd/sqrt(nsim),
                                    xmax=mean+1.96*sd/sqrt(nsim)))+ 
  theme_bw()+facet_grid(miss~scenario, scales="free", space="free_y")+ 
  geom_rect(data = true_vals %>% filter(metric=="mediandiff" & miss %in% c("MCAR", "MAR_Age", "MAR_Sex", "MAR_Age_Sex", "MNAR_Age")),
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE,
            fill = "blue", alpha = 0.3) +  
  scale_x_continuous(labels = label_number(accuracy = 0.01))+
  theme(
    strip.background = element_blank(),
    axis.text.y = element_text(
      hjust = 0,
      margin = margin(l = 0, r = 0)),
    strip.text.y.left = element_blank(), 
    strip.placement = "outside",
    strip.text.x = element_text(
      hjust=0, 
      angle = 0, 
      face = "bold", 
      color = "black"
    ), 
    legend.position = "none",
    panel.spacing.y = unit(2, "lines"),
    axis.title.y = element_blank())+
  ylab("") + xlab("Difference in Median")


p

ggsave(paste0("Results/Plots/Diff_median.png"), plot = p, width = 9, height = 9, dpi = 900)



#Plot distribution of W-statistic (appendix result)--------------------------------------

all_results_W <- all_results %>% filter(miss=="MAR_Age") %>% filter(!(method %in% c("cc", "cc_derived")))

all_results_W$method[all_results_W$method=="MI_partial"] <- "MI component (binomial)"
all_results_W$method[all_results_W$method=="cc"] <- "Complete Cases"
all_results_W$method[all_results_W$method=="cc_derived"] <- "Complete Cases (derived)"
all_results_W$method[all_results_W$method=="MI_norm_composite"] <- "MI composite (norm)"
all_results_W$method[all_results_W$method=="MI_PMM_composite_5"] <- "MI composite (PMM 5 donors)"
all_results_W$method[all_results_W$method=="MI_PMM_composite_10"] <- "MI composite (PMM 10 donors)"
all_results_W$method[all_results_W$method=="MI_norm_component"] <- "MI component (norm)"
all_results_W$method[all_results_W$method=="MI_PMM_component_5"] <- "MI component (PMM 5 donors)"
all_results_W$method[all_results_W$method=="MI_PMM_component_10"] <- "MI component (PMM 10 donors)"


all_results_W$method <- factor(all_results_W$method, levels=(c("Fully observed", "Complete Cases", "Complete Cases (derived)",
                                                                          "MI composite (norm)", "MI composite (PMM 5 donors)", "MI composite (PMM 10 donors)", "MI component (norm)", 
                                                                          "MI component (PMM 5 donors)", "MI component (PMM 10 donors)", "MI component (binomial)")))
W_means <- all_results_W %>%
  group_by(method,scenario) %>%
  summarise(mean_W = mean(W), .groups = 'drop')

p <- ggplot(all_results_W, aes(x=W)) + 
  geom_histogram(bins=100) +
  geom_boxplot(
    aes(y = 1000), 
    width = 200,
    position = position_nudge(y = -0.02)
  ) +
  ylim(0, 1200) + 
  theme_bw() + 
  # 1. switch="y" moves labels to the left
  facet_grid(method ~ scenario, switch = "y") + 
  
  # 2. Prevents the text from being cut off when it moves outside its box
  coord_cartesian(clip = "off") + 
  
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",   # Places method labels far left of the axis
    
    # 3. THE HEADER (Method labels)
    strip.text.y.left = element_text(
      angle = 0, 
      color = "black",
      hjust = 0,                   # Left align
      vjust = 0,                   # Sit on the baseline
      # 'b' adds space BELOW the header; 'r' pulls it closer to the plot
      margin = margin(b = 55, r = 20) 
    ), 
    
    # 4. HORIZONTAL ALIGNMENT
    # This pulls the 'method' column on top of where the axis usually is.
    # Adjust this value to align the text perfectly.
    strip.switch.pad.grid = unit(-0.7, "cm"), 
    
    # 5. VERTICAL ROOM
    # This creates the vertical "gap" for the header to sit in
    panel.spacing.y = unit(1, "lines"),
    
    strip.text.x = element_text(hjust=0, face="bold"),
    axis.text.y = element_text(hjust = 0),
    axis.title.y = element_blank(),
    legend.position = "none"
  ) + xlab("Mann-Whitney U statistic")


ggsave(paste0("Results/Plots/MAR_Age_W_Stat.png"), plot = p, width = 7, height = 9, dpi = 900)
