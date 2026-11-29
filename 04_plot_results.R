# Project: NOTACS missing DAH90 project 
# Script Purpose: this R script creates plots from results of simulation study 
# Author: Mia Tackney 
# Date: 29th November 2026
# GitHub: https://github.com/mst1g15/Missing_DAH

library(knitr)
library(kableExtra)
library(scales)

source("00_init.R")

#Combine results from all all settings------------------------------------------
all_results <- c()
for (i in 1:16){
    result_i <- readRDS(paste0("Results/temp_results/result", i, ".RDS"))
  
    print(max(result_i$sim))
    all_results <- rbind(all_results, result_i)
}


#added rubin's rules to probability index
saveRDS(all_results, "Results/results_09Oct2026.RDS.RDS")

#Read in results ---------------------------------------------------------------

all_results <- readRDS("Results/results_09Oct2026.RDS") 

#Note other results 
#initial Simulation Results before Rubin's Rules were added  
#all_results <- readRDS("Results/results_12Feb2025.RDS") 
#Additional Simulation Results where death is at 5%
#all_results <- readRDS("Results/results_12Oct2026_death5.RDS") 

#check if all simulation runs produced results 
View(all_results %>% group_by(miss, method, scenario) %>% count())
#all results complete 

#Obtain simulation results on Type I error and Power----------------------------

nsim=10000
#get means, sds, type i error

#results_aggregate %>% filter(method=="Fully observed") %>% select(mean_statistic)
true_null_theta = 0.504
true_alt_theta=0.545

results_aggregate <- all_results %>% group_by(miss, method, scenario) %>%
  summarise(mean_pval = mean(p), sd_pval=sd(p), mean_typei = mean(p<0.05), 
            mean_statistic=mean(theta), sd_statistic=sd(theta),
            mean_statistic_rubin = mean(pi_pooled), sd_statistic_rubin=sd(pi_pooled),
            mean_mediandiff=mean(median_diff), sd_mediandiff=sd(median_diff),
            mean_pval_rubin = mean(p_value_rubin), 
            mean_typei_rubin = mean(p_value_rubin < 0.05), 
            
            mean_pval_rubin_plcament = mean(p_value_rubin_placement), 
            mean_typei_rubin_placement = mean(p_value_rubin_placement < 0.05), 
            
            mean_se_rubin = mean(se_pooled, na.rm = TRUE),
            sd_emp_rubin   = sd(pi_pooled, na.rm = TRUE),
            #se_ratio       = mean_se_rubin / sd_emp_rubin, 
            
            mean_coverage_rubin  = {
              true_val <- if (first(scenario) == "Null") true_null_theta else true_alt_theta
              mean(true_val >= ci_lower_95 & true_val <= ci_upper_95, na.rm = TRUE)
            },
            mean_coverage_rubin_placement  = {
              true_val <- if (first(scenario) == "Null") true_null_theta else true_alt_theta
              mean(true_val >= ci_lower_95_placement & true_val <= ci_upper_95_placement, na.rm = TRUE)
            },
            mean_coverage  = {
              true_val <- if (first(scenario) == "Null") true_null_theta else true_alt_theta
              mean(true_val >= theta-1.96*sqrt(var_theta) & true_val <= theta+1.96*sqrt(var_theta) , na.rm = TRUE)
            },
            .groups = "drop"
            
  )
results_aggregate$sd_typei <- sqrt(results_aggregate$mean_typei*(1-results_aggregate$mean_typei))
results_aggregate$sd_typei_rubin <- sqrt(results_aggregate$mean_typei_rubin*(1-results_aggregate$mean_typei_rubin))

results_aggregate$sd_coverage <- sqrt(results_aggregate$mean_coverage*(1-results_aggregate$mean_coverage))
results_aggregate$sd_coverage_rubin <- sqrt(results_aggregate$mean_coverage_rubin*(1-results_aggregate$mean_coverage_rubin))
results_aggregate$sd_coverage_rubin_placement <- sqrt(results_aggregate$mean_coverage_rubin_placement*(1-results_aggregate$mean_coverage_rubin_placement))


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


results_aggregate_plot$miss <- factor(results_aggregate_plot$miss, levels=c( "MCAR", "MAR_Age_low", "MAR_Age_mid", "MAR_Age",  "MAR_Age_high",
                                                                   "MAR_Sex", "MAR_Age_Sex", "MNAR_Age"), 
                                      labels = c("MCAR", "MAR Age low", "MAR Age mid", "MAR Age", "MAR Age high", "MAR Sex", "MAR Age Sex", "MNAR Age"))



true_vals <- results_aggregate_plot %>% group_by(miss, method, metric) %>%
  dplyr::filter(method == "Fully observed") %>%
  dplyr::mutate(
    xmin = mean - 1.96*sd/sqrt(nsim),
    xmax = mean + 1.96*sd/sqrt(nsim)
  ) %>%
  dplyr::select(scenario, miss, mean, xmin, xmax, metric) %>% 
  filter(!(metric %in% c("statistic_rubin", "typei_rubin", "pval_rubin")))


## Table 1: main results (supp file)-----------------------------------------------------------------
results_aggregate_table <- results_aggregate_plot %>% filter(metric %in% c("typei", "typei_rubin") & 
                                                               miss %in% c("MCAR",  "MAR Age", "MAR Sex", "MAR Age Sex", "MNAR Age") & 
                                                               method != "MI component (binomial)") %>% 
  mutate(
    scenario = recode(scenario, "Null" = "Type I Error", "Alternative" = "Power"),
    metric   = recode(metric, "typei" = "Median p-value", "typei_rubin" = "Rubin's Rules")
  ) %>% 
  select(-sd) %>% 
  pivot_wider(
    names_from = c(scenario, metric),
    values_from = mean,
    names_sep = " ("
  ) %>% 
  # Formats column names cleanly as "Type I Error (Median p-value)"
  rename_with(~ paste0(.x, ")"), contains("(")) %>% 
  arrange(miss, desc(method))

results_aggregate_table %>%
  kable(format = "latex", booktabs = TRUE) %>%
  kable_styling(latex_options = "scale_down")

## Table 2: additional results for age gradation (supp file)----------------------

results_aggregate_table <- results_aggregate_plot %>% filter(metric %in% c("typei", "typei_rubin")  
                                                             & miss %in% c("MAR Age low", "MAR Age mid", "MAR Age",  "MAR Age high")
                                                             & method != "MI component (binomial)") %>%
  mutate(
    scenario = recode(scenario, "Null" = "Type I Error", "Alternative" = "Power"),
    metric   = recode(metric, "typei" = "Median p-value", "typei_rubin" = "Rubin's Rules")
  ) %>% 
  select(-sd) %>% 
  pivot_wider(
    names_from = c(scenario, metric),
    values_from = mean,
    names_sep = " ("
  ) %>% 
  # Formats column names cleanly as "Type I Error (Median p-value)"
  rename_with(~ paste0(.x, ")"), contains("(")) %>% 
  arrange(miss, desc(method))


results_aggregate_table %>%
  kable(format = "latex", booktabs = TRUE) %>%
  kable_styling(latex_options = "scale_down")


## Plot for Type I error/power (main text result)---------------------------------------

# Define dodging width for discrete y-axis positioning
pd <- position_dodge(width = 0.5)

results_testing <- results_aggregate_plot %>% 
  filter(
    metric %in% c("typei", "typei_rubin"),# "typei_rubin_placement"),
    miss %in% c("MCAR", "MAR Age", "MAR Sex", "MAR Age Sex", "MNAR Age"), 
    method != "MI component (binomial)"
  ) %>% 
  mutate(
    # Calculate error bounds explicitly to verify non-NA values
    xmin_ci = mean - 1.96 * (sd / sqrt(nsim)),
    xmax_ci = mean + 1.96 * (sd / sqrt(nsim))
  )

results_testing <- results_testing %>% filter(!is.na(mean))

ref_lines <- results_testing %>% 
  filter(method == "Fully observed") %>% 
  dplyr::select(miss, scenario, xintercept = mean)



p <- ggplot(results_testing,
            aes(y = method, x = mean, shape = metric, group = metric)) + 
  geom_linerange(aes(xmin =xmin_ci,
                     xmax =xmax_ci),
                 position = pd, 
                 linewidth=0.6) + 
  geom_vline(
    data = ref_lines,
    aes(xintercept = xintercept),
    linetype = "dotted",
    color = "grey40",
    linewidth = 0.6)+
  geom_point(position = pd, size = 2.1) + 
  # Custom filled (16) and empty (1) shape mapping
  scale_shape_manual(
    values = c("typei" = 16, "typei_rubin" = 1, "typei_rubin_placement"= 2),
    labels = c("typei" = "MWW (Standard / Median p-value)", 
               "typei_rubin" = "MWW (Rubin's Rules)",
               "typei_rubin_placement" = "MWW (Rubin's Rules, placement variance)")
  ) +
  theme_bw() +
  facet_grid(miss ~ scenario, scales = "free", space = "free_y", switch = "y") + 
  coord_cartesian(clip = "off") +
  theme(
    strip.background = element_blank(),
    axis.text.y = element_text(hjust = 0, margin = margin(l = 0, r = 0)),
    strip.text.y.left = element_text(angle = 0, face = "bold", color = "black", hjust = 1),
    strip.placement = "outside",
    strip.text.x = element_text(hjust = 0, angle = 0, face = "bold", color = "black"), 
    legend.position = "bottom",          # Re-enabled legend to identify shapes
    legend.title = element_blank(),
    panel.spacing.y = unit(1.5, "lines"),
    axis.title.y = element_blank()
  ) +
  xlab("Mean Proportion of Rejected Hypotheses") + 
  ylab("") 

p

ggsave(paste0("Results/Plots/Rejected_Null_main_revised.png"), plot = p, width = 7, height = 9, dpi = 900)


# Obtain additional appendix results--------------------------------------------
## Plot for estimand (probability index) ---------------------------------------

# Define dodging width for discrete y-axis positioning
pd <- position_dodge(width = 0.5)

#reference lines when data are fully observed 
ref_lines <- results_aggregate_plot %>% 
  filter(metric %in% c("statistic", "statistic_rubin")
         & miss %in% c("MCAR", "MAR Age", "MAR Sex", "MAR Age Sex", "MNAR Age") 
         & method != "MI component (binomial)") %>%
  filter(method == "Fully observed") %>% 
  dplyr::select(miss, scenario, xintercept = mean) %>% filter(!is.na(xintercept))


p <- ggplot(results_aggregate_plot %>% filter(metric %in% c("statistic", "statistic_rubin")
                                              & miss %in% c("MCAR", "MAR Age", "MAR Sex", "MAR Age Sex", "MNAR Age") 
                                              & method != "MI component (binomial)"),
            aes(y=method, x=mean, shape=metric)) + 
  geom_point(position = pd, size = 2.1) + 
  geom_linerange(aes(xmin=mean-1.96*sd/sqrt(nsim),
                    xmax=mean+1.96*sd/sqrt(nsim)), position=pd)+
  geom_vline(
    data = ref_lines,
    aes(xintercept = xintercept),
    linetype = "dotted",
    color = "grey40",
    linewidth = 0.6)+
  scale_shape_manual(
    values = c("statistic" = 16, "statistic_rubin" = 1),
    labels = c("statistic" = "MWW (Standard / Median p-value)", 
               "statistic_rubin" = "MWW (Rubin's Rules)")
  ) +
  theme_bw()+facet_grid(miss~scenario, scales="free",  space="free_y", switch = "y")+ 
 scale_x_continuous(labels = label_number(accuracy = 0.01))+
  theme(
    strip.background = element_blank(),
    axis.text.y = element_text(
      hjust = 0,
      margin = margin(l = 0, r = 0)),
    strip.text.y.left = element_text(
      angle = 0, face = "bold", color = "black", hjust = 1
    ),
    strip.placement = "outside",
    strip.text.x = element_text(
      hjust=0, 
      angle = 0, 
      face = "bold", 
      color = "black"
    ), 
    legend.position = "bottom",
    panel.spacing.y = unit(2, "lines"),
    axis.title.y = element_blank())+
 ylab("") + xlab(bquote("Mean of " ~ hat(theta))) 


p
ggsave(paste0("Results/Plots/theta-stat_revised.png"), plot = p, width = 9, height = 9, dpi = 900)

## Plot for median, no longer presented-----------------------------------------

# p <- ggplot(results_aggregate_plot %>% filter(metric == "mediandiff" & miss %in% c("MCAR", "MAR_Age", "MAR_Sex", "MAR_Age_Sex", "MNAR_Age")), aes(y=method, x=mean)) + 
#   geom_point() + geom_linerange(aes(xmin=mean-1.96*sd/sqrt(nsim),
#                                     xmax=mean+1.96*sd/sqrt(nsim)))+ 
#   theme_bw()+facet_grid(miss~scenario, scales="free", space="free_y")+ 
#   geom_rect(data = true_vals %>% filter(metric=="mediandiff" & miss %in% c("MCAR", "MAR_Age", "MAR_Sex", "MAR_Age_Sex", "MNAR_Age")),
#             aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
#             inherit.aes = FALSE,
#             fill = "blue", alpha = 0.3) +  
#   scale_x_continuous(labels = label_number(accuracy = 0.01))+
#   theme(
#     strip.background = element_blank(),
#     axis.text.y = element_text(
#       hjust = 0,
#       margin = margin(l = 0, r = 0)),
#     strip.text.y.left = element_blank(), 
#     strip.placement = "outside",
#     strip.text.x = element_text(
#       hjust=0, 
#       angle = 0, 
#       face = "bold", 
#       color = "black"
#     ), 
#     legend.position = "none",
#     panel.spacing.y = unit(2, "lines"),
#     axis.title.y = element_blank())+
#   ylab("") + xlab("Difference in Median")
# 
# 
# p
# 
# ggsave(paste0("Results/Plots/Diff_median.png"), plot = p, width = 9, height = 9, dpi = 900)


## Plot for coverage-------------------------------------------------------------

ref_lines <- results_aggregate_plot %>% 
  filter(method == "Fully observed") %>% 
  filter(metric %in% c("coverage_rubin", "coverage", "coverage_rubin_placement")
         & miss %in% c("MCAR", "MAR Age", "MAR Sex", "MAR Age Sex", "MNAR Age")
         & method != "MI component (binomial)") %>%
  dplyr::select(miss, scenario, xintercept = mean) %>% filter(!is.na(xintercept))


p <- ggplot(results_aggregate_plot %>% filter(metric %in% c("coverage_rubin", "coverage", "coverage_rubin_placement")
                                              & miss %in% c("MCAR", "MAR Age", "MAR Sex", "MAR Age Sex", "MNAR Age")
                                              & method != "MI component (binomial)"),
            aes(y=method, x=mean, shape=metric)) + 
  geom_point(position = pd, size = 2.1) + 
  geom_linerange(aes(xmin=mean-1.96*sd/sqrt(nsim),
                     xmax=mean+1.96*sd/sqrt(nsim)), position=pd)+
  scale_shape_manual(
    values = c("coverage" = 16, "coverage_rubin" = 1), #, "coverage_rubin_placement"=2),
    labels = c("coverage" = "MWW (Standard / Median p-value)", "coverage_rubin" = "MWW (Rubin's Rules)")
  ) +
  geom_vline(
    data = ref_lines,
    aes(xintercept = xintercept),
    linetype = "dotted",
    color = "grey40",
    linewidth = 0.6)+
  theme_bw()+facet_grid(miss~scenario, scales="free",  space="free_y", switch = "y")+ 
  scale_x_continuous(labels = label_number(accuracy = 0.01))+
  theme(
    strip.background = element_blank(),
    axis.text.y = element_text(
      hjust = 0,
      margin = margin(l = 0, r = 0)),
    strip.text.y.left = element_text(
      angle = 0, face = "bold", color = "black", hjust = 1
    ), 
    strip.placement = "outside",
    strip.text.x = element_text(
      hjust=0, 
      angle = 0, 
      face = "bold", 
      color = "black"
    ), 
    legend.position = "bottom",
    panel.spacing.y = unit(2, "lines"),
    axis.title.y = element_blank())+
  ylab("") + xlab(bquote("Coverage"))


p

ggsave(paste0("Results/Plots/Coverage.png"), plot = p, width = 9, height = 9, dpi = 900)


## Plot distribution of W-statistic---------------------------------------------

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
