rm(list = ls())
library(tidyverse) #for removing rows with missing values.
library(lme4) 
library(lmerTest)
library(emmeans) #for saving predicted values for graphs and posthoc contrasts
library(data.table) # for data manipulation
library(report) # can use to get written summary of results if required
library(sjPlot) #for creating supplementary tables
library(effectsize)# to calculate standardized parameters for models if required
library(interactions) # plotting interactions
library(performance) # checking performance of models
library(effectsize)
library(broom.mixed)
library(effects)
library(jtools)
library(MuMIn)#for effect size
library(hrbrthemes)
library(dplyr) # data manipulation
options(scipen=999)
options(warn=-1)


##################################################################################
############################# Load data ######################################
##################################################################################
cols <- c("sub", "sub_glm","age", "age_group", "sex", "sample", "study",
          "pe_reap_diff",  "look_pe_ne", "rs_zscore")

load_df <- function(file, cols, filter_rs = FALSE) {
  df <- read.csv(file)
  
  df$sub_glm <- seq_len(nrow(df))
  df$sex <- factor(df$sex)
  df$study <- factor(df$study)
  
  if (filter_rs) {
    df <- df[df$rs_zscore < 3, ]
  }
  
  df[, cols]
}

df1 <- load_df(
  "D:/ER_Signature/Code/Signature_Behavior/Task/ReER_DS_pes_behavior.csv",
  cols
)



###########################################################################################
############ LMM1: Reappraisal signature rPES predict regulatory success ##################
###########################################################################################
lmm1_formula <- rs_zscore ~ pe_reap_diff + look_pe_ne + age + sex + (1 | study)

lmm1 <- lapply(dfs, function(df) {
  lmer(lmm1_formula, data = df)
})


lmm1_results <- bind_rows(
  lapply(names(lmm1), function(name) {
    tidy(
      lmm1[[name]],
      effects = "fixed",
      conf.int = TRUE,
      conf.level = 0.95
    ) %>%
      mutate(sample = name)
  })
)

write.csv(lmm1_results, '.../LMM1_output.csv', row.names = FALSE)

# R2 for LMMs
lmm1_r2 <- bind_rows(
  lapply(names(lmm1), function(name) {
    
    r2_temp <- performance::r2(lmm1[[name]])
    
    data.frame(
      sample = name,
      R2_marginal = r2_temp$R2_marginal,
      R2_conditional = r2_temp$R2_conditional
    )
  })
)

lmm1_r2


plot_pe_rs <- function(
    df,
    title = "",
    xlim = c(-1, 2),
    xbreaks = c(-1, 0, 1, 2),
    ylim = c(-2.5, 3),
    ybreaks = c(-2, -1, 0, 1, 2, 3)
) {
  
  ggplot(df, aes(x = pe_reap_diff, y = rs_zscore)) +
    geom_point() +
    geom_smooth(
      method = "lm",
      color = "black",
      fill = "#69b3a2",
      se = TRUE
    ) +
    labs(
      title = title,
      x = "Relative Pattern Expression\n(Regulate - Look)",
      y = "Regulatory Success"
    ) +
    scale_x_continuous(
      limits = xlim,
      breaks = xbreaks
    ) +
    scale_y_continuous(
      limits = ylim,
      breaks = ybreaks
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(
        size = 20,
        face = "bold",
        hjust = 0.5,      # center title
        margin = margin(b = 15)  # space below title
      ),
      axis.title.x = element_text(size = 19, face = "bold"),
      axis.title.y = element_text(size = 19, face = "bold"),
      axis.text = element_text(size = 17),
      axis.ticks = element_line(size = 1),
      axis.line = element_line(size = 1.2),
      plot.margin = margin(1, 0.5, 0.5, 0.5, "cm")
    )
}

p1 <- plot_pe_rs(
  df1,
  title = "Discovery Sample (DS)",
  xlim = c(-1, 2),
  xbreaks = seq(-3, 3, 1),
  ylim = c(-2, 3),
  ybreaks = seq(-2, 3, 1)
)
p1



ggsave(
  "",
  p3, units = "cm",
  width = 14,
  height = 16,
  dpi = 1000, 
)


