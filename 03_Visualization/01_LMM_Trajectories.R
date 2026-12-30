

# ===============================================================================
#### Predicted trajectories of multimorbidity accumulation by physical frailty
# Yaqi Huang, 2026
# ===============================================================================

library(ggplot2)

data_dir <- file.path("results", "lmm")
output_dir <- file.path("figures", "lmm")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

plot_pred <- function(PFpred, tt) {
  PFpred <- PFpred[PFpred$time_point <= 15, ]
  PFpred$PF <- factor(PFpred$PF, levels = c("Robust", "Prefrail", "Frail"))
  cols <- c(Robust = "#2256A6", Prefrail = "#F47C30", Frail = "#EE2928")
  
  p <- ggplot(PFpred, aes(x = time_point, y = predicted,
                          color = PF, fill = PF, linetype = PF)) +
    geom_ribbon(aes(ymin = lower95, ymax = upper95), alpha = 0.18, color = NA) +
    geom_line(linewidth = 0.5) +
    scale_color_manual(values = cols) +
    scale_fill_manual(values = cols) +
    scale_linetype_manual(values = c(Robust = "dotdash", Prefrail = "dashed", Frail = "solid")) +
    labs(x = "Follow-up years", y = "Total chronic diseases", title = tt,
         color = NULL, fill = NULL, linetype = NULL) +
    theme_classic(base_size = 16) +
    theme(legend.position = "bottom",
          panel.border = element_blank(),
          axis.line = element_line(color = "black"))
  p
}

# Total chronic diseases
titles <- c(
  All = "All participants (n = 466,864)",
  N0 = "Baseline disease-free (n = 236,403)",
  N1 = "Baseline single chronic disease (n = 35,676)",
  N2 = "Baseline multimorbidity (n = 194,785)"
)
prefix <- c(allmodel = "", crudemodel = "Crude.", adjust2 = "Adjust2.")

for (model_name in names(prefix)) {
  for (population in names(titles)) {
    file_name <- paste("PF", model_name, "predata", population, "rds", sep = ".")
    PFpred <- readRDS(file.path(data_dir, file_name))
    p <- plot_pred(PFpred, titles[[population]])
    pdf_name <- paste0(prefix[[model_name]], population, ".participants.Prediction.pdf")
    ggsave(file.path(output_dir, pdf_name), plot = p, width = 16, height = 9, units = "in")
  }
}
