
# ===============================================================================
#### Differences in annual disease accumulation rates by multimorbidity pattern
# Yaqi Huang, 2026
# ===============================================================================

library(ggplot2)

data_dir <- file.path("results", "lmm")
output_dir <- file.path("figures", "lmm")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

plot_summ <- function(population) {
  file_name <- paste0("PF.Chapter.Driven.allmodel.coef.", population, ".rds")
  dd <- readRDS(file.path(data_dir, file_name))
  terms <- c("time_point:PFPrefrail", "time_point:PFFrail")
  res <- lapply(dd, function(x) {
    x[terms, c("Estimate", "Std. Error", "Pr(>|z|)"), drop = FALSE]
  })
  res <- as.data.frame(do.call(rbind, res))
  res$disease <- rep(names(dd), each = 2)
  res$frailty <- rep(c("Pre-frailty", "Frailty"), length(dd))
  res$low <- res$Estimate - 1.96 * res[["Std. Error"]]
  res$up <- res$Estimate + 1.96 * res[["Std. Error"]]
  res
}

res_all <- plot_summ("All")
res_healthy <- plot_summ("N0")
res_single <- plot_summ("N1")
res_multi <- plot_summ("N2")

ress <- rbind(res_all, res_healthy, res_single, res_multi)
groups <- c("Total Participants", "Baseline Disease-Free",
            "Baseline Single Chronic Condition", "Baseline Multimorbidity")
ress$Situation <- factor(rep(groups, each = nrow(res_all)), levels = groups)

chapter_map <- c(
  Gastrointestinal = "Gastrointestinal",
  Neurological = "Neurological",
  Vascular = "Vascular-dermatologic",
  Renal = "Renal-urinary",
  Ophthalmic = "Ophthalmic",
  Respiratory = "Respiratory",
  Metabolic = "Metabolic",
  Soft = "Soft tissue",
  Musculoskeletal = "Musculoskeletal joint",
  Cardiovascular = "Cardiovascular",
  Dorsopathy = "Dorsopathy",
  Haematologic = "Haematologic",
  Hepatobiliary = "Hepatobiliary-pancreatic",
  Neurodegenerative = "Neurodegenerative",
  Psychiatric = "Psychiatric"
)
ress$disease <- factor(ress$disease, levels = rev(names(chapter_map)),
                       labels = rev(unname(chapter_map)))

ress$p_star <- cut(ress[["Pr(>|z|)"]], breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                   labels = c("***", "**", "*", ""), right = FALSE)

p <- ggplot(ress, aes(Situation, disease)) +
  geom_tile(aes(fill = Estimate), color = "white", linewidth = 0.4) +
  geom_text(aes(label = p_star, color = Estimate >= 0.025),
            size = 4, show.legend = FALSE) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "white")) +
  facet_wrap(~ forcats::fct_rev(frailty), scales = "free_x", nrow = 1) +
  scale_fill_gradientn(
    colours = c("#FFF5F0", "#FEE0D2", "#FCBBA1", "#FC9272",
                "#FB6A4A", "#EF3B2C", "#CB181D", "#99000D"),
    limits = c(0, 0.055),
    breaks = c(0, 0.01, 0.03, 0.05),
    labels = scales::label_number(accuracy = 0.01),
    trans = "sqrt",
    name = expression(beta ~ coefficients)
  ) +
  scale_x_discrete() +
  scale_y_discrete() +
  theme_minimal() +
  xlab("") + ylab("") +
  theme(axis.text.x = element_text(size = 12, hjust = 1, angle = 45),
        axis.text.y = element_text(size = 12),
        strip.placement = "outside",
        strip.text = element_text(size = 12),
        panel.background = element_blank(),
        panel.grid = element_blank())

ggsave(file.path(output_dir, "Heatmap.Chapter.Driven.Rate.pdf"),
       plot = p, width = 8, height = 8, units = "in")
