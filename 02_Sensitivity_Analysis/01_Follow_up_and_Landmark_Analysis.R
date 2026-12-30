
# ===============================================================================
#### Sensitivity analyses
# (1) Restrict analyses to participants who entered the fifth year of follow-up.
# (2) Exclude participants who developed any disease during the first 3 years.
# (3) Retain these participants and count only incident diseases after year 3.
# Yaqi Huang, 2026
# ===============================================================================

library(dplyr)
library(glmmTMB)

data_dir <- "data"
output_dir <- file.path("results", "sensitivity")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

ddt <- readRDS(file.path(data_dir, "Chapter", "PF.Chatper.All.Driven.LLM.Cum.disease.rds"))
dd_all <- as.data.frame(readRDS(file.path(data_dir, "PF.LLM.Cum.disease.rds")))
cova <- readRDS(file.path(data_dir, "cova.rds"))
PF <- readRDS(file.path(data_dir, "PF.rds"))
codisease <- readRDS(file.path(data_dir, "Chapter", "Data.All.Driven.Cova.Disease.rds"))

chapter_map <- c("Cardiovascular cluster" = "Cardiovascular",
                 "Dorsopathy cluster" = "Dorsopathy",
                 "Gastrointestinal cluster" = "Gastrointestinal",
                 "Haematologic cluster" = "Haematologic",
                 "Hepatobiliary-pancreatic cluster" = "Hepatobiliary",
                 "Metabolic cluster" = "Metabolic",
                 "Musculoskeletal joint cluster" = "Musculoskeletal",
                 "Neurodegenerative cluster" = "Neurodegenerative",
                 "Neurological cluster" = "Neurological",
                 "Ophthalmic cluster" = "Ophthalmic",
                 "Psychiatric cluster" = "Psychiatric",
                 "Renal-urinary cluster" = "Renal",
                 "Respiratory cluster" = "Respiratory",
                 "Soft tissue cluster" = "Soft",
                 "Vascular-dermatologic cluster" = "Vascular")
names(ddt) <- unname(chapter_map[names(ddt)])
names(codisease) <- sub("^non_", "", names(codisease))
names(codisease)[3:17] <- chapter_map[names(codisease)[3:17]]
codisease$ID <- as.character(codisease$ID)

landmark_data <- function(dd_sel, analysis) {
  if (analysis == "S5") {
    dd_landmark <- dd_sel[dd_sel$time_point >= 4, ]
    dd_landmark$time_landmark <- dd_landmark$time_point - 3
  } else if (analysis == "S7") {
    dd_landmark <- dd_sel %>%
      group_by(ID) %>%
      filter(any(time_point == 3)) %>%
      mutate(count_year3 = total_disease_count_cum[time_point == 3],
             new_count = total_disease_count_cum - count_year3,
             time_landmark = time_point - 3) %>%
      filter(time_point > 3) %>%
      ungroup()
  } else {
    dd_landmark <- dd_sel
  }
  dd_landmark
}

analyses <- c(S5 = "Exclude.disease.3year", S6 = "Follow.5year", S7 = "Landmark.3year")
cols <- c("ID", "time_point", "total_disease_count_cum")

for (analysis in names(analyses)) {
  prefix <- analyses[[analysis]]
  result_dir <- file.path(output_dir, prefix)
  dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
  time_var <- if (analysis == "S6") "time_point" else "time_landmark"
  outcome <- if (analysis == "S7") "new_count" else "total_disease_count_cum"
  
  for (population in c("N0", "N1", "N2", "All")) {
    for (part in c("Total", "Chapter")) {
      dd_sel <- switch(population,
                       N0 = dd_all[dd_all$base_count == 0, ],
                       N1 = dd_all[dd_all$base_count == 1, ],
                       N2 = dd_all[dd_all$base_count >= 2, ],
                       All = dd_all
      )
      
      # S5 excludes early incident cases. S7 retains them and subtracts the year-3 count.
      if (analysis == "S5") {
        count <- if (population == "N0" && part == "Total") {
          dd_sel$total_disease_count_cum
        } else {
          dd_sel$disease_count_cum
        }
        early_disease_ids <- unique(dd_sel$ID[dd_sel$time_point %in% 1:3 & count != 0])
        dd_sel <- dd_sel[!dd_sel$ID %in% early_disease_ids, ]
        rm(count)
      } else if (analysis == "S6") {
        ids_follow5 <- dd_sel %>%
          group_by(ID) %>%
          summarise(max_time = max(time_point, na.rm = TRUE), .groups = "drop") %>%
          filter(max_time >= 5) %>%
          pull(ID)
        dd_sel <- dd_sel[dd_sel$ID %in% ids_follow5, ]
      }
      
      dd_sel <- dd_sel[, cols, drop = FALSE]
      if (part == "Total") dd_sel <- landmark_data(dd_sel, analysis)
      ids <- unique(dd_sel$ID)
      PF_sel <- as.data.frame(PF)[match(ids, PF$eid), c("eid", "PF")]
      names(PF_sel)[1] <- "ID"
      PF_sel$ID <- as.character(PF_sel$ID)
      
      cova_sel <- as.data.frame(cova)[match(ids, cova$id), ]
      names(cova_sel)[names(cova_sel) == "id"] <- "ID"
      cova_sel$ID <- as.character(cova_sel$ID)
      miscat <- c("Alcohol", "Smoke", "Edu", "Insomnia")
      for (x in miscat) {
        levels(cova_sel[[x]]) <- union(levels(cova_sel[[x]]), "Missing")
        cova_sel[[x]][is.na(cova_sel[[x]])] <- "Missing"
      }
      cova_sel$TDI[is.na(cova_sel$TDI)] <- mean(cova_sel$TDI, na.rm = TRUE)
      
      res_coef <- list()
      patterns <- if (part == "Total") "Total" else names(ddt)
      
      for (i in patterns) {
        if (part == "Chapter") {
          dd <- as.data.frame(ddt[[i]])
          dd_sel <- dd[dd$ID %in% ids, cols, drop = FALSE]
          dd_landmark <- landmark_data(dd_sel, analysis)
          if (analysis != "S6") ids <- unique(dd_landmark$ID)
        } else {
          dd_landmark <- dd_sel
        }
        dd_landmark$ID <- as.character(dd_landmark$ID)
        ddb <- dd_landmark %>%
          left_join(PF_sel, by = "ID") %>%
          left_join(cova_sel, by = "ID")
        if (part == "Chapter") {
          ddb <- left_join(ddb, codisease, by = c("ID", "time_point"))
        }
        ddb <- na.omit(ddb)
        
        ddb$Alcohol <- factor(ddb$Alcohol, levels = c("0", "1", "Missing"),
                              labels = c("Never", "Ever", "Missing"))
        ddb$Smoke <- factor(ddb$Smoke, levels = c("0", "1", "Missing"),
                            labels = c("Never", "Ever", "Missing"))
        ddb$Edu <- factor(ddb$Edu, levels = c("Less", "HS", "Colloge", "Missing"))
        ddb$PF <- factor(ddb$PF, levels = c("Robust", "Prefrail", "Frail"))
        
        rhs <- paste(time_var, "* PF + Age + Gender + Race1 + Edu + TDI +",
                     "BMI + Alcohol + Smoke + Insomnia")
        if (part == "Chapter") rhs <- paste(rhs, "+", i)
        ff <- as.formula(paste(outcome, "~", rhs, "+ (1 +", time_var, "| ID)"))
        model_PF_full <- glmmTMB(
          ff, data = ddb, family = gaussian(),
          control = glmmTMBControl(parallel = 4,
                                   optCtrl = list(iter.max = 1e5, eval.max = 1e5))
        )
        ss <- summary(model_PF_full)$coefficients$cond
        
        if (part == "Total") {
          suffix <- paste0(".", population, ".rds")
          saveRDS(ss, file.path(result_dir, paste0(prefix, ".allmodel.coef", suffix)))
        } else {
          res_coef[[i]] <- ss
        }
        rm(model_PF_full, ddb)
      }
      
      if (part == "Chapter") {
        file_prefix <- paste(analysis, prefix, population, "Chapter", sep = ".")
        saveRDS(res_coef, file.path(result_dir, paste0(file_prefix, ".Coef.rds")))
      }
    }
  }
}
