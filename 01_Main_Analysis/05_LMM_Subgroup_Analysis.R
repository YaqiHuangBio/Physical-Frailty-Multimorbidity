
# ===============================================================================
# Stratified analyses in subgroups
# Yaqi Huang, 2026
# ===============================================================================


library(dplyr)
library(glmmTMB)
library(emmeans)

data_dir <- "data"
output_dir <- file.path("results", "subgroup")
dir.create(file.path(output_dir, "Chapter"), recursive = TRUE, showWarnings = FALSE)

ddt <- readRDS(file.path(data_dir, "Chapter", "PF.Chatper.All.Driven.LLM.Cum.disease.rds"))
dd_all <- readRDS(file.path(data_dir, "PF.LLM.Cum.disease.rds"))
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

for (population in c("N0", "N1", "N2", "All")) {
  ids <- unique(switch(population,
                       All = dd_all$ID,
                       N0 = dd_all$ID[dd_all$base_count == 0],
                       N1 = dd_all$ID[dd_all$base_count == 1],
                       N2 = dd_all$ID[dd_all$base_count >= 2]
  ))
  
  PF_sel <- as.data.frame(PF)[match(ids, PF$eid), c("eid", "PF")]
  names(PF_sel)[1] <- "ID"
  PF_sel$ID <- as.character(PF_sel$ID)
  
  cova_sel <- as.data.frame(cova)[match(PF_sel$ID, cova$id), ]
  names(cova_sel)[names(cova_sel) == "id"] <- "ID"
  cova_sel$ID <- as.character(cova_sel$ID)
  miscat <- c("Alcohol", "Smoke", "Edu", "Insomnia")
  for (x in miscat) {
    levels(cova_sel[[x]]) <- union(levels(cova_sel[[x]]), "Missing")
    cova_sel[[x]][is.na(cova_sel[[x]])] <- "Missing"
  }
  cova_sel$TDI[is.na(cova_sel$TDI)] <- mean(cova_sel$TDI, na.rm = TRUE)
  
  for (subgroup in c("Gender", "Age")) {
    if (subgroup == "Gender") {
      rhs <- "time_point * PF * Gender + Age + Race1 + Edu + TDI"
      specs <- ~ PF | Gender
      by_var <- "Gender"
    } else {
      cova_sel <- cova_sel %>%
        mutate(Agesub = case_when(
          Age < 50 ~ "Young",
          Age >= 50 & Age <= 64 ~ "Middle",
          Age >= 65 ~ "Old"
        ))
      cova_sel$Agesub <- factor(cova_sel$Agesub, levels = c("Young", "Middle", "Old"))
      rhs <- "time_point * PF * Agesub + Age + Gender + Race1 + Edu + TDI"
      specs <- ~ PF | Agesub
      by_var <- "Agesub"
    }
    
    res_coef <- list()
    res_number <- list()
    res_comp <- list()
    res_pvalue <- list()
    
    # Total disease count and individual multimorbidity patterns
    for (i in c("Total", names(ddt))) {
      dd <- if (i == "Total") dd_all else ddt[[i]]
      dd_sel <- dd[dd$ID %in% ids, c("ID", "time_point", "total_disease_count_cum")]
      dd_sel$ID <- as.character(dd_sel$ID)
      ddb <- dd_sel %>%
        left_join(PF_sel, by = "ID") %>%
        left_join(cova_sel, by = "ID")
      
      ff <- paste(rhs, "+ BMI + Alcohol + Smoke + Insomnia")
      if (i != "Total") {
        ddb <- left_join(ddb, codisease, by = c("ID", "time_point"))
        ff <- paste(ff, "+", i)
      }
      ddb <- na.omit(ddb)
      
      ddb$Alcohol <- factor(ddb$Alcohol, levels = c("0", "1", "Missing"),
                            labels = c("Never", "Ever", "Missing"))
      ddb$Smoke <- factor(ddb$Smoke, levels = c("0", "1", "Missing"),
                          labels = c("Never", "Ever", "Missing"))
      ddb$Edu <- factor(ddb$Edu, levels = c("Less", "HS", "Colloge", "Missing"))
      ddb$PF <- factor(ddb$PF, levels = c("Robust", "Prefrail", "Frail"))
      
      ff <- as.formula(paste("total_disease_count_cum ~", ff, "+ (1 + time_point | ID)"))
      model_PF_full <- glmmTMB(
        ff, data = ddb, family = gaussian(),
        control = glmmTMBControl(parallel = 4,
                                 optCtrl = list(iter.max = 1e5, eval.max = 1e5))
      )
      ss <- summary(model_PF_full)$coefficients$cond
      
      # Annual slopes and differences relative to Robust
      emm <- emtrends(model_PF_full, specs = specs, var = "time_point")
      disnumber <- summary(emm, infer = TRUE)
      discom <- contrast(emm, method = "trt.vs.ctrl", ref = 1, by = by_var)
      subgroup_beta <- as.data.frame(summary(discom, infer = TRUE, adjust = "none"))
      pp <- car::Anova(model_PF_full, type = 3)
      
      if (i == "Total") {
        Sub_alldis <- list(coef = ss, number = disnumber, comp = subgroup_beta, pvalue = pp)
        saveRDS(Sub_alldis, file.path(output_dir, paste0("Sub_alldis_", subgroup, "_", population, ".rds")))
      } else {
        res_coef[[i]] <- ss
        res_number[[i]] <- disnumber
        res_comp[[i]] <- subgroup_beta
        res_pvalue[[i]] <- pp
      }
      rm(model_PF_full, ddb, emm, discom)
    }
    
    prefix <- file.path(output_dir, "Chapter", "PF.Chapter.allmodel")
    suffix <- paste(subgroup, population, "rds", sep = ".")
    saveRDS(res_coef, paste(prefix, "coef", suffix, sep = "."))
    saveRDS(res_number, paste(prefix, "number", suffix, sep = "."))
    saveRDS(res_comp, paste(prefix, "comp", suffix, sep = "."))
    saveRDS(res_pvalue, paste(prefix, "pvalue", suffix, sep = "."))
  }
}
