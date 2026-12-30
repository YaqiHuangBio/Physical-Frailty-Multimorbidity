
# ===============================================================================
# Linear mixed-effects models for different multimorbidity patterns
# Yaqi Huang, 2026
# ===============================================================================


library(dplyr)
library(glmmTMB)

# Load data
data_dir <- "data"
output_dir <- file.path("results", "lmm")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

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

model_specs <- list(
  allmodel = "Age + Gender + Race1 + Edu + TDI + BMI + Alcohol + Smoke + Insomnia",
  crude = NULL,
  adjusted2 = "Age + Gender + Race1 + Edu + TDI"
)

for (population in c("All", "N0", "N1", "N2")) {
  ids <- unique(switch(population,
                       All = dd_all$ID,
                       N0 = dd_all$ID[dd_all$base_count == 0],
                       N1 = dd_all$ID[dd_all$base_count == 1],
                       N2 = dd_all$ID[dd_all$base_count >= 2]
  ))
  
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
  
  for (model_name in names(model_specs)) {
    res_coef <- list()
    res_predict <- list()
    
    for (i in names(ddt)) {
      dd <- ddt[[i]]
      dd_sel <- dd[dd$ID %in% ids, c("ID", "time_point", "total_disease_count_cum")]
      dd_sel$ID <- as.character(dd_sel$ID)
      ddb <- dd_sel %>%
        left_join(PF_sel, by = "ID") %>%
        left_join(cova_sel, by = "ID") %>%
        left_join(codisease, by = c("ID", "time_point"))
      ddb <- na.omit(ddb)
      
      ddb$Alcohol <- factor(ddb$Alcohol, levels = c("0", "1", "Missing"),
                            labels = c("Never", "Ever", "Missing"))
      ddb$Smoke <- factor(ddb$Smoke, levels = c("0", "1", "Missing"),
                          labels = c("Never", "Ever", "Missing"))
      ddb$Edu <- factor(ddb$Edu, levels = c("Less", "HS", "Colloge", "Missing"))
      ddb$PF <- factor(ddb$PF, levels = c("Robust", "Prefrail", "Frail"))
      
      # i means the number of chronic diseases outside the system
      rhs <- paste(c("time_point * PF", model_specs[[model_name]], i), collapse = " + ")
      ff <- as.formula(paste("total_disease_count_cum ~", rhs, "+ (1 + time_point | ID)"))
      model_PF <- glmmTMB(ff, data = ddb, family = gaussian(),
                          control = glmmTMBControl(parallel = 4,
                                                   optCtrl = list(iter.max = 1e5, eval.max = 1e5)))
      ss <- summary(model_PF)$coefficients$cond
      res_coef[[i]] <- ss
      
      # Fixed-effect predictions
      newdata <- expand.grid(time_point = 0:17, PF = levels(ddb$PF))
      newdata$PF <- factor(newdata$PF, levels = levels(ddb$PF))
      vars <- switch(model_name,
                     allmodel = c("Age", "Gender", "BMI", "Alcohol", "Smoke", "Race1", "Edu", "TDI", "Insomnia"),
                     crude = character(0),
                     adjusted2 = c("Age", "Gender", "Race1", "Edu", "TDI")
      )
      for (x in vars) {
        if (x %in% c("Age", "BMI", "TDI")) {
          newdata[[x]] <- median(ddb[[x]], na.rm = TRUE)
        } else {
          value <- names(sort(table(ddb[[x]]), decreasing = TRUE))[1]
          newdata[[x]] <- factor(value, levels = levels(ddb[[x]]))
        }
      }
      newdata[[i]] <- median(ddb[[i]], na.rm = TRUE)
      
      ff_pred <- as.formula(paste("~", rhs))
      X <- model.matrix(ff_pred, data = newdata)
      beta <- fixef(model_PF)$cond
      V <- vcov(model_PF)$cond
      stopifnot(identical(colnames(X), names(beta)), nrow(X) == 54L)
      newdata$predicted <- as.vector(X %*% beta)
      newdata$se <- sqrt(diag(X %*% V %*% t(X)))
      newdata$lower95 <- newdata$predicted - 1.96 * newdata$se
      newdata$upper95 <- newdata$predicted + 1.96 * newdata$se
      res_predict[[i]] <- newdata
      rm(model_PF, ddb)
    }
    
    prefix <- paste("PF.Chapter.Driven", model_name, sep = ".")
    saveRDS(res_coef, file.path(output_dir, paste(prefix, "coef", population, "rds", sep = ".")))
    saveRDS(res_predict, file.path(output_dir, paste(prefix, "predata", population, "rds", sep = ".")))
  }
}
