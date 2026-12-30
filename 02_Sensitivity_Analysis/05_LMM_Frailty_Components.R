

# ===============================================================================
#### Sensitivity analysis: physical frailty components and multimorbidity accumulation
# Yaqi Huang, 2026
# ===============================================================================

library(dplyr)
library(glmmTMB)

data_dir <- "data"
output_dir <- file.path("results", "sensitivity", "Domain", "LMM")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dd <- as.data.frame(readRDS(file.path(data_dir, "PF.LLM.Cum.disease.rds")))
cova_raw <- as.data.frame(readRDS(file.path(data_dir, "cova.rds")))
PF <- as.data.frame(readRDS(file.path(data_dir, "PF.rds")))

model_specs <- list(
  allmodel = total_disease_count_cum ~ time_point * PF +
    Age + Gender + Race1 + Edu + TDI + BMI + Alcohol + Smoke + Insomnia +
    (1 + time_point | ID),
  crudemodel = total_disease_count_cum ~ time_point * PF + (1 + time_point | ID),
  adjust2 = total_disease_count_cum ~ time_point * PF +
    Age + Gender + Race1 + Edu + TDI + (1 + time_point | ID)
)

run_domain_LMM <- function(domain) {
  for (population in c("N0", "N1", "N2", "All")) {
    dd_sel <- switch(population,
                     N0 = dd[dd$base_count == 0, ],
                     N1 = dd[dd$base_count == 1, ],
                     N2 = dd[dd$base_count >= 2, ],
                     All = dd
    )
    dd_sel <- dd_sel[, c("ID", "time_point", "total_disease_count_cum")]
    dd_sel$ID <- as.character(dd_sel$ID)
    ids <- unique(dd_sel$ID)
    PF_sel <- PF[match(ids, PF$eid), c("eid", domain)]
    names(PF_sel) <- c("ID", "PF")
    PF_sel$ID <- as.character(PF_sel$ID)
    
    cova <- cova_raw[match(ids, cova_raw$id), ]
    miscat <- c("Alcohol", "Smoke", "Edu", "Insomnia")
    for (x in miscat) {
      levels(cova[[x]]) <- union(levels(cova[[x]]), "Missing")
      cova[[x]][is.na(cova[[x]])] <- "Missing"
    }
    cova$TDI[is.na(cova$TDI)] <- mean(cova$TDI, na.rm = TRUE)
    names(cova)[names(cova) == "id"] <- "ID"
    cova$ID <- as.character(cova$ID)
    
    ddb <- dd_sel %>%
      left_join(PF_sel, by = "ID") %>%
      left_join(cova, by = "ID")
    ddb <- na.omit(ddb)
    ddb$Alcohol <- factor(ddb$Alcohol, levels = c("0", "1", "Missing"),
                          labels = c("Never", "Ever", "Missing"))
    ddb$Smoke <- factor(ddb$Smoke, levels = c("0", "1", "Missing"),
                        labels = c("Never", "Ever", "Missing"))
    ddb$Edu <- factor(ddb$Edu, levels = c("Less", "HS", "Colloge", "Missing"))
    ddb$PF <- factor(ddb$PF, levels = c(0, 1), labels = c("Absent", "Present"))
    
    for (model_name in names(model_specs)) {
      model_PF <- glmmTMB(
        model_specs[[model_name]], data = ddb, family = gaussian(),
        control = glmmTMBControl(parallel = 4,
                                 optCtrl = list(iter.max = 1e5, eval.max = 1e5))
      )
      ss <- summary(model_PF)$coefficients$cond
      file_name <- paste("PF", model_name, "coef", domain, population, "rds", sep = ".")
      saveRDS(ss, file.path(output_dir, file_name))
      rm(model_PF)
    }
  }
}

run_domain_LMM("weight")
run_domain_LMM("exhaustion")
run_domain_LMM("gate")
run_domain_LMM("grip")
run_domain_LMM("activity")
