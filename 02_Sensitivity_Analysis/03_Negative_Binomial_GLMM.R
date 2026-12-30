

# ===============================================================================
#### Sensitivity analysis: negative binomial mixed models for incident disease counts
# Yaqi Huang, 2026
# ===============================================================================

library(data.table)
library(dplyr)
library(glmmTMB)

data_dir <- "data"
output_dir <- file.path("results", "sensitivity", "Alternative")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dd <- as.data.table(readRDS(file.path(data_dir, "Joint.PF.LLM.Cum.disease.rds")))
cova_raw <- as.data.frame(readRDS(file.path(data_dir, "cova.rds")))
PF <- as.data.frame(readRDS(file.path(data_dir, "PF.rds")))

# Person-years in each follow-up interval
setorder(dd, ID, time_point)
dd[, person_years := time_point - shift(time_point, fill = 0), by = ID]

for (population in c("N0", "All", "N2", "N1")) {
  dd_sel <- switch(population,
                   N0 = dd[base_count == 0],
                   All = dd,
                   N2 = dd[base_count >= 2],
                   N1 = dd[base_count == 1]
  )
  dd_sel <- dd_sel[, .(ID, time_point, disease_count_timepoint, person_years)]
  dd_sel$ID <- as.character(dd_sel$ID)
  ids <- unique(dd_sel$ID)
  
  PF_sel <- PF[match(ids, PF$eid), c("eid", "PF")]
  names(PF_sel)[1] <- "ID"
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
  ddb$PF <- factor(ddb$PF, levels = c("Robust", "Prefrail", "Frail"))
  
  model_PF_NB_incident <- glmmTMB(
    disease_count_timepoint ~ PF + time_point +
      Age + Gender + Race1 + Edu + TDI +
      BMI + Alcohol + Smoke + Insomnia +
      (1 | ID) +
      offset(log(person_years)),
    data = ddb,
    family = nbinom2(link = "log"),
    control = glmmTMBControl(parallel = 4)
  )
  ss <- summary(model_PF_NB_incident)$coefficients$cond
  saveRDS(ss, file.path(output_dir, paste0("PF.allmodel.coef.", population, ".rds")))
}
