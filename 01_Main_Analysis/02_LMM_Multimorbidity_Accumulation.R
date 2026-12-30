
# ===============================================================================
# Linear mixed-effects models
# Yaqi Huang, 2026
# ===============================================================================

library(dplyr)
library(glmmTMB)

# Load data
data_dir <- "data"
output_dir <- file.path("results", "lmm")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dd <- readRDS(file.path(data_dir, "PF.LLM.Cum.disease.rds"))
cova <- readRDS(file.path(data_dir, "cova.rds"))
PF <- readRDS(file.path(data_dir, "PF.rds"))

# Prepare each baseline disease burden subgroup independently.
prepare_data <- function(dd_sel, cova, PF) {
  ids <- unique(dd_sel$ID)
  PF_sel <- PF[match(ids, PF$eid), ]
  
  dd_sel <- dd_sel[, c("ID", "time_point", "total_disease_count_cum")]
  PF_sel <- PF_sel[, c("eid", "PF")]
  colnames(PF_sel)[1] <- "ID"
  PF_sel$ID <- as.character(PF_sel$ID)
  
  cova <- cova[match(ids, cova$id), ]
  miscat <- c("Alcohol", "Smoke", "Edu", "Insomnia")
  for (x in miscat) {
    levels(cova[[x]]) <- c(levels(cova[[x]]), "Missing")
    cova[[x]][is.na(cova[[x]])] <- "Missing"
  }
  cova$TDI[is.na(cova$TDI)] <- mean(cova$TDI, na.rm = TRUE)
  colnames(cova)[1] <- "ID"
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
  ddb
}

# Participant-specific random intercepts and slopes.
model_specs <- list(
  allmodel = list(
    formula = total_disease_count_cum ~ time_point * PF +
      Age + Gender + Race1 + Edu + TDI + BMI + Alcohol + Smoke + Insomnia +
      (1 + time_point | ID),
    fixed = ~ time_point * PF + Age + Gender + Race1 + Edu + TDI +
      BMI + Alcohol + Smoke + Insomnia,
    continuous = c("Age", "BMI", "TDI"),
    categorical = c("Gender", "Alcohol", "Smoke", "Race1", "Edu", "Insomnia"),
    prediction_order = c("Age", "Gender", "BMI", "Alcohol", "Smoke", "Race1", "Edu", "TDI", "Insomnia")
  ),
  crudemodel = list(
    formula = total_disease_count_cum ~ time_point * PF + (1 + time_point | ID),
    fixed = ~ time_point * PF,
    continuous = character(0), categorical = character(0),
    prediction_order = character(0)
  ),
  adjust2 = list(
    formula = total_disease_count_cum ~ time_point * PF +
      Age + Gender + Race1 + Edu + TDI + (1 + time_point | ID),
    fixed = ~ time_point * PF + Age + Gender + Race1 + Edu + TDI,
    continuous = c("Age", "TDI"),
    categorical = c("Gender", "Race1", "Edu"),
    prediction_order = c("Age", "Gender", "Race1", "Edu", "TDI")
  )
)

# Fixed-effect predictions.
predict_trajectory <- function(model, ddb, spec) {
  grid <- list(time_point = seq(0, 17, by = 1),
               PF = c("Robust", "Prefrail", "Frail"))
  for (x in spec$prediction_order) {
    if (x %in% spec$continuous) {
      grid[[x]] <- median(ddb[[x]], na.rm = TRUE)
    } else {
      grid[[x]] <- names(sort(table(ddb[[x]]), decreasing = TRUE))[1]
    }
  }
  newdata <- expand.grid(grid)
  for (x in c("PF", spec$categorical)) {
    newdata[[x]] <- factor(newdata[[x]], levels = levels(ddb[[x]]))
  }
  
  X <- model.matrix(spec$fixed, data = newdata)
  beta <- fixef(model)$cond
  V <- vcov(model)$cond
  
  # Check
  stopifnot(identical(colnames(X), names(beta)),
            identical(rownames(V), names(beta)),
            identical(colnames(V), names(beta)))
  newdata$predicted <- as.vector(X %*% beta)
  newdata$se <- sqrt(diag(X %*% V %*% t(X)))
  newdata$lower95 <- newdata$predicted - 1.96 * newdata$se
  newdata$upper95 <- newdata$predicted + 1.96 * newdata$se
  newdata
}

# Fit the model.
fit_and_save <- function(ddb, spec, model_name, population) {
  model <- glmmTMB(
    spec$formula, data = ddb, family = gaussian(),
    control = glmmTMBControl(parallel = 4,
                             optCtrl = list(iter.max = 1e5, eval.max = 1e5))
  )
  ss <- summary(model)$coefficients$cond
  newdata <- predict_trajectory(model, ddb, spec)
  
  output_file <- function(type) {
    file.path(output_dir, paste("PF", model_name, type, population, "rds", sep = "."))
  }
  saveRDS(newdata, output_file("predata"))
  saveRDS(ss, output_file("coef"))
  #saveRDS(model, output_file("model"))
  invisible(NULL)
}

# Run all three models for each of the four populations.
for (population in c("N0", "N1", "N2", "All")) {
  dd_sel <- switch(population,
                   N0 = dd[dd$base_count == 0, ],
                   N1 = dd[dd$base_count == 1, ],
                   N2 = dd[dd$base_count >= 2, ],
                   All = dd
  )
  ddb <- prepare_data(dd_sel, cova, PF)
  message("Population: ", population, "; participants: ", length(unique(ddb$ID)))
  for (model_name in names(model_specs)) {
    message("Fitting ", model_name, " for ", population)
    fit_and_save(ddb, model_specs[[model_name]], model_name, population)
  }
  rm(dd_sel, ddb)
}
