

# ===============================================================================
# Cox models
# Yaqi Huang, 2026
# ===============================================================================

library(survival)

# Load data
data_dir <- "data"
output_dir <- file.path("results", "cox")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dd <- readRDS(file.path(data_dir, "PF.Incident.disease.dat.rds"))
cova <- as.data.frame(readRDS(file.path(data_dir, "cova.rds")))
PF <- as.data.frame(readRDS(file.path(data_dir, "PF.rds")))
ttt <- as.data.frame(readRDS(file.path(data_dir, "PF.LLM.Cum.disease.rds")))
case <- read.csv(file.path(data_dir, "PF.Table.Incident.Prevalent.disease.dat.csv"))

# Baseline covariates
PF_sel <- PF[, c("eid", "PF")]
names(PF_sel)[1] <- "ID"
PF_sel$ID <- as.character(PF_sel$ID)
ids <- PF_sel$ID

cova <- cova[match(ids, cova$id), ]
names(cova)[names(cova) == "id"] <- "ID"
cova$ID <- as.character(cova$ID)

miscat <- c("Alcohol", "Smoke", "Edu", "Insomnia")
for (x in miscat) {
  if (!is.factor(cova[[x]])) cova[[x]] <- factor(cova[[x]])
  levels(cova[[x]]) <- union(levels(cova[[x]]), "Missing")
  cova[[x]][is.na(cova[[x]])] <- "Missing"
}
cova$TDI[is.na(cova$TDI)] <- mean(cova$TDI, na.rm = TRUE)

ddb <- merge(PF_sel, cova, by = "ID")
ddb$PF <- factor(ddb$PF, levels = c("Robust", "Prefrail", "Frail"))

dd <- as.data.frame(dd)
disease_name <- names(dd)[seq_len(ncol(dd) / 2)]

ttt <- unique(ttt[, c("ID", "base_count")])
base_count <- ttt$base_count[match(ddb$ID, ttt$ID)]

# Cox regression by baseline disease count
for (population in c("Healthy", "All", "Single", "Multi")) {
  ddb_sel <- switch(population,
                    Healthy = ddb[which(base_count == 0), ],
                    All = ddb,
                    Single = ddb[which(base_count == 1), ],
                    Multi = ddb[which(base_count >= 2), ]
  )
  idx <- match(ddb_sel$ID, rownames(dd))
  oo <- vector("list", length(disease_name))
  names(oo) <- disease_name
  
  for (i in disease_name) {
    ddb_sel$time <- dd[[paste0("time_", i)]][idx]
    ddb_sel$status <- dd[[i]][idx]
    
    cox <- coxph(Surv(time, status) ~ Age + Gender + Race1 + Edu + TDI +
                   BMI + Alcohol + Smoke + Insomnia + PF,
                 data = ddb_sel, ties = "efron", na.action = na.omit)
    ss <- summary(cox)
    ii <- c("PFPrefrail", "PFFrail")
    ci <- ss$conf.int[ii, c("exp(coef)", "lower .95", "upper .95")]
    
    oo[[i]] <- data.frame(
      disease = i,
      Situation = c("Prefrail", "Frail"),
      HR = sprintf("%.3f (%.3f-%.3f)", ci[, 1], ci[, 2], ci[, 3]),
      Pvalue = ss$coefficients[ii, "Pr(>|z|)"],
      row.names = NULL
    )
  }
  
  oo2 <- do.call(rbind, oo)
  rownames(oo2) <- NULL
  names(oo2)[3] <- "HR (95%CI)"
  case_sel <- case[match(oo2$disease, case$Disease_code), , drop = FALSE]
  oo2$case <- case_sel$case
  
  # Bonferroni correction across 536 diseases for each frailty contrast
  oo2$p_bonferroni <- ave(oo2$Pvalue, oo2$Situation, FUN = function(p) {
    p.adjust(p, method = "bonferroni", n = 536L)
  })
  
  cols <- c("disease", "case", "Situation", "HR (95%CI)",
            "Pvalue", "p_bonferroni")
  oo3 <- oo2[order(oo2$case, decreasing = TRUE), cols]
  write.csv(oo3, file.path(output_dir, paste0(population, ".Cox.PF.csv")))
}

