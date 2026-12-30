

# ===============================================================================
#### Sensitivity analysis: physical frailty components and incident chronic diseases
# Yaqi Huang, 2026
# ===============================================================================

library(survival)

data_dir <- "data"
output_dir <- file.path("results", "sensitivity", "Domain", "Cox")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dd <- as.data.frame(readRDS(file.path(data_dir, "PF.Incident.disease.dat.rds")))
PFdat <- as.data.frame(readRDS(file.path(data_dir, "PF.rds")))
cova <- as.data.frame(readRDS(file.path(data_dir, "cova.rds")))
ttt <- readRDS(file.path(data_dir, "PF.LLM.Cum.disease.rds"))
case <- read.csv(file.path(data_dir, "PF.Table.Incident.Prevalent.disease.dat.csv"))

disease_name <- names(dd)[seq_len(ncol(dd) / 2)]
ids_zero <- unique(ttt$ID[ttt$base_count == 0])
ids_single <- unique(ttt$ID[ttt$base_count == 1])
ids_multi <- unique(ttt$ID[ttt$base_count >= 2])

cova <- cova[match(PFdat$eid, cova$id), ]
miscat <- c("Alcohol", "Smoke", "Edu", "Insomnia")
for (x in miscat) {
  levels(cova[[x]]) <- union(levels(cova[[x]]), "Missing")
  cova[[x]][is.na(cova[[x]])] <- "Missing"
}
cova$TDI[is.na(cova$TDI)] <- mean(cova$TDI, na.rm = TRUE)
names(cova)[names(cova) == "id"] <- "ID"
cova$ID <- as.character(cova$ID)

run_domain_cox <- function(domain) {
  PF_sel <- PFdat[, c("eid", domain)]
  names(PF_sel) <- c("ID", "PF")
  PF_sel$ID <- as.character(PF_sel$ID)
  ddb <- merge(PF_sel, cova, by = "ID")
  ddb$PF <- factor(ddb$PF, levels = c(0, 1), labels = c("Absent", "Present"))
  
  groups <- c("Healthy", "All", "Single", "Multi")
  for (g in groups) {
    ddb_sel <- switch(g,
                      Healthy = ddb[ddb$ID %in% ids_zero, ],
                      All = ddb,
                      Single = ddb[ddb$ID %in% ids_single, ],
                      Multi = ddb[ddb$ID %in% ids_multi, ]
    )
    idx <- match(ddb_sel$ID, rownames(dd))
    oo <- matrix(NA_real_, ncol = 5, nrow = length(disease_name))
    
    for (k in seq_along(disease_name)) {
      i <- disease_name[k]
      ddb_sel$time <- dd[[paste0("time_", i)]][idx]
      ddb_sel$status <- dd[[i]][idx]
      cox <- coxph(Surv(time, status) ~ Age + Gender + Race1 + Edu + TDI +
                     BMI + Alcohol + Smoke + Insomnia + PF, data = ddb_sel)
      ss3 <- summary(cox)
      oo[k, ] <- c(ss3$conf.int["PFPresent", c(1, 3, 4)],
                   ss3$coefficients["PFPresent", 5], cox$nevent)
    }
    
    oo2 <- as.data.frame(oo)
    names(oo2) <- c("HR", "Lower", "Upper", "Pvalue", "case")
    oo2$disease <- disease_name
    oo2$Chapter <- case$Chapter[match(oo2$disease, case$Disease_code)]
    oo2$Domain <- domain
    oo2$Situation <- "Present"
    oo2[["HR (95%CI)"]] <- sprintf("%.3f (%.3f-%.3f)", oo2$HR, oo2$Lower, oo2$Upper)
    
    # Adjust across diseases within each component and population.
    oo2$p_bonferroni <- p.adjust(oo2$Pvalue, method = "bonferroni")
    oo2$p_fdr <- p.adjust(oo2$Pvalue, method = "BH")
    oo3 <- oo2[order(oo2$case, decreasing = TRUE), ]
    write.csv(oo3, file.path(output_dir, paste0(domain, ".", g, ".Cox.PF.csv")),
              row.names = FALSE)
  }
}

run_domain_cox("weight")
run_domain_cox("exhaustion")
run_domain_cox("gate")
run_domain_cox("grip")
run_domain_cox("activity")
