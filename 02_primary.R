# =====================================================================
# 02_primary.R -- 主分析：MICE+Rubin 合并的 Cox 模型（连续 RAR 与四分位）
# 含 PH 诊断、log-rank、成分比较（AIC/C-index）
# 输出: output/tables/primary_results.csv
# =====================================================================
cat("\n===== 02 主分析 Cox 模型 =====\n")
A <- readRDS(file.path(OUT_DIR, "prep.rds"))
ana <- A$ana; imp <- A$imp

# Rubin 合并 Cox：对每个插补集拟合后 pool
fit_pooled <- function(formula) {
  fits <- lapply(seq_len(imp$m), function(i)
    coxph(formula, data = complete(imp, i)))
  class(fits) <- c("mira", "list")
  as.data.frame(summary(pool(fits), exponentiate = TRUE, conf.int = TRUE))
}
mk_formula <- function(expo, tt, ee)
  as.formula(paste0("Surv(", tt, ", ", ee, ") ~ ", expo, " + ", paste(COVS, collapse=" + ")))

rows <- list()
for (nm in names(OUTCOMES)) {
  o <- OUTCOMES[[nm]]
  fc <- fit_pooled(mk_formula("RAR", o$t, o$e))
  r <- fc[fc$term == "RAR", ]
  rows[[length(rows)+1]] <- data.frame(outcome=o$lab, model="continuous RAR (per unit)",
    term="RAR", HR=r$estimate, lo=r$conf.low, hi=r$conf.high, p=r$p.value)
  fq <- fit_pooled(as.formula(paste0("Surv(", o$t, ", ", o$e, ") ~ Q2+Q3+Q4 + ", paste(COVS, collapse=" + "))))
  for (q in c("Q2","Q3","Q4")) {
    r <- fq[fq$term == q, ]
    rows[[length(rows)+1]] <- data.frame(outcome=o$lab, model="quartile",
      term=paste0(q," vs Q1"), HR=r$estimate, lo=r$conf.low, hi=r$conf.high, p=r$p.value)
  }
}
primary <- do.call(rbind, rows)
write.csv(primary, file.path(TAB_DIR,"primary_results.csv"), row.names=FALSE)
cat("主分析结果（MICE m=5 + Rubin）:\n")
print(transform(primary, HR=round(HR,3), lo=round(lo,3), hi=round(hi,3), p=signif(p,3)))

# ---- PH 诊断：Schoenfeld 残差（complete case, rank transform）----
ph_rows <- list()
for (nm in names(OUTCOMES)) {
  o <- OUTCOMES[[nm]]
  cc <- ana[complete.cases(ana[, unique(c("RAR",o$t,o$e,COVS))]), ]
  fit <- coxph(mk_formula("RAR", o$t, o$e), data=cc)
  z <- cox.zph(fit, transform="rank")
  ph_rows[[length(ph_rows)+1]] <- data.frame(outcome=o$lab, variable="RAR",
    p=z$table["RAR","p"])
  ph_rows[[length(ph_rows)+1]] <- data.frame(outcome=o$lab, variable="GLOBAL",
    p=z$table["GLOBAL","p"])
}
ph <- do.call(rbind, ph_rows)
write.csv(ph, file.path(TAB_DIR,"ph_diagnostics.csv"), row.names=FALSE)
cat("\nPH 诊断 (RAR 变量 / 全局):\n"); print(transform(ph, p=round(p,3)))

# ---- log-rank（四组间）----
lr <- sapply(names(OUTCOMES), function(nm) {
  o <- OUTCOMES[[nm]]
  s <- survdiff(as.formula(paste0("Surv(",o$t,",",o$e,") ~ RARQ")), data=ana)
  c(chisq=s$chisq, p=1-pchisq(s$chisq, length(s$n)-1))
})
lr_tab <- as.data.frame(t(lr)); lr_tab$outcome <- sapply(names(OUTCOMES), function(nm) OUTCOMES[[nm]]$lab)
write.csv(lr_tab, file.path(TAB_DIR,"logrank.csv"), row.names=FALSE)
cat("\nlog-rank:\n"); print(transform(lr_tab, chisq=round(chisq,1), p=signif(p,3)))

# ---- 成分比较 AIC / C-index（28天）----
o <- OUTCOMES$primary28
comp <- list()
for (ex in list("rdw","albumin",c("rdw","albumin"),"RAR")) {
  dtmp <- ana[, unique(c(ex,o$t,o$e))]
  cc <- dtmp[complete.cases(dtmp), ]
  f <- coxph(as.formula(paste0("Surv(",o$t,",",o$e,") ~ ", paste(ex, collapse=" + "))), data=cc)
  comp[[paste(ex, collapse="_")]] <- data.frame(model=paste(ex, collapse=" + "),
    AIC=AIC(f), Cindex=as.numeric(summary(f)$concordance[1]))
}
comp_tab <- do.call(rbind, comp)
write.csv(comp_tab, file.path(TAB_DIR,"component_comparison.csv"), row.names=FALSE)
cat("\n成分比较:\n"); print(transform(comp_tab, AIC=round(AIC,1), Cindex=round(Cindex,3)))

saveRDS(list(primary=primary, ph=ph, lr=lr_tab, comp=comp_tab),
        file.path(OUT_DIR,"primary_objects.rds"))
