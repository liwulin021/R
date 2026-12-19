# =====================================================================
# 05_rcs_subgroup.R -- 限制性立方样条(RCS)剂量反应 + 探索性亚组分析
# 输出: output/tables/rcs.csv, subgroup.csv, rcs_data.csv
# =====================================================================
cat("\n===== 05 RCS 与亚组分析 =====\n")
A <- readRDS(file.path(OUT_DIR, "prep.rds"))
ana <- A$ana; imp <- A$imp

# ---- RCS：knots 在 5/35/65/95 百分位，参考 = 中位数 ----
kn <- quantile(ana$RAR, c(.05,.35,.65,.95)); ref <- median(ana$RAR)
cat("RCS knots:", paste(round(kn,2), collapse=", "), "| 参考:", round(ref,2), "\n")
rcs_rows <- list(); rcs_curves <- list()
for (nm in names(OUTCOMES)) {
  o <- OUTCOMES[[nm]]
  cc <- ana[complete.cases(ana[, unique(c("RAR",o$t,o$e,COVS))]), ]
  f <- as.formula(paste0("Surv(",o$t,",",o$e,") ~ ns(RAR, knots=c(",
       paste(round(as.numeric(kn),2), collapse=","), "), Boundary.knots=c(",
       round(min(ana$RAR),2),",",round(max(ana$RAR),2),")) + ", paste(COVS, collapse="+")))
  fit <- coxph(f, data=cc)
  # Wald 整体/非线性检验
  an <- anova(fit)
  p_overall <- an$Pr[1]; p_nonlin <- an$Pr[2]
  rcs_rows[[length(rcs_rows)+1]] <- data.frame(outcome=o$lab,
    p_overall=p_overall, p_nonlinear=p_nonlin)
  # 曲线（delta 法，含参考点协方差）
  ng <- data.frame(RAR=seq(quantile(ana$RAR,.02), quantile(ana$RAR,.98), length.out=150))
  for (cn in COVS) ng[[cn]] <- median(cc[[cn]], na.rm=TRUE)
  rd <- ng; rd$RAR <- ref
  Xn <- model.matrix(delete.response(terms(f)), ng)
  Xr <- model.matrix(delete.response(terms(f)), rd)
  keep <- colnames(Xn) != "(Intercept)"; Xn <- Xn[,keep,drop=FALSE]; Xr <- Xr[,keep,drop=FALSE]
  Dm <- Xn - Xr
  lp <- as.numeric(Dm %*% coef(fit))
  se <- sqrt(pmax(rowSums((Dm %*% vcov(fit))*Dm), 0))
  rcs_curves[[nm]] <- data.frame(RAR=ng$RAR, HR=exp(lp), lo=exp(lp-1.96*se),
    hi=exp(lp+1.96*se), outcome=o$lab)
}
rcs_tab <- do.call(rbind, rcs_rows)
rcs_df <- do.call(rbind, rcs_curves)
write.csv(rcs_tab, file.path(TAB_DIR,"rcs.csv"), row.names=FALSE)
write.csv(rcs_df, file.path(TAB_DIR,"rcs_data.csv"), row.names=FALSE)
cat("RCS 检验:\n"); print(transform(rcs_tab, p_overall=signif(p_overall,3), p_nonlinear=signif(p_nonlinear,3)))

# ---- 亚组：按预设亚组分层估计 RAR 效应并检验交互 ----
sub_vars <- c("male","DM","renal_disease","hypertension","respiratory_failure",
              "shock","old_mi","coronary_heart_disease","anemia","hypoxemia")
sublabels <- c(male="Sex", DM="Diabetes", renal_disease="Renal disease",
  hypertension="Hypertension", respiratory_failure="Respiratory failure",
  shock="Shock", old_mi="Old MI", coronary_heart_disease="Coronary heart disease",
  anemia="Anemia", hypoxemia="Hypoxemia")
lvl <- list(male=c(Female=0,Male=1))
for (v in setdiff(sub_vars,"male")) lvl[[v]] <- c(No=0, Yes=1)

sub_rows <- list()
for (nm in names(OUTCOMES)) {
  o <- OUTCOMES[[nm]]
  for (v in sub_vars) {
    f_int <- coxph(as.formula(paste0("Surv(",o$t,",",o$e,") ~ RAR*",v," + ",
                    paste(setdiff(COVS,v), collapse="+"))), data=ana)
    pi <- summary(f_int)$coefficients[paste0("RAR:",v),"Pr(>|z|)"]
    for (L in names(lvl[[v]])) {
      sub <- ana[ana[[v]]==lvl[[v]][L], ]
      cc <- sub[complete.cases(sub[, unique(c("RAR",o$t,o$e,setdiff(COVS,v)))]), ]
      fi <- coxph(as.formula(paste0("Surv(",o$t,",",o$e,") ~ RAR + ",
                   paste(setdiff(COVS,v), collapse="+"))), data=cc)
      sub_rows[[length(sub_rows)+1]] <- data.frame(outcome=o$lab, subgroup=sublabels[[v]],
        level=L, n=nrow(cc), HR=exp(coef(fi)[1]), lo=exp(confint(fi)[1,1]),
        hi=exp(confint(fi)[1,2]), p_interaction=pi)
    }
  }
}
sub_tab <- do.call(rbind, sub_rows)
write.csv(sub_tab, file.path(TAB_DIR,"subgroup.csv"), row.names=FALSE)
cat("亚组行数:", nrow(sub_tab), "\n")
cat("已保存 output/tables/\n")
