# =====================================================================
# 04_sensitivity.R -- 敏感性分析：Winsorize、固定时点 logistic、IPW 选择加权
# 输出: output/tables/sensitivity.csv
# =====================================================================
cat("\n===== 04 敏感性分析 =====\n")
A <- readRDS(file.path(OUT_DIR, "prep.rds"))
ana <- A$ana; imp <- A$imp

rubin <- function(est, var) {
  m <- length(est); q <- mean(est); U <- mean(var); B <- stats::var(est)
  if (is.na(B) || B <= 0) { se <- sqrt(U); df <- Inf; p <- 2*pnorm(-abs(q/se)) }
  else { se <- sqrt(U + (1+1/m)*B); df <- (m-1)*(1 + U/((1+1/m)*B))^2; p <- 2*pt(-abs(q/se), df) }
  c(est=q, lo=q-qt(.975,df)*se, hi=q+qt(.975,df)*se, p=p)
}

# ---- (1) Winsorize RAR 于 1%/99% 后重拟合主模型 ----
wq <- quantile(ana$RAR, c(.01,.99))
cat(sprintf("Winsorize 阈值: %.2f / %.2f\n", wq[1], wq[2]))
wins_rows <- list()
for (nm in names(OUTCOMES)) {
  o <- OUTCOMES[[nm]]
  for (expo in c("RAR","Q4")) {
    est <- var_ <- numeric(0)
    cols <- if (expo=="RAR") "RAR" else c("Q4","Q3","Q2")
    for (i in seq_len(imp$m)) {
      d <- complete(imp, i)
      d$RAR <- pmin(pmax(d$RAR, wq[1]), wq[2])
      f <- coxph(as.formula(paste0("Surv(",o$t,",",o$e,") ~ ", paste(c(cols,COVS), collapse="+"))), data=d)
      est <- c(est, coef(f)[expo]); var_ <- c(var_, vcov(f)[expo,expo])
    }
    r <- rubin(est, var_)
    wins_rows[[length(wins_rows)+1]] <- data.frame(analysis="Winsorize 1/99", outcome=o$lab,
      term=ifelse(expo=="RAR","RAR per unit","Q4 vs Q1"),
      HR=exp(r["est"]), lo=exp(r["lo"]), hi=exp(r["hi"]), p=r["p"])
  }
}
wins_tab <- do.call(rbind, wins_rows)

# ---- (2) 固定时点 28 天 logistic（不依赖 PH 假定）----
set.seed(SEED)
logi <- list()
for (expo in c("RAR","Q4")) {
  rhs <- if (expo=="RAR") "RAR" else c("Q4","Q3","Q2")
  f <- glm(as.formula(paste0("status_28d ~ ", paste(c(rhs,COVS), collapse="+"))),
           data=ana, family=binomial,
           control=glm.control(maxit=50))
  s <- summary(f)$coefficients
  k <- if (expo=="RAR") "RAR" else "Q4"
  logi[[length(logi)+1]] <- data.frame(analysis="Fixed-horizon logistic 28d",
    outcome="28-day mortality",
    term=ifelse(expo=="RAR","RAR per unit","Q4 vs Q1"),
    OR=exp(s[k,"Estimate"]), lo=exp(s[k,"Estimate"]-1.96*s[k,"Std. Error"]),
    hi=exp(s[k,"Estimate"]+1.96*s[k,"Std. Error"]), p=s[k,"Pr(>|z|)"])
}
logi_tab <- do.call(rbind, logi)

# ---- (3) IPW 选择加权 Cox（robust SE）----
raw <- read_csv(F_RAW, show_col_types=FALSE)
raw <- raw[!duplicated(raw$stay_id), ]
raw$included <- as.integer(raw$stay_id %in% ana$stay_id)
cat(sprintf("全队列 %d, 纳入 %d\n", nrow(raw), sum(raw$included)))
sel <- c("admission_age","sofa","charlson_comorbidity_index","hemoglobin",
  "creatinine","bun","wbc","platelet","lactate_first","heart_rate","sbp",
  "resp_rate","temperature","spo2","diabetes_with_cc","hypertension",
  "renal_disease","coronary_heart_disease","af","old_mi","respiratory_failure",
  "severe_liver_disease","invasivevent","crrt_use","shock")
dsel <- raw[, c("included","gender",sel)]
dsel$male <- as.integer(dsel$gender=="M"); dsel$gender <- NULL
dsel$invasivevent[is.na(dsel$invasivevent)] <- 0
for (v in setdiff(names(dsel), c("included","male","invasivevent")))
  if (any(is.na(dsel[[v]]))) dsel[[v]][is.na(dsel[[v]])] <- median(dsel[[v]], na.rm=TRUE)
xvars <- c("male", sel)
m_sel <- glm(as.formula(paste("included ~", paste(xvars, collapse="+"))), data=dsel, family=binomial)
p <- fitted(m_sel)[dsel$included==1]
w <- 1/p
wq2 <- quantile(w, c(.01,.99)); wtr <- pmin(pmax(w, wq2[1]), wq2[2])
cat(sprintf("权重截断后最大 %.2f, 有效样本量 %.0f\n", max(wtr), sum(wtr)^2/sum(wtr^2)))
# 权重按行序对齐：mice complete() 保留原始行序，ana 与选择模型纳入者同一批 652 人
# （选择模型 raw 已按 stay_id 与 ana 集合一致；wtr 的顺序 = included==1 的 raw 行序，
#  为稳妥起见按 stay_id 重排为 ana 的行序）
inc_ids <- raw$stay_id[raw$included == 1]
w_byid <- setNames(wtr, as.character(inc_ids))
w_ordered <- unname(w_byid[as.character(ana$stay_id)])
stopifnot(length(w_ordered)==nrow(ana), !any(is.na(w_ordered)))
ipw_rows <- list()
for (expo in c("RAR","Q4")) {
  est <- var_ <- numeric(0)
  cols <- if (expo=="RAR") "RAR" else c("Q4","Q3","Q2")
  for (i in seq_len(imp$m)) {
    dd <- complete(imp, i)
    ww <- w_ordered   # complete() 保序，与 ana 行序一致
    stopifnot(length(ww)==nrow(dd))
    f <- coxph(as.formula(paste0("Surv(t28,e28) ~ ", paste(c(cols,COVS), collapse="+"))),
               data=dd, weights=ww, robust=TRUE)
    est <- c(est, coef(f)[expo]); var_ <- c(var_, vcov(f)[expo,expo])
  }
  r <- rubin(est, var_)
  ipw_rows[[length(ipw_rows)+1]] <- data.frame(analysis="IPW (truncated 1/99, robust SE)",
    outcome="28-day mortality", term=ifelse(expo=="RAR","RAR per unit","Q4 vs Q1"),
    HR=exp(r["est"]), lo=exp(r["lo"]), hi=exp(r["hi"]), p=r["p"])
}
ipw_tab <- do.call(rbind, ipw_rows)

# ---- 汇总 ----
# 统一列：analysis, outcome, term, HR, lo, hi, p （logistic 的 OR 也放入 HR 列并注明）
logi_tab$HR <- logi_tab$OR; logi_tab$OR <- NULL
all_sens <- rbind(wins_tab, logi_tab, ipw_tab)
write.csv(all_sens, file.path(TAB_DIR,"sensitivity.csv"), row.names=FALSE)
cat("\n敏感性分析汇总:\n")
print(transform(all_sens, HR=round(HR,3), lo=round(lo,3), hi=round(hi,3), p=signif(p,3)))
cat("\n已保存 output/tables/sensitivity.csv\n")
