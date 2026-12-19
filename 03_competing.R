# =====================================================================
# 03_competing.R -- 竞争风险：Gray's test、Aalen-Johansen CIF、Fine-Gray sHR
# 输出: output/tables/competing_risk.csv, cif_data.csv
# =====================================================================
cat("\n===== 03 竞争风险分析 =====\n")
A <- readRDS(file.path(OUT_DIR, "prep.rds"))
ana <- A$ana; imp <- A$imp

# Rubin 合并（log HR 尺度）helper
rubin <- function(est, var) {
  m <- length(est); q <- mean(est); U <- mean(var); B <- stats::var(est)
  if (is.na(B) || B <= 0) { se <- sqrt(U); df <- Inf; p <- 2*pnorm(-abs(q/se)) }
  else { se <- sqrt(U + (1+1/m)*B); df <- (m-1)*(1 + U/((1+1/m)*B))^2; p <- 2*pt(-abs(q/se), df) }
  c(est=q, lo=q-qt(.975,df)*se, hi=q+qt(.975,df)*se, p=p)
}

# ---- Gray's test（cause 1 = 死亡；cause 2 = 活着转出/出院）----
gray_rows <- list()
for (nm in c("icu","hosp")) {
  o <- OUTCOMES[[nm]]
  fs <- ifelse(ana[[o$e]]==1, 1, ifelse(ana[[o$comp]]==1, 2, 0))
  ci <- cuminc(ana[[o$t]], fs, group=ana$RARQ, cencode=0)
  gray_rows[[length(gray_rows)+1]] <- data.frame(outcome=o$lab, test="Gray's test",
    statistic=ci$Tests[1,"stat"], df=3, p=ci$Tests[1,"pv"])
}
gray_tab <- do.call(rbind, gray_rows)

# ---- Fine-Gray 亚分布风险模型（连续 RAR 每单位 + Q4 vs Q1）----
fg_rows <- list()
for (nm in c("icu","hosp")) {
  o <- OUTCOMES[[nm]]
  for (expo in c("RAR","Q4")) {
    est <- var_ <- numeric(0)
    cols <- if (expo=="RAR") c("RAR",COVS) else c("Q4","Q3","Q2",COVS)
    for (i in seq_len(imp$m)) {
      d <- complete(imp, i)
      fs <- ifelse(d[[o$e]]==1, 1, 2)   # 竞争事件=活着出院
      f <- crr(ftime=d[[o$t]], fstatus=fs, cov1=as.matrix(d[,cols]), failcode=1, cencode=0)
      # crr 的 coef/var 无 dimnames，按列位置取（expo 位于 cols 的首列）
      est <- c(est, f$coef[1]); var_ <- c(var_, f$var[1,1])
    }
    r <- rubin(est, var_)
    fg_rows[[length(fg_rows)+1]] <- data.frame(outcome=o$lab,
      term=ifelse(expo=="RAR","RAR per unit","Q4 vs Q1"),
      sHR=exp(r["est"]), lo=exp(r["lo"]), hi=exp(r["hi"]), p=r["p"])
  }
}
fg_tab <- do.call(rbind, fg_rows)
write.csv(gray_tab, file.path(TAB_DIR,"gray_test.csv"), row.names=FALSE)
write.csv(fg_tab, file.path(TAB_DIR,"finegray.csv"), row.names=FALSE)
cat("Gray's test:\n"); print(transform(gray_tab, statistic=round(statistic,1), p=signif(p,3)))
cat("\nFine-Gray sHR:\n"); print(transform(fg_tab, sHR=round(sHR,3), lo=round(lo,3), hi=round(hi,3), p=signif(p,3)))

# ---- Aalen-Johansen CIF（供生存曲线图 3a/3b）----
cif_list <- list()
for (nm in c("icu","hosp")) {
  o <- OUTCOMES[[nm]]
  fs <- ifelse(ana[[o$e]]==1, 1, ifelse(ana[[o$comp]]==1, 2, 0))
  cc <- cuminc(ana[[o$t]], fs, group=ana$RARQ, cencode=0)
  tmp <- list()
  for (g in c("Q1","Q2","Q3","Q4")) {
    key <- grep(paste0("^",g," "), names(cc), value=TRUE)[1]
    # cmprsk 命名形如 "Q1 1" / "Q1 2"
    k1 <- paste0(g, " 1")
    if (k1 %in% names(cc)) tmp[[g]] <- data.frame(time=c(0,cc[[k1]]$time), cif=c(0,cc[[k1]]$est), RARQ=g)
  }
  cif_list[[nm]] <- do.call(rbind, tmp)
}
saveRDS(cif_list, file.path(OUT_DIR,"cif_objects.rds"))
cat("\n已保存 CIF 与竞争风险结果\n")
