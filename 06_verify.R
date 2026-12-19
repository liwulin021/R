# =====================================================================
# 06_verify.R -- 核对复现结果是否命中稿件锁定的关键数字
# 锁定值来自已发表的修订稿/回复信（24h landmark, n=652, MICE m=5 + Rubin）
# 输出: output/verification_report.txt
# =====================================================================
cat("\n===== 06 复现核对 =====\n")
prim <- read.csv(file.path(TAB_DIR,"primary_results.csv"), stringsAsFactors=FALSE)
gray <- read.csv(file.path(TAB_DIR,"gray_test.csv"), stringsAsFactors=FALSE)
fg   <- read.csv(file.path(TAB_DIR,"finegray.csv"), stringsAsFactors=FALSE)
lr   <- read.csv(file.path(TAB_DIR,"logrank.csv"), stringsAsFactors=FALSE)
ph   <- read.csv(file.path(TAB_DIR,"ph_diagnostics.csv"), stringsAsFactors=FALSE)

lock <- data.frame(
  key = c(
    "28d RAR per unit","ICU RAR per unit","Hosp RAR per unit",
    "28d Q4 vs Q1","ICU Q4 vs Q1","Hosp Q4 vs Q1"),
  target = c("1.22 (1.13-1.31)","1.15 (1.07-1.25)","1.23 (1.14-1.32)",
             "2.19 (1.34-3.57)","2.01 (1.15-3.53)","2.00 (1.20-3.35)"))

get_hr <- function(outcome_pat, term) {
  r <- prim[grepl(outcome_pat, prim$outcome, ignore.case=TRUE) & prim$term==term, ][1, ]
  sprintf("%.2f (%.2f-%.2f)", r$HR, r$lo, r$hi)
}
got <- c(
  get_hr("28-day","RAR"), get_hr("ICU","RAR"), get_hr("hospital","RAR"),
  get_hr("28-day","Q4 vs Q1"), get_hr("ICU","Q4 vs Q1"), get_hr("hospital","Q4 vs Q1"))

lines <- c("RAR/T2MI analysis -- reproduction verification",
  sprintf("Generated: %s", Sys.time()), "",
  sprintf("%-20s %-22s %-22s %s", "Key","Target(locked)","Reproduced","Match"),
  "----------------------------------------------------------------------")
all_ok <- TRUE
for (i in seq_along(lock$key)) {
  ok <- identical(lock$target[i], got[i])
  all_ok <- all_ok && ok
  lines <- c(lines, sprintf("%-20s %-22s %-22s %s", lock$key[i], lock$target[i], got[i], ifelse(ok,"OK","CHECK")))
}
lines <- c(lines, "",
  sprintf("Gray's test  ICU chi2=%.1f P=%.3g | Hosp chi2=%.1f P=%.3f",
          gray$statistic[1], gray$p[1], gray$statistic[2], gray$p[2]),
  sprintf("log-rank P  28d=%.3g | chi2=%.1f", lr$p[1], lr$chisq[1]),
  sprintf("Fine-Gray   ICU/unit sHR=%.2f (%.2f-%.2f) | Hosp/unit sHR=%.2f (%.2f-%.2f)",
          fg$sHR[fg$outcome=="ICU mortality" & fg$term=="RAR per unit"],
          fg$lo[fg$outcome=="ICU mortality" & fg$term=="RAR per unit"],
          fg$hi[fg$outcome=="ICU mortality" & fg$term=="RAR per unit"],
          fg$sHR[fg$outcome=="In-hospital mortality" & fg$term=="RAR per unit"],
          fg$lo[fg$outcome=="In-hospital mortality" & fg$term=="RAR per unit"],
          fg$hi[fg$outcome=="In-hospital mortality" & fg$term=="RAR per unit"]),
  "", sprintf("OVERALL: %s", ifelse(all_ok,"ALL LOCKED NUMBERS REPRODUCED","SOME NUMBERS NEED CHECK")),
  "", "Note: numbers are recomputed from the source CSVs; P values may differ in the last digit",
  "      depending on R/mice version. Effect estimates are expected to match to 2 decimals.")

writeLines(lines, file.path(OUT_DIR,"verification_report.txt"))
cat(paste(lines, collapse="\n"), "\n")
