# =====================================================================
# 01_prep.R -- 读取分析队列，构建暴露/结局/协变量，执行 MICE 插补
# 输出: RDS(ana, imp, qs, miss) 供后续脚本使用
# =====================================================================
cat("\n===== 01 数据准备与 MICE 插补 =====\n")

d <- read_csv(F_DATA, show_col_types = FALSE)
N0 <- nrow(d)
cat(sprintf("分析队列 N = %d\n", N0))

# ---- 暴露: RAR = RDW / albumin，四分位分组 ----
d$RAR <- d$rdw / d$albumin
qs <- quantile(d$RAR, probs = c(0, .25, .5, .75, 1))
d$RARQ <- cut(d$RAR, breaks = qs, include.lowest = TRUE,
              labels = c("Q1","Q2","Q3","Q4"))
d$Q2 <- as.integer(d$RARQ == "Q2")
d$Q3 <- as.integer(d$RARQ == "Q3")
d$Q4 <- as.integer(d$RARQ == "Q4")
cat("RAR 四分位切点: ", paste(round(qs, 3), collapse=" / "), "\n", sep="")
cat("各组人数: ", paste(names(table(d$RARQ)), table(d$RARQ), sep="=", collapse=" "), "\n", sep="")

# ---- 结局与 24 小时 landmark 时间零点 ----
# 28 天全因死亡（主要结局）：随访自 landmark(入 ICU 后 24h) 起，故减去 1 天
d$t28 <- pmax(ifelse(d$status_28d == 1, d$survival_time_day, 28) - 1, 0.01)
d$e28 <- d$status_28d
# ICU 死亡（次要）：活着转出 ICU 为竞争事件
d$ticu <- pmax(d$los_icu - 1, 0.01)
d$eicu <- d$icu_status
d$comp_icu <- 1 - d$eicu
# 院内死亡（次要）：活着出院为竞争事件
d$thosp <- pmax(d$los_hospital - 1, 0.01)
d$ehosp <- d$hospital_expire_flag
d$comp_hosp <- 1 - d$ehosp

# ---- Model 3 协变量 ----
d$male <- as.integer(d$gender == "M")
d$DM   <- as.integer(d$diabetes_with_cc == 1 | d$diabetes_without_cc == 1)
stopifnot(all(c(COVS) %in% names(d)))

# ---- 保留分析所需列 ----
keep <- unique(c("subject_id","stay_id","rdw","albumin","RAR","RARQ","Q2","Q3","Q4",
                 "t28","e28","ticu","eicu","comp_icu","thosp","ehosp","comp_hosp",
                 "los_icu","los_hospital","gender","status_28d",
                 "shock","anemia","hypoxemia", COVS))
ana <- d[, keep]

miss <- sapply(ana[COVS], function(x) sum(is.na(x)))
miss <- miss[miss > 0]
cat("存在缺失的协变量:\n"); print(miss)

# ---- MICE 插补（m=5, 10 次迭代, PMM, seed 固定）----
# 插补数据构成与顺序刻意固定为（这是稿件锁定结果所用的设定）：
#   RAR, Q2, Q3, Q4, t28, e28, ticu, eicu, thosp, ehosp, + Model 3 协变量
# 协变量、结局、暴露均纳入插补模型以满足 congeniality；ID 不进入插补，
# 而是单独保留用于 IPW 权重对齐（见 04_sensitivity.R）。
imp_cols <- unique(c("RAR","Q2","Q3","Q4","t28","e28","ticu","eicu",
                     "thosp","ehosp", COVS))
imp_data <- as.data.frame(ana[, imp_cols])
imp <- mice(imp_data, m = 5, maxit = 10, method = "pmm",
            seed = SEED, printFlag = FALSE)
cat("MICE 完成: m =", imp$m, "| 插补变量数 =", ncol(imp_data), "\n")

# ---- 事件数 ----
cat("事件数: ICU", sum(ana$eicu==1), "| 院内", sum(ana$ehosp==1),
    "| 28天", sum(ana$e28==1), "\n")

saveRDS(list(ana=ana, imp=imp, qs=qs, miss=miss, N=N0),
        file.path(OUT_DIR, "prep.rds"))
cat("已保存 output/prep.rds\n")
