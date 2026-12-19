# =====================================================================
# 00_config.R -- 全局配置、依赖、路径、固定随机种子
# RAR / T2MI 分析代码包（自包含，仅依赖 CRAN 标准包）
# =====================================================================
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(survival); library(mice)
  library(cmprsk); library(splines)
})

# 固定随机种子，保证 MICE 插补结果可复现
SEED <- 20241212
set.seed(SEED)

# 路径：以当前工作目录为项目根（run_all.R 已 setwd 到脚本所在目录）
# 单独 source 本脚本时请先 setwd 到项目根目录
ROOT <- getwd()
DATA_DIR <- file.path(ROOT, "data")
OUT_DIR  <- file.path(ROOT, "output")
FIG_DIR  <- file.path(OUT_DIR, "figures")
TAB_DIR  <- file.path(OUT_DIR, "tables")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)

F_DATA <- file.path(DATA_DIR, "T2MI.csv")       # 分析队列（n=652，含全部分析变量）
F_RAW  <- file.path(DATA_DIR, "t2mi_ICU.csv")   # 原始全队列（n=1071，用于 IPW 选择模型）

stopifnot(file.exists(F_DATA), file.exists(F_RAW))

# Model 3 预设协变量（变量名 -> 输出标签）
COVS <- c("male", "DM", "renal_disease", "severe_liver_disease", "hypertension",
          "respiratory_failure", "old_mi", "af", "coronary_heart_disease",
          "admission_age", "hemoglobin", "charlson_comorbidity_index", "sofa",
          "troponin_t_first")
COVLABELS <- c(male="Male sex", DM="Diabetes", renal_disease="Renal disease",
  severe_liver_disease="Severe liver disease", hypertension="Hypertension",
  respiratory_failure="Respiratory failure", old_mi="Old myocardial infarction",
  af="Atrial fibrillation", coronary_heart_disease="Coronary heart disease",
  admission_age="Age (per year)", hemoglobin="Hemoglobin (per g/dL)",
  charlson_comorbidity_index="Charlson index (per point)", sofa="SOFA (per point)",
  troponin_t_first="Troponin T (per ng/mL)")

# 三个结局: 时间变量 / 事件变量 / 竞争事件变量
OUTCOMES <- list(
  primary28 = list(t="t28",  e="e28",  lab="28-day mortality",    comp=NULL),
  icu       = list(t="ticu", e="eicu", lab="ICU mortality",       comp="comp_icu"),
  hosp      = list(t="thosp",e="ehosp",lab="In-hospital mortality",comp="comp_hosp")
)

fmt_hr <- function(est, lo, hi, p) {
  sprintf("%.2f (%.2f-%.2f), P=%s", est, lo, hi,
          if (p < 0.001) "<0.001" else sprintf("%.3f", p))
}
cat(sprintf("项目根目录: %s\n", ROOT))
