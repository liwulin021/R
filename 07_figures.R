# =====================================================================
# 07_figures.R -- 用标准 ggplot2 重现主要图形（不依赖任何自定义主题文件）
# 图 3：Kaplan-Meier / 竞争风险 CIF 曲线
# 图 4：主模型森林图（连续 + 四分位）
# 图 5：RCS 剂量反应曲线
# 输出: output/figures/*.pdf
# =====================================================================
cat("\n===== 07 绘图 =====\n")
suppressPackageStartupMessages(library(ggplot2))
A <- readRDS(file.path(OUT_DIR, "prep.rds"))
ana <- A$ana
P <- readRDS(file.path(OUT_DIR, "primary_objects.rds"))

pal <- c(Q1="#2D6D4B", Q2="#48C0A4", Q3="#70B9DE", Q4="#F75C2F")

# ---- 图 3a-c：生存 / CIF 曲线（按四分位）----
for (nm in names(OUTCOMES)) {
  o <- OUTCOMES[[nm]]
  sf <- survfit(as.formula(paste0("Surv(",o$t,",",o$e,") ~ RARQ")), data=ana)
  cur <- data.frame(time=as.numeric(sf$time), surv=as.numeric(sf$surv),
                    lo=as.numeric(sf$lower), hi=as.numeric(sf$upper))
  grp <- rep.int(names(sf$strata), as.integer(sf$strata))
  cur$RARQ <- sub("RARQ=", "", grp)
  g <- ggplot(cur, aes(time, surv, color=RARQ, fill=RARQ)) +
    geom_ribbon(aes(ymin=lo, ymax=hi), alpha=0.12, color=NA) +
    geom_step(linewidth=0.9) +
    scale_color_manual(values=pal) + scale_fill_manual(values=pal) +
    coord_cartesian(xlim=c(0, max(cur$time))) +
    labs(x="Days since 24-h landmark", y="Survival probability", color="RAR quartile") +
    theme_classic() + theme(legend.position=c(0.15,0.15), legend.title=element_text(size=8))
  ggsave(file.path(FIG_DIR, paste0("Fig03_",nm,"_KM.pdf")), g, width=7, height=5, dpi=300)
}
# 竞争风险 CIF（ICU / 院内）
cif <- readRDS(file.path(OUT_DIR, "cif_objects.rds"))
for (nm in names(cif)) {
  g <- ggplot(cif[[nm]], aes(time, cif, color=RARQ)) +
    geom_step(linewidth=0.9) + scale_color_manual(values=pal) +
    labs(x="Days since 24-h landmark", y="Cumulative incidence", color="RAR quartile") +
    theme_classic() + theme(legend.position=c(0.15,0.75))
  ggsave(file.path(FIG_DIR, paste0("Fig03_",nm,"_CIF.pdf")), g, width=7, height=5, dpi=300)
}

# ---- 图 4：森林图（连续 RAR + 四分位 Q4 vs Q1）----
fp <- P$primary
fp$lab <- with(fp, ifelse(term=="RAR", paste0(outcome," — per unit"),
                          paste0(outcome," — ",term)))
fp <- fp[fp$term %in% c("RAR","Q4 vs Q1"), ]
g <- ggplot(fp, aes(x=HR, y=lab)) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.2, linewidth=0.8) +
  geom_point(size=2.5) + geom_vline(xintercept=1, linetype="dashed", color="grey40") +
  scale_x_log10(breaks=c(0.5,1,2,4)) +
  labs(x="Hazard ratio (95% CI)", y=NULL) + theme_classic() +
  theme(axis.text.y=element_text(size=8))
ggsave(file.path(FIG_DIR,"Fig04_forest.pdf"), g, width=7, height=5, dpi=300)

# ---- 图 5：RCS ----
rcs <- read.csv(file.path(TAB_DIR,"rcs_data.csv"))
g <- ggplot(rcs, aes(RAR, HR, color=outcome, fill=outcome)) +
  geom_ribbon(aes(ymin=lo, ymax=hi), alpha=0.15, color=NA) +
  geom_line(linewidth=1) + geom_hline(yintercept=1, linetype="dashed") +
  labs(x="RAR (RDW/albumin)", y="Hazard ratio (95% CI)", color=NULL) +
  theme_classic() + theme(legend.position="top")
ggsave(file.path(FIG_DIR,"Fig05_RCS.pdf"), g, width=7, height=5, dpi=300)

cat("图形已保存至 output/figures/\n")
