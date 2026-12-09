# ================================================================
# High-risk ARG (Q1+Q2) LMM
# Left: adjusted means with 95% CI (D15 / D30)
# Right: 5 planned contrasts (forest plot)
# SVG outputs: left panel, right panel, combined panel
# ================================================================

base_dir <- Sys.getenv(
  "FIGURE6_B_DIR",
  unset = getwd()
)
input_file <- file.path(base_dir, "ARG_RPM_by_record_21samples_with_ARO_ARG_Name.csv")
if (!file.exists(input_file)) stop("Input file not found: ", input_file)
out_dir <- file.path(base_dir, "LMM_5contrasts_Holm_vs_None")
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)
# Copy the running script into the results folder when sourced.
script_path <- tryCatch(sys.frame(1)$ofile, error=function(e) NULL)
if (!is.null(script_path) && file.exists(script_path)) {
  target <- file.path(out_dir, basename(script_path))
  if (normalizePath(script_path, winslash="/", mustWork=FALSE) != normalizePath(target, winslash="/", mustWork=FALSE)) file.copy(script_path, target, overwrite=TRUE)
}

pkgs <- c("readr", "dplyr", "tidyr", "ggplot2", "lme4", "lmerTest", "emmeans", "patchwork", "svglite")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_pkgs)) install.packages(missing_pkgs, repos="https://cloud.r-project.org")
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(lme4); library(lmerTest); library(emmeans); library(patchwork)
})

# 1. Only the six D15/D30 groups, each with 3 replicates.
raw <- readr::read_csv(input_file, show_col_types=FALSE, name_repair="minimal")
required <- c("ARG_Row_ID", "Risk rank")
if (!all(required %in% names(raw))) stop("Missing columns: ",paste(setdiff(required,names(raw)),collapse=", "))
sample_cols <- unlist(lapply(c("CK", "V250", "V500"), function(g)
  unlist(lapply(c("D15", "D30"), function(t) paste0(g, "_", t, "_", 1:3)))))
if (!all(sample_cols %in% names(raw))) stop("Missing samples: ",paste(setdiff(sample_cols,names(raw)),collapse=", "))

long <- raw %>%
  dplyr::filter(trimws(as.character(`Risk rank`)) %in% c("Q1", "Q2")) %>%
  dplyr::select(all_of(c("ARG_Row_ID",sample_cols))) %>%
  tidyr::pivot_longer(cols=all_of(sample_cols), names_to="SampleID", values_to="RPM") %>%
  dplyr::mutate(
    Concentration=sub("_D(15|30)_[123]$", "", SampleID),
    Time=ifelse(grepl("_D15_",SampleID), "D15", "D30"),
    Replicate=sub("^.*_([123])$", "\\1", SampleID),
    ExperimentalUnit=paste(Concentration,Replicate,sep="_"),
    Concentration=factor(Concentration,levels=c("CK","V250","V500")),
    Time=factor(Time,levels=c("D15","D30"))
  )
if (!nrow(long)) stop("No Q1/Q2 ARG records found.")
if (anyNA(long$RPM) || any(long$RPM < 0)) stop("RPM contains NA or negative values.")

# Sum ARG RPM within each replicate before fitting the LMM.
sample_highrisk <- long %>%
  dplyr::group_by(SampleID,Concentration,Time,Replicate,ExperimentalUnit) %>%
  dplyr::summarise(Highrisk_RPM=sum(RPM),.groups="drop") %>%
  dplyr::mutate(ExperimentalUnit=factor(ExperimentalUnit))
if (nrow(sample_highrisk)!=18) stop("Expected exactly 18 experimental observations.")
readr::write_csv(sample_highrisk,file.path(out_dir,"Figure6_1_b_sample_highrisk_RPM.csv"))

contrasts(sample_highrisk$Concentration) <- contr.treatment(3,base=1)
contrasts(sample_highrisk$Time) <- contr.treatment(2,base=1)
model <- lmerTest::lmer(
  Highrisk_RPM ~ Concentration * Time + (1|ExperimentalUnit),
  data=sample_highrisk, REML=TRUE
)
if (lme4::isSingular(model)) warning("Singular random-effect fit: inspect experimental-unit design.")

# Compatibility: emmeans may name CI bounds lower.CL/upper.CL or asymp.LCL/UCL.
with_ci <- function(x) {
  z <- as.data.frame(x)
  lo <- intersect(c("lower.CL","asymp.LCL"),names(z))
  hi <- intersect(c("upper.CL","asymp.UCL"),names(z))
  if (!length(lo) || !length(hi)) stop("Cannot find confidence interval columns: ",paste(names(z),collapse=", "))
  z$CI_low <- as.numeric(z[[lo[1]]])
  z$CI_high <- as.numeric(z[[hi[1]]])
  z
}
stars <- function(p) ifelse(p<0.001,"***",ifelse(p<0.01,"**",ifelse(p<0.05,"*","ns")))

# 2. Left panel: same emmeans approach as the previously supplied Figure B.
emm <- emmeans::emmeans(model, ~ Concentration * Time)
means_df <- with_ci(summary(emm,infer=c(TRUE,TRUE),level=.95))
readr::write_csv(means_df,file.path(out_dir,"Figure6_1_b_adjusted_means.csv"))

cols <- c("D15"="#7fb4a6", "D30"="#3c6ea7")
pos <- ggplot2::position_dodge(width=0.10)
p_left <- ggplot(means_df,aes(x=Concentration,y=emmean,color=Time,shape=Time,group=Time)) +
  geom_line(aes(color=Time),position=pos,linewidth=0.85, alpha=.65) +
  geom_point(position=pos,size=3.2) +
  geom_errorbar(aes(ymin=CI_low,ymax=CI_high),position=pos,width=0.075,linewidth=0.55) +
  scale_color_manual(values=cols) +
  scale_shape_manual(values=c("D15"=16,"D30"=17)) +
  scale_y_continuous(expand=expansion(mult=c(.09,.12))) +
  labs(x="Treatment",y="Estimated marginal mean (raw RPM)",color="Time",shape="Time") +
  theme_classic(base_size=11, base_family="Times New Roman") +
  theme(
    legend.position=c(.82,.92), legend.title=element_blank(),
    legend.text=element_text(size=10),
    axis.title=element_text(size=11),axis.text=element_text(size=10),
    plot.margin=margin(8,10,8,8)
  )

# 3. All five planned contrasts in ONE family for Holm adjustment.
grid_df <- as.data.frame(emm)
cell <- function(g,t) {
  w <- as.numeric(as.character(grid_df$Concentration)==g & as.character(grid_df$Time)==t)
  stopifnot(sum(w)==1)
  w
}
avg <- function(g) (cell(g,"D15") + cell(g,"D30"))/2
methods <- list(
  "V250 vs CK (D15+D30)"=avg("V250")-avg("CK"),
  "V500 vs CK (D15+D30)"=avg("V500")-avg("CK"),
  "V250 vs V500 (D15+D30)"=avg("V250")-avg("V500"),
  "CK: D15 vs D30"=cell("CK","D15")-cell("CK","D30"),
  "V250+V500: D15 vs D30"=.5*(cell("V250","D15")+cell("V500","D15")-cell("V250","D30")-cell("V500","D30"))
)
ct <- emmeans::contrast(emm, method=methods, adjust="none")
z <- with_ci(summary(ct,infer=c(TRUE,TRUE),level=.95,adjust="none"))
stopifnot(nrow(z)==5, all(is.finite(z$p.value)))
results <- data.frame(Comparison=as.character(z$contrast),
  Family=rep(c("V concentration","Time"),c(3,2)),
  n_first=c(6,6,6,3,6), n_second=c(6,6,6,3,6),
  estimate=z$estimate, SE=z$SE, df=z$df, t.ratio=z$t.ratio,
  CI_low=z$CI_low, CI_high=z$CI_high,
  P_raw=z$p.value, P_Holm=p.adjust(z$p.value,method="holm"))
results$Significance_raw <- stars(results$P_raw)
results$Significance_Holm <- stars(results$P_Holm)
results$CI_method <- "Pointwise 95% CI (unadjusted)"
write_csv(results,file.path(out_dir,"Figure6_1_b_five_contrasts_comparison.csv"))
writeLines(c("Holm adjustment across all five planned contrasts.",
  "Both plots use identical pointwise 95% confidence intervals; only P values and stars change.",
  "Model assumes matching replicate IDs across time denote the same experimental unit.",
  paste("Singular fit:",lme4::isSingular(model))),file.path(out_dir,"statistical_notes.txt"))
writeLines(capture.output(summary(model),sessionInfo()),file.path(out_dir,"model_summary.txt"))
ggsave(file.path(out_dir,"Figure6_1_b_adjusted_means.svg"),plot=p_left,
  device=svglite::svglite,width=5.6,height=4.6,units="in",bg="white")
for (adjustment in c("None","Holm")) {
  folder <- file.path(out_dir,adjustment)
  dir.create(folder,showWarnings=FALSE,recursive=TRUE)
  forest_df <- results
  forest_df$p.value <- if (adjustment=="Holm") results$P_Holm else results$P_raw
  forest_df$Significance <- stars(forest_df$p.value)
  forest_df$Adjustment <- adjustment
  write_csv(forest_df,file.path(folder,paste0("Figure6_1_b_five_contrasts_",adjustment,".csv")))
  forest_df$Family <- factor(forest_df$Family,levels=c("V concentration","Time"))
  forest_df$Comparison <- factor(forest_df$Comparison,levels=rev(results$Comparison))
span <- diff(range(c(0,forest_df$CI_low,forest_df$CI_high)))
if (!is.finite(span) || span<=0) span <- 1
xmin <- min(0,forest_df$CI_low)-.08*span
xmax <- max(0,forest_df$CI_high)+.17*span
forest_df$star_x <- forest_df$CI_high+.025*span
p_right <- ggplot(forest_df,aes(x=estimate,y=Comparison)) +
  geom_rect(data=data.frame(Family=factor(c("V concentration","Time"),levels=levels(forest_df$Family))),
            aes(xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf,fill=Family),inherit.aes=FALSE) +
  scale_fill_manual(values=c("V concentration"="#e5cbdd","Time"="#9a8ab2"),guide="none") +
  geom_vline(xintercept=0,color="#a7a7a6",linetype="dashed",linewidth=.5) +
  geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation="y",width=.22,linewidth=.7,color="#666767") +
  geom_point(size=2.8,color="#296a94") +
  geom_text(aes(x=star_x,label=Significance),hjust=0,size=3.6,color="#c30d23",family="Times New Roman") +
  facet_grid(Family ~ .,scales="free_y",space="free_y",switch="y") +
  scale_y_discrete(position="right",expand=expansion(add=.65)) +
  scale_x_continuous(limits=c(xmin,xmax),expand=expansion(mult=0)) +
  labs(x="Fixed-effect",y=NULL,caption=paste0("P: ",adjustment,"; pointwise 95% CI")) +
  theme_classic(base_size=11,base_family="Times New Roman") +
  theme(strip.background=element_rect(fill="#efefef",color=NA),
        strip.text.y.left=element_text(angle=90),strip.placement="outside",
        panel.spacing.y=grid::unit(0,"pt"),axis.text.y=element_text(hjust=0,color="#231815"),
        axis.ticks.y=element_blank(),axis.line.y=element_blank(),
        plot.margin=margin(8,12,8,5),plot.caption=element_text(size=8))


  p_combined <- (p_left | p_right) + patchwork::plot_layout(widths=c(1,1.85))
  ggsave(file.path(folder,paste0("Figure6_1_b_forest_5contrasts_",adjustment,".svg")),
    plot=p_right,device=svglite::svglite,width=8.5,height=5.2,units="in",bg="white")
  ggsave(file.path(folder,paste0("Figure6_1_b_combined_",adjustment,".svg")),
    plot=p_combined,device=svglite::svglite,width=13.5,height=5.5,units="in",bg="white")
}
message("Done: ",out_dir)
print(results)
