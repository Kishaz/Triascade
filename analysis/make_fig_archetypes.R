# =============================================================================
# Figure 3e: three-stage alluvial plot, cancer type -> archetype -> ICB response,
# for the 12 validation cohorts pooled by cancer type. Ribbons are colored by archetype.
# Archetype (cohort-level call, as in Figure 7 and the Methods): cohort-median layer
#   scores standardized within the cohort; immune-intact if the lowest standardized layer
#   is >= -0.5 SD, else the lowest layer names the deficit (cold=S, blocked=I, exec-impaired=E).
# Ribbon widths are absolute patient counts, not response rates. Per-archetype response
# rates are in the supplementary table.
# Input  : pancancer_validation.rds (per-sample layer scores), ici_theme.R
# Outputs: results/figures/panels/Fig3e_alluvial.{png,svg},
#          results/tables/ICI_SuppTable_fig3e_alluvial.csv,
#          results/tables/ICI_SuppTable_archetype_composition.csv
# Run    : from analysis/, Rscript make_fig_archetypes.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(ggalluvial) })
source("ici_theme.R"); .pt <- 2.845276
R <- readRDS("pancancer_validation.rds")

WORKS <- c("IMvigor210","GSE78220","GSE91061","GSE126044","GSE135222",
           "Gide2019","Liu2019","Puch","Kim2018gas","Rose","ISPY2","GSE165252")
CTLA4 <- c("VanAllen2015"); NULLB <- c("PRINCE","Braun")
ORDER <- c(WORKS, CTLA4, NULLB)
bucket <- setNames(c(rep("works",length(WORKS)),rep("ctla4",length(CTLA4)),rep("null",length(NULLB))), ORDER)
CANC <- c(melanoma="Melanoma", urothelial="Urothelial", NSCLC="NSCLC", gastric="Gastric",
          breast="Breast", EAC="Esophageal", pancreatic="Pancreatic", ccRCC="Renal")
cdisp <- function(x){ v<-unname(CANC[x]); ifelse(is.na(v), x, v) }

## ---- archetype levels, labels, colors (failing layer's S/I/E color) --------
ARCH <- c("intact","execution-impaired","blocked","cold")
ALAB <- c(intact="immune-intact", "execution-impaired"="Execution-impaired", blocked="blocked", cold="cold")
# stratum labels: line-break the long archetype name so the vertical label fits its stratum
SLAB <- function(s) ifelse(s == "Execution-impaired", "Execution-\nimpaired", as.character(s))
ACOL <- c(intact="#5E9C86", "execution-impaired"=ROSE, blocked=PLUM, cold=SAND_DEEP)
afac <- function(v) factor(ALAB[v], levels=unname(ALAB[ARCH]))
classify <- function(s){ z<-function(v)(v-mean(v,na.rm=TRUE))/sd(v,na.rm=TRUE)
  M <- cbind(cold=z(s$sens_cohort), blocked=z(s$integ_cohort), "execution-impaired"=z(s$exec_cohort))
  wmin <- colnames(M)[max.col(-M, ties.method="first")]; mz <- apply(M, 1, min)
  ifelse(mz >= -0.5, "intact", wmin) }

## ---- per-patient Cancer / Archetype / Response (validated cohorts) ----------
dd <- do.call(rbind, lapply(WORKS, function(k){ s<-R[[k]]$scores
  data.frame(Cancer=cdisp(R[[k]]$cancer), arch=classify(s), y=s$y, stringsAsFactors=FALSE) }))
base <- mean(dd$y)
ord_c <- names(sort(tapply(dd$y, dd$Cancer, mean)))                 # ascending response rate
dd$Cancer    <- factor(dd$Cancer, levels=ord_c)                    # best-responding cancer ends on top
dd$Archetype <- afac(dd$arch)
dd$Response  <- factor(ifelse(dd$y==1,"Responder","Nonresponder"), c("Responder","Nonresponder"))
alc <- as.data.frame(table(Cancer=dd$Cancer, Archetype=dd$Archetype, Response=dd$Response)); names(alc)[4]<-"n"
alc <- alc[alc$n>0, ]

## ---- supplementary table: cancer x archetype x response counts -------------
ag <- aggregate(y ~ Cancer + Archetype, dd, function(v) c(n=length(v), R=sum(v)))
OLDLAB <- c(`immune-intact`="Intact", `Execution-impaired`="Execution-impaired", blocked="Blocked", cold="Cold")  # labels used in the table
fig3e <- data.frame(cancer=ag$Cancer, archetype=factor(OLDLAB[as.character(ag$Archetype)], levels=OLDLAB), n=ag$y[,"n"],
                    responders=ag$y[,"R"], non_responders=ag$y[,"n"]-ag$y[,"R"],
                    response_rate_pct=round(100*ag$y[,"R"]/ag$y[,"n"],1))
fig3e <- fig3e[order(fig3e$cancer, fig3e$archetype), ]
write.csv(fig3e, "../results/tables/ICI_SuppTable_fig3e_alluvial.csv", row.names=FALSE)
cat(sprintf("wrote Fig 3e counts table (%d cancer x archetype cells, %d patients)\n", nrow(fig3e), sum(fig3e$n)))

## ---- three-stage alluvial --------------------------------------------------
pal <- setNames(unname(ACOL[ARCH]), unname(ALAB[ARCH]))
p <- ggplot(alc, aes(y=n, axis1=Cancer, axis2=Archetype, axis3=Response)) +
  geom_alluvium(aes(fill=Archetype), width=0.36, alpha=0.78, colour=NA) +
  geom_stratum(width=0.36, fill="grey96", colour="grey45", linewidth=0.3) +
  ## vertical labels where the stratum is tall enough (archetype/response, and the
  ## larger cancer strata); small cancer strata stay horizontal. All labels centered.
  geom_text(stat="stratum", aes(label=after_stat(SLAB(stratum)),
                                angle=after_stat(ifelse(x > 1 | count > 120, 90, 0)),
                                size=after_stat(ifelse(x == 1 & count < 50, PT_BASE-1.5, PT_BASE-0.5)/.pt)),
            family=PUB_FONT, colour=INK, lineheight=0.9) +
  scale_size_identity() +
  scale_fill_manual(values=pal, name=NULL) +
  scale_x_continuous(breaks=1:3, labels=c("Cancer type","Archetype","ICB response"),
                     expand=expansion(add=c(0.32,0.32)), position="top") +
  coord_cartesian(clip="off") +
  guides(fill=guide_legend(nrow=1, override.aes=list(colour="white"))) +
  theme_void(base_family=PUB_FONT) +
  theme(axis.text.x.top=element_text(size=PT_AXIS_TITLE, colour=INK, face=2, margin=margin(b=2,t=1)),
        legend.position="bottom", legend.text=element_text(size=PT_LEGEND, colour=INK),
        legend.margin=margin(t=0), plot.margin=margin(2,5,2,5,"mm"),
        plot.background=element_rect(fill="white", colour=NA))

dir.create("../results/figures/panels", showWarnings=FALSE, recursive=TRUE)
# Height matched to panel c in the Fig 3 composite (c: 146 mm wide, saved 174 x 157 mm;
# e: shown 84 mm wide), so e fills the row instead of leaving blank space under it.
w <- 140*MM_TO_IN; h <- 140*(146*157/174)/84*MM_TO_IN
ggsave("../results/figures/panels/Fig3e_alluvial.png", p, width=w, height=h, dpi=600,
       device=if(requireNamespace("ragg",quietly=TRUE)) ragg::agg_png else "png")
ggsave("../results/figures/panels/Fig3e_alluvial.svg", p, width=w, height=h,
       device=if(requireNamespace("svglite",quietly=TRUE)) svglite::svglite else "svg")
if(file.exists("svg_join_text.py")) system("python3 svg_join_text.py ../results/figures/panels/Fig3e_alluvial.svg", ignore.stdout=TRUE, ignore.stderr=TRUE)

## ---- the same alluvial in the style of the hand-edited Fig 3 master ----------
# (results/figures/composite/edits/retired/Fig3_edits_stale.svg, panel e): same data
# and colors as above; large bold stage titles set vertically above the strata,
# wider stage spacing, lowercase archetype labels (as in the text), horizontal labels on the small cancer
# strata, text sizes as measured on that panel. Drawn at its size (87 x 118 mm).
# data-to-viz: Categoric > several categorical variables, nested flows -> sankey /
# alluvial / treemap / grouped bars; alluvial kept (cancer -> archetype -> response
# is a flow); caveat checked: ribbon widths are counts, ordered by response rate.
CLAB <- c(`immune-intact`="immune-intact", `Execution-impaired`="Execution-impaired", blocked="blocked", cold="cold")   # same case as the text and Figs 2 and 7
alc2 <- alc; alc2$Archetype <- factor(CLAB[as.character(alc2$Archetype)], levels=unname(CLAB))
SLAB2 <- function(s) ifelse(s == "Execution-impaired", "Execution-\nimpaired", as.character(s))
pal2 <- setNames(unname(ACOL[ARCH]), unname(CLAB))
p2 <- ggplot(alc2, aes(y=n, axis1=Cancer, axis2=Archetype, axis3=Response)) +
  geom_alluvium(aes(fill=Archetype), width=0.33, alpha=0.78, colour=NA) +
  geom_stratum(width=0.33, fill="grey96", colour="grey45", linewidth=0.3) +
  geom_text(stat="stratum", aes(label=after_stat(SLAB2(stratum)),
                                angle=after_stat(ifelse(x > 1 | count >= 60, 90, 0)),
                                size=after_stat(ifelse(x == 1 & count < 60, 5.5, 6)/.pt)),
            family=PUB_FONT, colour=INK, lineheight=0.9) +
  scale_size_identity() +
  scale_fill_manual(values=pal2, name=NULL) +
  scale_x_continuous(breaks=1:3, labels=c("Cancer type","Archetype","ICB response"),
                     expand=expansion(add=c(0.17,0.17)), position="top") +
  coord_cartesian(clip="off") +
  guides(fill=guide_legend(nrow=1, override.aes=list(colour="white"))) +
  theme_void(base_family=PUB_FONT) +
  theme(axis.text.x.top=element_text(size=10, colour=INK, face=2, angle=90, hjust=0, vjust=0.5,
                                     margin=margin(b=3)),
        legend.position="bottom", legend.text=element_text(size=8, colour=INK),
        legend.key.size=unit(3.2,"mm"), legend.margin=margin(t=2),
        plot.margin=margin(2,2,2,2,"mm"),
        plot.background=element_rect(fill="white", colour=NA))
ggsave("../results/figures/panels/Fig3e_alluvial_classic.png", p2, width=87*MM_TO_IN, height=118*MM_TO_IN, dpi=600,
       device=if(requireNamespace("ragg",quietly=TRUE)) ragg::agg_png else "png")
ggsave("../results/figures/panels/Fig3e_alluvial_classic.svg", p2, width=87*MM_TO_IN, height=118*MM_TO_IN,
       device=if(requireNamespace("svglite",quietly=TRUE)) svglite::svglite else "svg")
if(file.exists("svg_join_text.py")) system("python3 svg_join_text.py ../results/figures/panels/Fig3e_alluvial_classic.svg", ignore.stdout=TRUE, ignore.stderr=TRUE)

## ---- supplementary table: archetype composition + response rate per cohort --
comp <- do.call(rbind, lapply(ORDER, function(k){ s<-R[[k]]$scores; a<-classify(s)
  tb <- table(factor(a, ARCH))
  data.frame(cohort=R[[k]]$cohort, cancer=R[[k]]$cancer, bucket=bucket[k], n=sum(tb),
             Intact=as.integer(tb["intact"]), Execution_impaired=as.integer(tb["execution-impaired"]),
             Blocked=as.integer(tb["blocked"]), Cold=as.integer(tb["cold"]),
             pct_Intact=round(100*tb["intact"]/sum(tb),1),
             pctR_Intact=round(100*mean(s$y[a=="intact"]),1), row.names=NULL) }))
write.csv(comp, "../results/tables/ICI_SuppTable_archetype_composition.csv", row.names=FALSE)
cat(sprintf("done: 3-stage alluvial (base ICB response %.0f%%) + supp table\n", 100*base))
