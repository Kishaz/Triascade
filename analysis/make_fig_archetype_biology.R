# =============================================================================
# Figure 7: per-patient cascade archetypes in IMvigor210 (n=348).
# Each tumor is scored on the 3 layers; the weakest layer (floor, z < -0.5) is
# its rate-limiting step and defines its archetype. Each floor is then
# decomposed into the panel's signed sub-modules.
#   (a) exemplar patients, one per archetype, S/I/E profile with the floor marked
#   (b) floor decomposition: archetype x 5 signed sub-modules (median z)
#   (c) archetype vs Mariathasan immune phenotype
#   (d) TGF-beta/stroma signature by archetype
#   (e) two subgroups of the Execution-impaired archetype
# Input:  data/imvigor210/imvigor210_clean.rds, ICI_98gene_panel.csv
# Output: results/figures/composite/Fig7 (PNG + editable SVG); supplementary
#         tables in results/tables (threshold sensitivity, fig7b sub-modules,
#         fig7c phenotype counts, TGF-beta/stroma signature, exemplars).
# Run from analysis/: Rscript make_fig_archetype_biology.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("ici_theme.R"); source("ici_locked_reference.R"); .pt <- 2.845276
PANEL <- load_panel("ICI_98gene_panel.csv")
obj <- readRDS("data/imvigor210/imvigor210_clean.rds"); E <- obj$E; pd <- obj$pd
rownames(E) <- toupper(rownames(E))
y <- ifelse(pd$binaryResponse=="CR/PR",1L, ifelse(pd$binaryResponse=="SD/PD",0L,NA))
Z  <- function(v){ s<-sd(v,na.rm=TRUE); if(is.na(s)||s==0) v*0 else (v-mean(v,na.rm=TRUE))/s }
sub<- function(gs){ g<-intersect(toupper(gs),rownames(E)); colMeans(t(apply(E[g,,drop=FALSE],1,Z))) }

# Archetypes are a within-cohort relative descriptor. The floor is the weakest of a
# tumor's three layers after within-cohort z-scoring, so the call uses the binary
# cohort-median scorer. Scorer sensitivity is tested in run_fig7_scorer_sensitivity.R.
# The direction of the TGF-beta/stroma association is scorer-dependent.
cm <- score_cohort_median(E, PANEL); cm <- cm[match(colnames(E),cm$sample),]
S <- Z(cm$Sensory); I <- Z(cm$Integration); X <- Z(cm$Execution)
ti <- cbind(Sensory=S, Integration=I, Execution=X)
wmin <- colnames(ti)[apply(ti,1,which.min)]; mz <- apply(ti,1,min)
arch <- factor(ifelse(mz>=-0.5,"intact",ifelse(wmin=="Sensory","cold",
         ifelse(wmin=="Integration","blocked","execution-impaired"))), c("cold","blocked","execution-impaired","intact"))
## threshold sensitivity (Methods: -0.25 / -0.75 / -1.0 SD vs the -0.5 SD rule)
arch_at <- function(f) ifelse(mz>=f,"intact",ifelse(wmin=="Sensory","cold",ifelse(wmin=="Integration","blocked","execution-impaired")))
thr <- do.call(rbind, lapply(c(-0.25,-0.5,-0.75,-1.0), function(f){ a <- arch_at(f)
  data.frame(threshold_SD=f, concordance_with_0.5_pct=round(100*mean(a==as.character(arch)),1),
             cold=sum(a=="cold"), blocked=sum(a=="blocked"), execution_impaired=sum(a=="execution-impaired"), intact=sum(a=="intact")) }))
write.csv(thr, "../results/tables/ICI_SuppTable_archetype_threshold_sensitivity.csv", row.names=FALSE)
print(thr, row.names=FALSE)
ALAB <- c(cold="P1\ncold\n(Sensory floor)", blocked="P2\nblocked\n(Integration floor)",
          `execution-impaired`="P3\nExecution-impaired\n(Execution floor)", intact="P4\nimmune-intact\n(no floor)")
# display names (factor levels stay lowercase in the output tables)
ADISP <- c(cold="cold", blocked="blocked", `execution-impaired`="Execution-impaired", intact="immune-intact")
AWHY <- c(cold="immune-cold (sensing deficit)", blocked="access deficit / TGF-β stromal exclusion",
          `execution-impaired`="effector deficit", intact="inflamed yet resistant")

## ---- panel a: exemplar patient per archetype -------------------------------
# Representative exemplar: a non-responder whose floor is the named layer at a
# typical (not extreme) depth, closest to the archetype's median S/I/E profile.
# Floored archetypes require a floor in [-1.7, -0.5] (meets the -0.5 SD threshold,
# stays within the axis range) and a gap of at least 0.35 to the next layer.
pick <- function(a){ idx <- which(arch==a & y==0 & !is.na(y))
  prof <- ti[idx,,drop=FALSE]
  floorv <- apply(prof,1,min); nextv <- apply(prof,1,function(r) sort(r)[2]); gap <- nextv-floorv
  med <- apply(ti[arch==a,,drop=FALSE],2,median)                 # archetype median profile
  d <- sqrt(rowSums((prof - matrix(med,nrow(prof),3,byrow=TRUE))^2))   # distance to typical profile
  ok <- if(a=="intact") floorv >= -0.5 else (floorv>=-1.7 & floorv<=-0.5 & gap>=0.35)
  cand <- if(any(ok)) which(ok) else seq_len(nrow(prof))
  idx[ cand[ which.min(d[cand]) ] ] }
ex <- sapply(levels(arch), pick)
EA <- do.call(rbind, lapply(levels(arch), function(a){ i<-ex[a]
  data.frame(arch=a, layer=c("Sensory","Integration","Execution"), z=ti[i,],
             is_floor=(c("Sensory","Integration","Execution")==wmin[i]) & a!="intact", row.names=NULL) }))
EA$arch  <- factor(ALAB[EA$arch], levels=unname(ALAB))
EA$layer <- factor(EA$layer, c("Sensory","Integration","Execution"))

FL <- EA[EA$is_floor, ]; FL$yl <- pmax(pmin(FL$z,0) - 0.30, -1.78)   # keep floor label on-axis
pa <- ggplot(EA, aes(layer, z, fill=z>=0)) +
  geom_hline(yintercept=0, colour=RULE, linewidth=0.3) +
  geom_col(width=0.68, colour="white", linewidth=0.3) +
  geom_hline(yintercept=-0.5, linetype="22", colour=MUTED, linewidth=0.3) +
  geom_text(data=FL, aes(layer, yl, label="floor"), inherit.aes=FALSE, fontface=3,
            family=PUB_FONT, size=(PT_BASE-2.5)/.pt, colour=INK) +
  facet_wrap(~arch, nrow=1) +
  scale_fill_manual(values=c(`TRUE`=PLUM, `FALSE`=SAND_DEEP), guide="none") +
  scale_y_continuous("Layer score (z)", limits=c(-1.85,1.85), breaks=seq(-1.5,1.5,1.5)) +
  scale_x_discrete(NULL, labels=c("S","I","E")) +
  theme_publication(grid="y") +
  theme(axis.text=element_text(size=PT_BASE, colour=INK),
        axis.title.y=element_text(size=PT_AXIS_TITLE, colour=INK, margin=margin(r=1)),
        strip.text=element_text(size=PT_BASE-0.5, face=2, colour=INK, lineheight=0.95),
        panel.spacing=unit(3,"mm"), plot.margin=margin(2,3,1,5,"mm"))

## ---- panel b: floor decomposition (archetype x signed sub-modules) ---------
SUBM <- list(`Sensory (+)`=PANEL$SENSORY, `Trafficking (+)`=PANEL$INTPOS,
             `Stroma/Treg (−)`=PANEL$INTNEG, `Effector (+)`=PANEL$EXECPOS,
             `Exhaustion (−)`=PANEL$EXECNEG)
SM <- sapply(SUBM, sub)                                    # n x 5
DM <- do.call(rbind, lapply(levels(arch), function(a)
        data.frame(arch=a, module=colnames(SM), z=apply(SM[arch==a,,drop=FALSE],2,median), row.names=NULL)))
DM$arch   <- factor(DM$arch, levels=rev(levels(arch)))      # cold at bottom -> intact top
DM$module <- factor(DM$module, levels=names(SUBM))
lim <- max(abs(DM$z))
pb <- ggplot(DM, aes(module, arch, fill=z)) +
  geom_tile(colour="white", linewidth=1.1) +
  geom_text(aes(label=sprintf("%+.2f", z), colour=abs(z)>0.45*lim), size=(PT_BASE-1.5)/.pt, family=PUB_FONT) +
  scale_fill_gradient2(low=SAND_DEEP, mid="#FBF7F0", high=PLUM, midpoint=0, limits=c(-lim,lim),
                       name="median z", guide=guide_colourbar(barheight=unit(22,"mm"), barwidth=unit(2.6,"mm"))) +
  scale_colour_manual(values=c(`TRUE`="white",`FALSE`=INK), guide="none") +
  scale_x_discrete(NULL, position="top") + scale_y_discrete(NULL, labels=ADISP) +
  coord_equal() +
  theme_publication() +
  theme(axis.text.x=element_text(size=PT_BASE-0.5, colour=INK, angle=35, hjust=0),
        axis.text.y=element_text(size=PT_BASE, colour=INK, face=2),
        axis.ticks=element_blank(), panel.border=element_blank(),
        legend.title=element_text(size=PT_BASE-1, colour=INK),
        plot.margin=margin(2,3,2,2,"mm"))

## ---- panel c: floor validates against the Mariathasan immune phenotype -----
ph <- pd[["Immune phenotype"]]; keep <- !is.na(ph)
PC <- as.data.frame(prop.table(table(arch[keep], ph[keep]), 1))
names(PC) <- c("arch","phenotype","frac")
PC$arch <- factor(PC$arch, levels=levels(arch))
PC$phenotype <- factor(PC$phenotype, levels=c("desert","excluded","inflamed"))
chip <- chisq.test(table(arch[keep], ph[keep]))$p.value

## ---- supplementary count tables for panels b and c ----------------------------
b7 <- as.data.frame(t(sapply(levels(arch), function(a) round(apply(SM[arch==a,,drop=FALSE],2,median),3))))
b7 <- cbind(archetype=levels(arch), n=as.integer(table(arch)[levels(arch)]), b7)
write.csv(b7, "../results/tables/ICI_SuppTable_fig7b_submodules.csv", row.names=FALSE)
ctab <- table(arch[keep], ph[keep])
pct  <- round(100*ctab/rowSums(ctab), 1)
cnt  <- as.data.frame.matrix(ctab); names(cnt) <- paste0("n_", names(cnt))
pcd  <- as.data.frame.matrix(pct);  names(pcd) <- paste0("pct_", names(pcd))
c7 <- cbind(archetype=rownames(ctab), n_phenotyped=as.integer(rowSums(ctab)), cnt, pcd)
write.csv(c7, "../results/tables/ICI_SuppTable_fig7c_phenotype.csv", row.names=FALSE)
cat("wrote Supp tables fig7b (submodule medians) + fig7c (phenotype counts)\n")
pc <- ggplot(PC, aes(arch, frac, fill=phenotype)) +
  geom_col(width=0.74, colour="white", linewidth=0.3) +
  annotate("text", x=0.5, y=1.04, hjust=0, vjust=0, family=PUB_FONT, fontface=3,
           size=(PT_BASE-1.5)/.pt, colour=INK, label=p_lab(chip, prefix="χ²"), parse=TRUE) +
  scale_fill_manual(values=c(desert=SAND, excluded=ROSE, inflamed=PLUM), name=NULL) +
  scale_y_continuous("fraction of tumors", limits=c(0,1.17), breaks=seq(0,1,0.5), expand=expansion(mult=0)) +
  scale_x_discrete(NULL, labels=ADISP) +
  theme_publication(grid="y") +
  theme(axis.text.x=element_text(size=PT_BASE-0.5, colour=INK, angle=20, hjust=1),
        axis.text.y=element_text(size=PT_BASE, colour=INK),
        axis.title.y=element_text(size=PT_AXIS_TITLE, colour=INK, margin=margin(r=1)),
        legend.position="top", legend.justification="left", legend.box.spacing=unit(1,"mm"),
        legend.text=element_text(size=PT_BASE-1, colour=INK), plot.margin=margin(2,2,2,2,"mm"))

## ---- panel d: TGF-beta/stroma signature, an orthogonal marker of the blocked (Integration) floor
# Genes outside the 98-gene panel. Under cohort-median scoring the TGF-beta/stromal
# program tracks the Integration layer inversely (r printed below), so it marks the
# blocked (access-deficit) archetype, consistent with TGF-beta-linked T-cell exclusion
# in IMvigor210. This direction is scorer-dependent.
PG <- unique(toupper(unlist(PANEL)))
tgfb_g <- setdiff(toupper(c("ACTA2","ACTG2","ADAM12","CNN1","COL4A1","COL5A1","COL5A2","COL6A3",
  "COMP","CTGF","FAP","FBN1","FN1","LRRC15","POSTN","PDGFRB","TAGLN","TGFB1","TGFBR2","VCAN",
  "THBS2","SPARC")), PG)
# Supplementary Table 3: the signature genes actually scored (candidate list minus panel genes)
write.csv(data.frame(gene=tgfb_g, measured_in_IMvigor210=tgfb_g %in% rownames(E)),
          "../results/tables/ICI_SuppTable3_tgfb_stroma_signature.csv", row.names=FALSE)
cat(sprintf("TGF-beta/stroma signature: %d genes after removing panel genes (%s)\n", length(tgfb_g),
    paste(intersect(toupper(c("ACTA2","ACTG2","ADAM12","CNN1","COL4A1","COL5A1","COL5A2","COL6A3","COMP","CTGF","FAP","FBN1","FN1","LRRC15","POSTN","PDGFRB","TAGLN","TGFB1","TGFBR2","VCAN","THBS2","SPARC")), PG), collapse=", ")))
DD <- data.frame(arch=arch, tgfb=sub(tgfb_g))
.wc <- wilcox.test(DD$tgfb[arch=="blocked"], DD$tgfb[arch!="blocked"]); pblk <- .wc$p.value
.nc <- sum(arch=="blocked"); .nr <- sum(arch!="blocked")
cliff_tgfb <- as.numeric(2*.wc$statistic/(.nc*.nr) - 1)            # Cliff's delta (effect size)
pd_ <- ggplot(DD, aes(arch, tgfb, fill=arch=="blocked")) +
  geom_hline(yintercept=0, colour=RULE, linewidth=0.3) +
  geom_boxplot(outlier.size=0.4, linewidth=0.3, width=0.62, colour=INK) +
  annotate("text", x=3.1, y=2.62, label="blocked vs rest", hjust=0.5, vjust=1,
           family=PUB_FONT, fontface=3, size=(PT_BASE-2)/.pt, colour=INK) +
  annotate("text", x=3.1, y=2.25, label=paste0(p_lab(pblk), '*","~~"Cliff\'s"~delta~"="~"', sprintf("%.2f", cliff_tgfb), '"'), parse=TRUE,
           hjust=0.5, vjust=1, family=PUB_FONT, size=(PT_BASE-2)/.pt, colour=INK) +
  scale_fill_manual(values=c(`TRUE`=SAND_DEEP, `FALSE`="#EFE7DD"), guide="none") +
  scale_y_continuous("TGF-β / stroma\nsignature (z)", breaks=seq(-1,2,1)) +
  coord_cartesian(ylim=c(-1.6,2.7)) +   # zoom only: every tumor stays in the box statistics
  scale_x_discrete(NULL, labels=ADISP) +
  theme_publication(grid="y") +
  theme(axis.text.x=element_text(size=PT_BASE-0.5, colour=INK, angle=20, hjust=1),
        axis.text.y=element_text(size=PT_BASE, colour=INK),
        axis.title.y=element_text(size=PT_AXIS_TITLE-0.5, colour=INK, margin=margin(r=1)),
        plot.margin=margin(2,3,2,6,"mm"))

## ---- panel e: Execution-impaired archetype split into two subgroups ------------------
nk <- arch=="execution-impaired"
effM <- SM[,"Effector (+)"]; exhM <- SM[,"Exhaustion (−)"]
tex_g <- setdiff(c("LAYN","TNFRSF9","TOX","CXCL13"), PG); tex <- sub(tex_g)
flav <- ifelse(effM[nk] < median(effM), "effector-absent", "primed-but-exhausted")
NK <- rbind(
  data.frame(flavour=flav, feature="Effector (+)",     z=effM[nk]),
  data.frame(flavour=flav, feature="Exhaustion (−)", z=exhM[nk]),   # higher = more exhaustion expressed
  data.frame(flavour=flav, feature="Term-exhaustion\n(LAYN/TNFRSF9)", z=tex[nk]))
NK$feature <- factor(NK$feature, levels=c("Effector (+)","Exhaustion (−)","Term-exhaustion\n(LAYN/TNFRSF9)"))
AGG <- aggregate(z~flavour+feature, NK, median)
ptex <- wilcox.test(tex[nk]~flav)$p.value
nlab <- sprintf("%s (n=%d)", c("effector-absent","primed-but-exhausted"), c(sum(flav=="effector-absent"),sum(flav=="primed-but-exhausted")))
AGG$flavour <- factor(AGG$flavour, c("effector-absent","primed-but-exhausted"), nlab)
pe <- ggplot(AGG, aes(feature, z, fill=flavour)) +
  geom_hline(yintercept=0, colour=RULE, linewidth=0.3) +
  geom_col(position=position_dodge(width=0.72), width=0.64, colour="white", linewidth=0.3) +
  annotate("text", x=3, y=0.95, label=p_lab(ptex), parse=TRUE, hjust=0.5, vjust=1,
           family=PUB_FONT, size=(PT_BASE-2.5)/.pt, colour=INK) +
  scale_fill_manual(values=setNames(c(SAND, PLUM), nlab), name=NULL) +
  scale_y_continuous("median z", limits=c(-0.7,1.0), breaks=seq(-0.5,1,0.5)) +
  scale_x_discrete(NULL) +
  theme_publication(grid="y") +
  theme(axis.text.x=element_text(size=PT_BASE-1.5, colour=INK, lineheight=0.9),
        axis.text.y=element_text(size=PT_BASE, colour=INK),
        axis.title.y=element_text(size=PT_AXIS_TITLE-0.5, colour=INK, margin=margin(r=1)),
        legend.position="top", legend.justification="left", legend.box.spacing=unit(0.5,"mm"),
        legend.text=element_text(size=PT_BASE-1.5, colour=INK), plot.margin=margin(2,2,2,2,"mm"))

tag_th <- theme(plot.tag=element_text(size=PT_PANEL_TAG, face="bold", family=PUB_FONT, colour=INK, hjust=0, vjust=1))
pa <- pa + labs(tag="a") + tag_th; pb <- pb + labs(tag="b") + tag_th; pc <- pc + labs(tag="c") + tag_th
pd_ <- pd_ + labs(tag="d") + tag_th; pe <- pe + labs(tag="e") + tag_th
row2 <- wrap_elements(full=pb) + wrap_elements(full=pc) + plot_layout(widths=c(1.5, 1))
row3 <- wrap_elements(full=pd_) + wrap_elements(full=pe) + plot_layout(widths=c(1, 1.25))
fig <- wrap_elements(full=pa) / row2 / row3 + plot_layout(heights=c(0.9, 1.15, 1.0)) &
  theme(plot.margin=margin(2,2,2,2,"mm"))
save_fig(fig, "Fig7", width_mm=174, height_mm=200, dir="../results/figures/composite")
pn <- setNames(paste0("P",seq_along(levels(arch))), levels(arch))
cat("exemplar patient map (panel a):\n")
for(a in levels(arch)) cat(sprintf("  %s = %-8s sample %s\n", pn[a], a, colnames(E)[ex[a]]))
write.csv(data.frame(patient=pn[levels(arch)], archetype=levels(arch), sample=colnames(E)[ex[levels(arch)]],
          row.names=NULL), "../results/tables/ICI_archetype_exemplars.csv", row.names=FALSE)
cat("done: 5-panel archetype biology figure\n")
cat("VERIFY  n=", length(arch), "  dist: ", paste(names(table(arch)), table(arch), sep="=", collapse=" "), "\n")
cat(sprintf("VERIFY  phenotype chi2 p=%.2e ; TGF-beta BLOCKED vs rest p=%.2e (Cliff d=%.2f) ; exec-impaired ptex=%.2e (ea=%d, pbe=%d)\n",
    chip, pblk, cliff_tgfb, ptex, sum(flav=="effector-absent"), sum(flav=="primed-but-exhausted")))
cat(sprintf("VERIFY  TGF-beta vs Sensory layer r=%.2f ; vs Integration r=%.2f\n",
    cor(DD$tgfb, S, use="complete.obs"), cor(DD$tgfb, I, use="complete.obs")))
