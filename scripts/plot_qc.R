# Rebuild from repository root with base R. Every plotted point is a library.
library(grid)
d <- read.delim("metadata/GSE104526_design.tsv", colClasses="character")
q <- read.delim("metadata/qc/raw_metrics.tsv")
l <- read.delim("metadata/qc/lane_counts.tsv")
stopifnot(nrow(d)==16, nrow(q)==16, nrow(l)==16, !anyDuplicated(d$run),
          setequal(d$run,q$run), setequal(d$run,l$run))
d <- d[order(as.integer(d$hours), d$drug, d$label),]
q <- q[match(d$run,q$run),]
l <- l[match(d$run,l$run),]
stopifnot(all(q$group==d$geo_title), all(q$first_lane==l$lane),
          all(l$reads==as.numeric(d$spots)), all(table(d$hours,d$drug,l$lane)==2),
          all(q$duplication_pct>=38 & q$duplication_pct<=54), all(abs(q$worst_delta_q)<=20))
dir.create("docs/figures",showWarnings=FALSE)
paper <- "#F4F2ED"
ink <- "#1A1A1A"
blue <- "#326681"
muted <- "#555555"
rule <- "#B4B4B4"
title_font <- "serif"
body_font <- "sans"
number_font <- "mono"
if (capabilities("cairo") && .Platform$OS.type=="windows") {
    title_font <- "Georgia"
    body_font <- "Arial"
    number_font <- "Consolas"
} else if (.Platform$OS.type=="windows") {
    windowsFonts(Title=windowsFont("Georgia"), Body=windowsFont("Arial"),
                 Number=windowsFont("Consolas"))
    title_font <- "Title"
    body_font <- "Body"
    number_font <- "Number"
}
png("docs/figures/lane-qc.png",width=2160,height=1740,res=144,bg=paper,
    type=if(capabilities("cairo")) "cairo" else getOption("bitmapType","windows"))
pushViewport(viewport(xscale=c(0,2160),yscale=c(1740,0)))
u <- function(x) unit(x,"native")
label <- function(x,y,value,size=34,family=body_font,bold=FALSE,col=ink,just="left") {
    grid.text(value,u(x),u(y),just=just,
              gp=gpar(fontsize=size/2,col=col,fontfamily=family,fontface=if(bold) "bold" else "plain"))
}
line <- function(a,b,c,d,col=rule,style=1,width=1.1) {
    grid.lines(u(c(a,c)),u(c(b,d)),gp=gpar(col=col,lty=style,lwd=width))
}
dot <- function(x,y,lane,color=ink) {
    grid.circle(u(x),u(y),r=unit(11,"native"),
                gp=gpar(fill=c(color,paper)[lane],col=color,lwd=3))
}
label(96,74,"NGP    /    BULK RNA-SEQ",28,bold=TRUE)
label(808,74,"RAW READ QUALITY",28,bold=TRUE)
label(2064,74,"GSE104526     /     FIG. 02",29,number_font,just="right")
line(96,118,2064,118,ink,width=2)
label(90,215,"Sequencing quality across lanes",82,title_font,TRUE)
label(96,313,"Lane 1 has larger tile quality deficits. Two treated libraries on lane 2 exceed 50% estimated duplication.",38,col=muted)
line(96,384,2064,384,ink)
label(96,452,"A /   LIBRARIES",29,bold=TRUE)
label(662,452,"B /   WORST TILE DEFICIT",29,bold=TRUE)
label(1430,452,"C /   DUPLICATION",29,bold=TRUE)
for (i in 1:2) {
    x <- 108+210*(i-1)
    dot(x,524,i)
    label(x+28,524,paste("Lane",i),31)
}
left <- function(v) 662+v*24
right <- function(v) 1430+(v-38)*29
for (j in seq(0,20,5)) {
    line(left(j),575,left(j),1590,if(j==10) muted else rule,if(j==10) 2 else 1)
    label(left(j),524,j,32,number_font,col=muted,just="centre")
}
for (j in c(40,45,50)) {
    line(right(j),575,right(j),1590,if(j==50) muted else rule,if(j==50) 2 else 1)
    label(right(j),524,j,32,number_font,col=muted,just="centre")
}
label(1320,524,"Phred",32,number_font,col=muted,just="right")
label(2064,524,"%",32,number_font,col=muted,just="right")
for (j in 0:3) {
    y <- 575+j*254
    line(96,y,2064,y)
    label(96,y+95,c("DMSO","HCI-2509")[1+j%%2],35,bold=TRUE,col=c(ink,blue)[1+j%%2])
    label(96,y+151,if(j<2) "4 hours" else "24 hours",32,col=muted)
}
for (i in 1:16) {
    y <- 617+254*((i-1)%/%4)+56*((i-1)%%4)
    lane <- l$lane[i]
    label(345,y,d$run[i],35,number_font)
    vals <- c(-q$worst_delta_q[i],q$duplication_pct[i])
    color <- if (d$drug[i]=="HCI2509") blue else ink
    dot(left(vals[1]),y,lane,color)
    dot(right(vals[2]),y,lane,color)
    label(1320,y,sprintf("%.2f",vals[1]),35,number_font,just="right")
    label(2064,y,sprintf("%.2f",vals[2]),35,number_font,just="right")
}
line(96,1591,2064,1591,ink)
label(96,1641,"Dashed lines mark FastQC failure thresholds. Tile deficit is the largest drop from the cycle average.",32,col=muted)
label(96,1693,"Each row represents one library. High duplication alone cannot identify PCR artifacts.",32,col=muted)
popViewport()
invisible(dev.off())
