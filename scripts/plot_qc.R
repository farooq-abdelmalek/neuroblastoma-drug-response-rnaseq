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
png("docs/figures/lane-qc.png",width=2160,height=1512,res=144,bg="white")
pushViewport(viewport(xscale=c(0,1080),yscale=c(756,0)))
u <- function(x) unit(x,"native")
ink <- "#132D40"; muted <- "#445C70"
palette <- c("#126699","#B64A16")
label <- function(x,y,value,size=11,col=ink,bold=FALSE,just="left") {
    grid.text(value,u(x),u(y),just=just,
              gp=gpar(fontsize=size,col=col,fontfamily="sans",fontface=if(bold) "bold" else "plain"))
}
line <- function(a,b,c,d,col="#CFDCE4",style=1) {
    grid.lines(u(c(a,c)),u(c(b,d)),gp=gpar(col=col,lty=style,lwd=1.1))
}
dot <- function(x,y,lane) {
    grid.points(u(x),u(y),pch=c(16,17)[lane],size=unit(4,"mm"),gp=gpar(col=palette[lane]))
}
label(32,32,"Sequencing quality across lanes",21,bold=TRUE)
label(32,63,"GSE104526    /    16 single-end RNA-seq libraries    /    50 bp",12,muted)
for (j in 1:2) {
    x <- 840+110*(j-1)
    dot(x,40,j)
    label(x+12,40,paste("Lane",j),12,palette[j],TRUE)
}
label(32,110,"Treatment",12,bold=TRUE)
label(175,110,"Library",12,bold=TRUE)
label(318,110,"Worst tile quality deficit (Phred)",12,bold=TRUE)
label(720,110,"Estimated duplication (%)",12,bold=TRUE)
left <- function(v) 318+v*15.3
right <- function(v) 720+(v-38)*19
for (j in 0:3) {
    y <- 163+133*j
    if (j%%2==0) grid.rect(u(540),u(y+52),width=u(1040),height=u(126),gp=gpar(fill="#F2F6F9",col=NA))
    label(32,y+35,c("DMSO","HCI-2509")[1+j%%2],12,bold=TRUE)
    label(32,y+63,if(j<2) "4 hours" else "24 hours",11,muted)
}
for (i in seq(0,20,5)) {
    line(left(i),151,left(i),678)
    label(left(i),136,i,10,muted,just="centre")
}
for (i in c(40,45,50)) {
    line(right(i),151,right(i),678)
    label(right(i),136,i,10,muted,just="centre")
}
for (x in c(left(10),right(50))) line(x,151,x,678,"#586D7E",2)
for (i in 1:16) {
    y <- 169+133*((i-1)%/%4)+30*((i-1)%%4)
    lane <- l$lane[i]
    label(175,y,d$run[i],11)
    vals <- c(-q$worst_delta_q[i],q$duplication_pct[i])
    xs <- c(left(vals[1]),right(vals[2]))
    for (j in 1:2) {
        dot(xs[j],y,lane)
        before <- (j==1 && vals[j]<10) || (j==2 && vals[j]>47.5 && vals[j]<50)
        label(xs[j]+if(before) -10 else 10,y,sprintf("%.2f",vals[j]),10,palette[lane],TRUE,
              if(before) "right" else "left")
    }
}
line(26,688,1054,688)
label(32,709,"Each row represents one library. Dashed lines mark FastQC 0.12.1 failure thresholds.",11,muted)
label(32,733,"Tile deficit is the largest drop from the cycle average. High duplication alone cannot identify PCR artifacts.",11,muted)
popViewport()
invisible(dev.off())
