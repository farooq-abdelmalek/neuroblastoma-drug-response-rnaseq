# Separate base-R implementation. No project analysis helpers or fitted objects.
tsv <- function(path) {
    if (inherits(path,"connection")) {
        on.exit(close(path))
        return(read.delim(text=readLines(path),quote="",check.names=FALSE))
    }
    read.delim(file.path("metadata",path),quote="",check.names=FALSE)
}

near <- function(x,y,tol=1e-9,floor=1) {
    stopifnot(length(x)==length(y), !any(is.nan(x)), !any(is.nan(y)),
              identical(is.na(x),is.na(y)))
    ok <- !is.na(x)
    stopifnot(all(is.finite(x[ok])),all(is.finite(y[ok])),
              all(abs(x[ok]-y[ok]) <= tol*pmax(abs(y[ok]),floor)))
}

# Reconstruct the filter from mean abundance and raw probabilities, before
# consulting the missingness pattern. See DESeq2 results.R, pvalueAdjustment.
filter_mean <- function(mu,p) {
    stopifnot(length(mu)==length(p),all(mu>0),all(is.finite(mu)),all(p>=0 & p<=1))
    grid <- seq(0,.95,length.out=50)
    cuts <- quantile(mu,grid,names=FALSE)
    n <- vapply(cuts,function(cut) sum(p.adjust(p[mu>=cut],"BH")<.05),numeric(1))
    if (max(n)<=10) return(cuts[1])
    fit <- lowess(grid,n,f=.2)$y
    limit <- max(fit)-sqrt(mean((n-fit)[n>0]^2))
    cuts[which(n>limit)[1]]
}

design <- function() {
    d <- tsv("GSE104526_design.tsv")
    lanes <- tsv("qc/lane_counts.tsv")
    q <- tsv("quantification/primary_qc.tsv")
    for (v in list(d$gsm,d$biosample,d$experiment,d$run,lanes$run,q$run))
        stopifnot(length(v)==16,!anyNA(v),!anyDuplicated(v))
    lanes <- lanes[match(d$run,lanes$run),]
    q <- q[match(d$run,q$run),]
    d$lane <- lanes$lane
    stopifnot(all(q$gsm==d$gsm),all(q$hours==d$hours),all(q$drug==d$drug),
              all(q$lane==d$lane),all(q$reads==lanes$reads),all(q$reads==d$spots),
              all(q$reads==q$mapped+q$decoy+q$remaining),all(d$bases==50*d$spots),
              sum(q$reads)==340194313,sum(q$mapped)==316130867,
              all(table(d$hours,d$drug,d$lane)==2),
              all(paste0(ifelse(d$drug=="DMSO","VEH","TX"),"-",d$hours,
                         "hr-",d$label)==d$geo_title))
    X <- with(d,cbind(1,lane==2,hours==24,drug=="HCI2509",hours==24 & drug=="HCI2509"))
    stopifnot(qr(X)$rank==5,all(sapply(1:16,function(j) qr(X[-j,])$rank)==5))
    cat("PASS: 16 libraries, 340194313 reads, rank 5, 11 residual df, rank 5 after every omission\n")
    d
}

check_table <- function(x,q,informative) {
    ok <- !is.na(x$p)
    stopifnot(all(x$se[ok]>0),all(x$p[ok]>=0 & x$p[ok]<=1),
              all(is.finite(x$stat[ok])),all(is.finite(x$log2FC[ok])),
              all(is.na(x$stat[!ok])),all(is.na(x$log2FC[!ok])),all(is.na(x$se[!ok])),
              all(x$status==ifelse(!ok,"all_zero",ifelse(is.na(q),"filtered","tested"))),
              identical(x$informative,ifelse(ok,informative,NA)),
              identical(x$discovery,q<=.05))
    near(x$stat,x$log2FC/x$se)
    near(x$lo95,x$log2FC-qnorm(.975)*x$se)
    near(x$hi95,x$log2FC+qnorm(.975)*x$se)
    near(x$p,2*pnorm(-abs(x$stat)),floor=1e-300)
    near(x$padj,q,floor=1e-300)
}

check_fit <- function(read,ids,counts,d,primary=FALSE) {
    z <- read(if (primary) "diagnostics" else "zeros")
    a <- read("interaction")
    b <- read("h4")
    c <- read("h24")
    for (x in list(z,a,b,c)) stopifnot(identical(x$gene_id,ids))
    stopifnot(identical(colnames(counts),d$run),all(is.finite(counts)),all(counts>=0))
    empty <- function(time,drug)
        rowSums(counts[,d$hours==time & d$drug==drug,drop=FALSE])==0
    stopifnot(all(z$zero_4_vehicle==empty(4,"DMSO")),all(z$zero_4_drug==empty(4,"HCI2509")),
              all(z$zero_24_vehicle==empty(24,"DMSO")),all(z$zero_24_drug==empty(24,"HCI2509")))
    early <- !(z$zero_4_vehicle & z$zero_4_drug)
    late <- !(z$zero_24_vehicle & z$zero_24_drug)
    ok <- early | late
    for (x in list(a,b,c)) stopifnot(all(is.na(x$p)==!ok),all(is.na(x$se)==!ok),
                                      all(is.na(x$log2FC)==!ok))
    stopifnot(all(z$baseMean[!ok]==0),max(abs(c$log2FC[ok]-b$log2FC[ok]-a$log2FC[ok]))<1e-5)
    cut <- filter_mean(z$baseMean[ok],a$p[ok])
    keep <- ok & z$baseMean>=cut
    q <- rep(NA_real_,length(ids))
    q[keep] <- p.adjust(a$p[keep],"BH")
    # Keep both slots for every gene, even when a refit lost all its counts.
    pooled <- matrix(p.adjust(c(b$p,c$p),"BH",n=2*length(ids)),ncol=2)
    check_table(a,q,early & late)
    check_table(b,pooled[,1],early)
    check_table(c,pooled[,2],late)
    if (primary) {
        near(z$baseMean,rowMeans(counts))
        near(cut,2.7462974686448)
        stopifnot(all(ok),sum(keep)==14039,sum(!a$informative)==978,all(z$converged),
                  all(z$cook_flag==(z$max_cook>qf(.99,5,11))),sum(z$cook_flag)==14)
    }
    list(i=a,early=b,late=c,hit=which(q<=.05),diag=z)
}

primary_check <- function(d,genes) {
    read <- function(name) tsv(paste0("de/",name,".tsv.xz"))
    y <- matrix(NA_real_,nrow(genes),16,dimnames=list(NULL,d$run))
    for (h in c(4,24)) for (drug in c("HCI2509","DMSO")) {
        block <- read(paste0("normalized_",drug,"_",h))
        stopifnot(identical(block$gene_id,genes$gene_id),
                  setequal(names(block)[-1],d$run[d$drug==drug & d$hours==h]))
        y[,names(block)[-1]] <- as.matrix(block[-1])
    }
    fit <- check_fit(read,genes$gene_id,y,d,TRUE)
    a <- fit$i$discovery %in% TRUE
    b <- fit$early$discovery
    c <- fit$late$discovery
    flag <- fit$diag$cook_flag & a
    stopifnot(sum(a)==6294,sum(a & fit$i$log2FC>0)==3153,sum(a & fit$i$log2FC<0)==3141,
              sum(b)==3023,sum(c)==7930,sum(!b & c)==5710,sum(!b & c & !a)==1471,
              sum(!b & c & is.na(fit$i$padj))==26,sum(a & !b & !c)==244,
              all(fit$i$informative[a]),identical(genes$symbol[flag],"KLF5"),
              identical(fit$diag$cook_run[flag],"SRR6127400"))
    for (sym in c("MYCN","TP53","KLF5")) {
        j <- which(genes$symbol==sym)
        stopifnot(length(j)==1,a[j])
        cat(sprintf("%s: ratios %.4f, %.4f. Interaction %.4f [%.4f, %.4f], BH %.4g\n",
                    sym,2^fit$early$log2FC[j],2^fit$late$log2FC[j],fit$i$log2FC[j],
                    fit$i$lo95[j],fit$i$hi95[j],fit$i$padj[j]))
    }
    cat("PASS: 6294 primary discoveries, 3023 at 4 h, 7930 at 24 h\n")
    fit$counts <- y
    fit
}

fragment_check <- function(d,ids,fit) {
    same <- retained <- fit$hit
    for (bp in c(140,190)) {
        read <- function(name) tsv(paste0("fragment_fit/",bp,"_",name,".tsv.xz"))
        y <- read("counts")
        stopifnot(identical(y$gene_id,ids))
        nextfit <- check_fit(read,ids,as.matrix(y[-1]),d)
        same <- intersect(same,which(nextfit$i$informative & fit$i$log2FC*nextfit$i$log2FC>0))
        retained <- intersect(retained,nextfit$hit)
    }
    stopifnot(length(same)==6291,length(retained)==5787,all(retained %in% same))
    cat("PASS: 6291 directions and 5787 calls retained across fragment assumptions\n")
}

omission_check <- function(d,genes,fit,zip) {
    tab <- tsv("omission/interaction.tsv.xz")
    j <- fit$hit
    stopifnot(identical(tab$gene_id,genes$gene_id),identical(which(tab$phase9_interaction),j))
    near(tab$baseline[j],fit$i$log2FC[j])
    stable <- function(lo,hi) lo*fit$i$log2FC[j]>0 & hi*fit$i$log2FC[j]>0
    stopifnot(sum(tab$shared[j]==16 & stable(tab$minimum[j],tab$maximum[j]))==6292)
    if (is.null(zip)) {
        cat("PASS: 6292 stable directions from archived ranges. Per-fit ZIP not supplied.\n")
        return(invisible(NULL))
    }
    stopifnot(!anyDuplicated(unzip(zip,list=TRUE)$Name))
    effects <- matrix(NA_real_,length(j),16)
    calls <- integer(length(j))
    for (k in seq_along(d$run)) {
        run <- d$run[k]
        read <- function(name) tsv(unz(zip,paste0(run,"/",name,".tsv"),open="r"))
        alt <- check_fit(read,genes$gene_id,fit$counts[,-k],d[-k,])
        calls <- calls + (j %in% alt$hit)
        effects[,k] <- ifelse(alt$i$informative[j],alt$i$log2FC[j],NA_real_)
    }
    near(apply(effects,1,min,na.rm=TRUE),tab$minimum[j])
    near(apply(effects,1,max,na.rm=TRUE),tab$maximum[j])
    match_sign <- effects*fit$i$log2FC[j]>0
    stopifnot(all(rowSums(!is.na(effects))==tab$shared[j]),
              sum(rowSums(match_sign,na.rm=TRUE)==16)==6292,sum(calls==16)==5272)
    klf5 <- effects[genes$symbol[j]=="KLF5",d$run=="SRR6127400"]
    stopifnot(round(klf5,3)==-.372)
    cat("PASS: 16 individual omission fits, 6292 stable directions, 5272 retained calls\n")
}

# Evaluate the running sum at every ranked position, including nonmembers.
curve <- function(stats,index) {
    n <- length(stats)
    stopifnot(!anyDuplicated(index),all(index %in% seq_len(n)),length(index)<n,
              !is.unsorted(index))
    mass <- sum(abs(stats[index]))
    stopifnot(mass>0)
    steps <- rep(-1/(n-length(index)),n)
    steps[index] <- abs(stats[index])/mass
    y <- cumsum(steps)
    if (abs(max(y)+min(y))<1e-14) return(list(es=0,edge=character()))
    if (max(y)> -min(y)) {
        k <- which.max(y)
        edge <- index[index<=k]
    } else {
        k <- which.min(y)
        edge <- rev(index[index>k])
    }
    list(es=y[k],edge=names(stats)[edge])
}

pathway_check <- function(fit) {
    id <- sub("[.][0-9]+$","",fit$i$gene_id)
    s <- setNames(fit$i$stat,id)
    stopifnot(!anyDuplicated(id),all(grepl("^ENSG[0-9]{11}$",id)),all(is.finite(s)))
    s <- s[order(-s,id,method="radix")]
    map <- tsv("reactome/v98_human.tsv.gz")
    loc <- match(map$gene_id,names(s))
    groups <- lapply(split(loc,map$pathway_id),function(x) sort(unique(x)))
    groups <- groups[lengths(groups)>=15 & lengths(groups)<=500]
    p <- tsv("pathways/results.tsv")
    raw <- tsv("pathways/fgsea.tsv.xz")
    stopifnot(nrow(p)==1403,!anyDuplicated(p$pathway),setequal(names(groups),p$pathway),
              nrow(raw)==1403,setequal(raw$pathway,p$pathway))
    raw <- raw[match(p$pathway,raw$pathway),]
    stopifnot(all(raw$pval>0 & raw$pval<=1),all(raw$ES*raw$NES>0),
              identical(raw$leadingEdge,p$leadingEdge))
    for (v in c("size","ES","NES","pval","padj")) near(raw[[v]],p[[v]],floor=1e-300)
    q <- p.adjust(raw$pval,"BH")
    near(p$padj,q,floor=1e-300)
    edges <- lapply(groups,function(ix) curve(s,ix))
    for (i in seq_len(nrow(p))) {
        key <- p$pathway[i]
        res <- edges[[key]]
        near(p$ES[i],res$es)
        stopifnot(p$size[i]==length(groups[[key]]),p$leading_n[i]==length(res$edge),
                  p$leadingEdge[i]==paste(res$edge,collapse=","))
    }
    focus <- c("R-HSA-69481","R-HSA-3700989")
    f <- match(focus,p$pathway)
    stopifnot(sum(q<=.05)==415,sum(q<=.05 & p$NES>0)==389,
              all(q[f]<=.05),all(p$NES[f]>0),all(p$leading_n[f]==c(88,114)),
              length(intersect(edges[[focus[1]]]$edge,edges[[focus[2]]]$edge))==16)
    cat("PASS: 1403 observed scores, leading edges and BH values, 415 calls, 16 shared focal genes\n")
}

main <- function(args) {
    if (length(args)>1) stop("Usage: Rscript --vanilla scripts/audit_study.R [omission.zip]")
    d <- design()
    g <- tsv("de/symbols.tsv")
    stopifnot(nrow(g)==17845,!anyDuplicated(g$gene_id))
    fit <- primary_check(d,g)
    fragment_check(d,g$gene_id,fit)
    pathway_check(fit)
    omission_check(d,g,fit,if (length(args)) args[1] else NULL)
    cat("PASS: archived estimates only. No raw-data reanalysis or model refit.\n")
}
if (sys.nframe()==0) main(commandArgs(TRUE))
