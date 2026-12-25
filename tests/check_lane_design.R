# Full-header lane evidence, identities and contrast checks. No expression measurements.
options(contrasts = c("contr.treatment", "contr.poly"))
d <- read.delim("metadata/GSE104526_design.tsv", colClasses = "character")
m <- read.delim("metadata/qc/raw_metrics.tsv", colClasses = "character")
lanes <- read.delim("metadata/qc/lane_counts.tsv", colClasses = "character")
align_runs <- function(a) {
    stopifnot(nrow(a) == 16L, !anyNA(a), !anyDuplicated(a$run),
              identical(sort(a$run), sort(d$run)))
    a[match(d$run, a$run), , drop = FALSE]
}
m <- align_runs(m)
lanes <- align_runs(lanes)
stopifnot(identical(d$spots, lanes$reads), identical(lanes$reads, m$reads),
          identical(lanes$lane, m$first_lane), identical(m$group, d$geo_title),
          all(lanes$instrument == "HWI-ST1309R"), all(lanes$machine_run == "166"),
          all(lanes$flowcell == "C25ATACXX"))
for (field in c("instrument", "machine_run", "flowcell")) {
    stopifnot(identical(lanes[[field]], m[[field]]))
}
d$lane <- factor(lanes$lane, levels = c("1","2"))
totals <- tapply(as.numeric(lanes$reads), d$lane, sum)
stopifnot(all(totals == c(176584677, 163609636)), sum(totals) == 340194313)
print(totals)
d$time <- factor(d$hours, levels = c("4", "24"))
d$drug <- factor(d$drug, levels = c("DMSO", "HCI2509"))
stopifnot(all(table(d$lane, d$time, d$drug) == 2L))
x <- model.matrix(~ lane + time * drug, d)
stopifnot(identical(colnames(x), c("(Intercept)", "lane2", "time24",
                                  "drugHCI2509", "time24:drugHCI2509")))
stopifnot(qr(x)$rank == 5L, nrow(x) - qr(x)$rank == 11L)
stopifnot(all(vapply(seq_len(nrow(x)), function(i) qr(x[-i, ])$rank == 5L, logical(1))))
for (l in levels(d$lane)) {
    pick <- function(t, g) colMeans(x[d$lane == l & d$time == t & d$drug == g, , drop=FALSE])
    early <- pick("4", "HCI2509") - pick("4", "DMSO")
    late <- pick("24", "HCI2509") - pick("24", "DMSO")
    stopifnot(all(early == c(0,0,0,1,0)), all(late == c(0,0,0,1,1)),
              all(late - early == c(0,0,0,0,1)))
}
print(table(d$lane, d$time, d$drug))
print(colnames(x))
cat("PASS: full-header lane design rank 5/5, residual df 11, full rank after every single omission, contrasts verified in both lanes.\n")
