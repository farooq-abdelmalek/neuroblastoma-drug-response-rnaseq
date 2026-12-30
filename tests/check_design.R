#!/usr/bin/env Rscript
# Reproduce the Phase 2 checks using base R. This file never reads expression data.
# From the repository root, run Rscript --vanilla tests/check_design.R metadata/GSE104526_design.tsv
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the path to GSE104526_design.tsv")
options(contrasts = c("contr.treatment", "contr.poly"), width = 110)
d <- read.delim(args[[1]], stringsAsFactors = FALSE, check.names = FALSE,
                colClasses = "character", na.strings = c("", "NA"), quote = "")
assert <- function(ok, message) {
    if (!isTRUE(ok)) stop(message, call. = FALSE)
}

# Public accession map verified against the Phase 1 ENA snapshot and GEO.
# Match by GSM. The title suffix does not identify a plate or paired culture.
expected <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
gsm biosample experiment run geo_title spots fastq_bytes
GSM2802847 SAMN07732114 SRX3240039 SRR6127388 TX-4hr-1 19652946 934754263
GSM2802848 SAMN07732113 SRX3240040 SRR6127389 TX-24hr-1 19493936 927500106
GSM2802849 SAMN07732112 SRX3240041 SRR6127390 VEH-24hr-1 25967903 1237566730
GSM2802850 SAMN07732111 SRX3240042 SRR6127391 VEH-24hr-2 22162999 1053317874
GSM2802851 SAMN07732110 SRX3240043 SRR6127392 TX-24hr-2 20436958 972909956
GSM2802852 SAMN07732109 SRX3240044 SRR6127393 VEH-4hr-1 19200429 915487231
GSM2802853 SAMN07732108 SRX3240045 SRR6127394 VEH-4hr-2 25446491 1208558943
GSM2802854 SAMN07732107 SRX3240046 SRR6127395 TX-4hr-2 24223015 1149166941
GSM2802855 SAMN07732106 SRX3240047 SRR6127396 VEH-4hr-3 16972886 787336873
GSM2802856 SAMN07732105 SRX3240048 SRR6127397 VEH-4hr-4 19017786 881233458
GSM2802857 SAMN07732104 SRX3240049 SRR6127398 TX-4hr-3 17383802 811065525
GSM2802858 SAMN07732103 SRX3240050 SRR6127399 TX-4hr-4 26902069 1243770189
GSM2802859 SAMN07732102 SRX3240051 SRR6127400 VEH-24hr-3 21203366 983643038
GSM2802860 SAMN07732101 SRX3240052 SRR6127401 VEH-24hr-4 20007979 929977164
GSM2802861 SAMN07732100 SRX3240053 SRR6127402 TX-24hr-3 20987158 973955437
GSM2802862 SAMN07732099 SRX3240054 SRR6127403 TX-24hr-4 21134590 989666049
")

validate <- function(a) {
    schema <- c("gsm", "biosample", "experiment", "run", "geo_title", "hours",
                "drug", "label", "spots", "bases", "fastq_bytes")
    assert(identical(names(a), schema), "schema mismatch")
    assert(nrow(a) == 16L && !anyNA(a), "missing rows or values")
    for (field in schema[1:5]) {
        assert(!anyDuplicated(a[[field]]), paste("duplicate", field))
    }
    assert(setequal(a$gsm, expected$gsm), "GSM mismatch")
    ref <- expected[match(a$gsm, expected$gsm), ]
    assert(all(a$geo_title == ref$geo_title), "GEO title mismatch")
    assert(all(a$experiment == ref$experiment) && all(a$biosample == ref$biosample) &&
           all(a$run == ref$run), "archive ID mismatch")
    assert(all(a$hours %in% c("4", "24")) &&
           all(a$drug %in% c("DMSO", "HCI2509")) &&
           all(a$label %in% as.character(1:4)), "invalid factor label")
    tag <- paste0(ifelse(a$drug == "DMSO", "VEH", "TX"), "-", a$hours, "hr-", a$label)
    assert(all(tag == a$geo_title), "factor and title disagree")
    for (v in schema[9:11]) {
        assert(all(grepl("^[1-9][0-9]*$", a[[v]])), "invalid archive number")
        a[[v]] <- as.numeric(a[[v]])
    }
    assert(all(a$spots == ref$spots) && all(a$fastq_bytes == ref$fastq_bytes) &&
           all(a$bases == 50 * a$spots) && sum(a$spots) == 340194313 &&
           sum(a$fastq_bytes) == 15999909777, "archive totals changed")
    a$time <- factor(paste0("h", a$hours), levels = c("h4", "h24"))
    a$drug <- factor(a$drug, levels = c("DMSO", "HCI2509"))
    assert(all(table(a$time, a$drug) == 4L), "unbalanced original design")
    rownames(a) <- a$gsm
    a
}

design <- function(a, formula = ~ time * drug) {
    x <- model.matrix(formula, a)
    assert(nrow(x) == nrow(a), "samples omitted")
    assert(qr(x)$rank == ncol(x), "rank deficient")
    assert(nrow(x) > ncol(x), "no residual degrees of freedom")
    x
}

a <- validate(d)
X <- design(a)
assert(identical(colnames(X), c("(Intercept)", "timeh24", "drugHCI2509",
                               "timeh24:drugHCI2509")), "column order changed")
assert(identical(rownames(X), a$gsm), "metadata order mismatch")
assert(all(design(validate(d[16:1, ]))[a$gsm, ] == X), "row order affects design")
# Construct each effect from group rows to avoid a hidden coefficient-order error.
groups <- c("h4_DMSO", "h4_HCI2509", "h24_DMSO", "h24_HCI2509")
key <- paste(a$time, a$drug, sep = "_")
G <- X[match(groups, key), , drop = FALSE]
rownames(G) <- groups
assert(all(X == G[key, ]), "a group has incompatible rows")
C <- rbind(interaction = c(1, -1, -1, 1),
           at_4h = c(-1, 1, 0, 0),
           at_24h = c(0, 0, -1, 1))
colnames(C) <- groups
K <- C %*% G
assert(all(K == rbind(c(0,0,0,1), c(0,0,1,0), c(0,0,1,1))), "wrong coefficients")
assert(all(K["at_24h", ] - K["at_4h", ] == K["interaction", ]), "sign error")
cat("Phase 2 | GSE104526 | design only\n")
cat("GEO, BioSample, experiment and run IDs: 16 distinct values per field\n")
cat("Spots:", sum(a$spots), "| listing bytes:", sprintf("%.0f", sum(a$fastq_bytes)), "\n")
print(table(a$time, a$drug, dnn = c("time", "drug")))
cat("Design rows (each occurs four times)\n")
print(G)
cat("Rank:", qr(X)$rank, "of", ncol(X), "| residual df:", nrow(X) - qr(X)$rank, "\n")
cat("Contrasts in group order\n")
print(C)
cat("Contrasts in coefficient order\n")
print(K)

# These numbers are constructed log2 cell means, not read counts or measurements.
mock <- rbind(same_with_drift = c(5, 6, 8, 9),
              larger_late = c(5, 6, 8, 10),
              weaker_late = c(5, 3, 8, 7),
              reversal = c(5, 6, 8, 7))
target <- rbind(c(0,1,1), c(1,1,2), c(1,-2,-1), c(-2,1,-1))
observed <- t(apply(mock, 1, function(m) {
    beta <- solve(G, m)
    as.numeric(K %*% beta)
}))
colnames(observed) <- rownames(K)
assert(all(abs(observed - target) < 1e-10), "synthetic effect test failed")
cat("Synthetic sign tests | illustrative log2 effects only\n")
print(observed)

# Planning illustration: independent observations with common variance sigma^2.
# These ratios illustrate contrast precision. The negative-binomial model estimates gene-specific SEs.
ratio <- sqrt(diag(K %*% solve(crossprod(X)) %*% t(K)))
assert(max(abs(ratio - c(1, sqrt(0.5), sqrt(0.5)))) < 1e-10, "SE illustration changed")
cat("Equal-variance illustration, SE / sigma\n")
print(round(ratio, 4))
assert(all(vapply(seq_len(nrow(a)), function(i) {
    m <- design(a[-i, , drop = FALSE])
    qr(m)$rank == 4L && nrow(m) - qr(m)$rank == 11L
}, logical(1))), "single-omission test failed")
cat("All 16 single-omission designs retain rank 4 and 11 residual df.\n")

# Reject specific failure modes. An unrelated error does not count as a pass.
rejection <- function(expr, expected_message) {
    actual <- tryCatch({force(expr); ""}, error = function(e) conditionMessage(e))
    assert(identical(actual, expected_message), paste("expected", expected_message, "got", actual))
}
bad <- d; bad$run[2] <- bad$run[1]
rejection(validate(bad), "duplicate run")
bad <- d; bad$gsm[2] <- bad$gsm[1]
rejection(validate(bad), "duplicate gsm")
bad <- d; bad$drug[1] <- "DMSO"
rejection(validate(bad), "factor and title disagree")
bad <- d; bad$hours[1] <- "12"
rejection(validate(bad), "invalid factor label")
bad <- d; bad$biosample[1:2] <- rev(bad$biosample[1:2])
rejection(validate(bad), "archive ID mismatch")
bad <- d; bad$geo_title[1] <- NA_character_
rejection(validate(bad), "missing rows or values")
bad <- d; bad$bases[1] <- "50"
rejection(validate(bad), "archive totals changed")
rejection(design(a[key != "h24_HCI2509", ]), "rank deficient")
bad <- a; bad$mock_batch <- factor(key)
rejection(design(bad, ~ mock_batch + time * drug), "rank deficient")
cat("PASS | 9 error cases rejected for the expected reasons.\n")
cat("PASS | metadata and contrast algebra. No expression files or fitted biological models.\n")
