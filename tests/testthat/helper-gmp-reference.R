# Reference computations for the test-whole-number-*.R files.
#
# This file exists because the tests need p-values that are correct by
# construction, from code that shares nothing with RIQITE's own arithmetic.
# Here every score is a whole number held by the gmp package, which adds and
# compares whole numbers of any size without rounding. So a p-value from these
# helpers is the p-value that the listed assignments give for the rank-sum
# statistic itself. The tests call it the reference p-value. It is the exact
# randomization p-value only when every possible assignment is listed.

# Whole-number scores for ranks 1..n. For Wilcoxon the score of rank r is r.
# For Stephenson it is choose(r - 1, s - 1). RIQITE divides these by the
# largest one, and a common positive factor does not change which sums are at
# least as large as another, so the whole numbers define the same test.
ref_scores <- function(n, method.list) {
    if (method.list$name == "Wilcoxon") {
        return(gmp::as.bigz(1:n))
    }
    if (method.list$name == "Stephenson") {
        return(gmp::chooseZ(0:(n - 1), method.list$s - 1))
    }
    stop("ref_scores() knows only Wilcoxon and Stephenson scores")
}

# The ranks of the treated units under the hypothesis H_{k,c}: the k-th
# smallest effect is at most c. This repeats the definition in the paper and
# in min_stat(): subtract c from every treated outcome, except that the
# min(m, n - k) treated units with the largest outcomes may have any effect,
# so they get the lowest ranks. It is written out here so that the reference
# does not call the code under test.
ref_treated_ranks <- function(Z, Y, k, c) {
    n <- length(Y)
    m <- sum(Z)
    r <- rank(Y, ties.method = "first")
    sorted_units <- order(r)
    sorted_treated <- sorted_units[Z[sorted_units] == 1]
    xi <- rep(c, n)
    if (k < n) {
        xi[sorted_treated[(m + 1 - min(m, n - k)):m]] <- Inf
    }
    rank(Y - Z * xi, ties.method = "first")[Z == 1]
}

# ref_null() returns the statistic, with no rounding, for each column of Z.perm
# (an n by N matrix of 0s and 1s in which row r stands for rank r).
ref_null <- function(Z.perm, scores) {
    do.call("c", lapply(seq_len(ncol(Z.perm)), function(j) {
        sum(scores[Z.perm[, j] == 1])
    }))
}

# The reference p-value for H_{k,c}: the proportion of the assignments in Z.perm
# whose statistic is at least as large as the observed one.
ref_pval <- function(Z, Y, k, c, method.list, Z.perm, null = NULL) {
    scores <- ref_scores(length(Y), method.list)
    if (is.null(null)) {
        null <- ref_null(Z.perm, scores)
    }
    observed <- sum(scores[ref_treated_ranks(Z, Y, k, c)])
    mean(null >= observed)
}

# A whole number in RIQITE's pieces as a gmp number, for comparison in tests. x
# is a matrix with one number in each row. Column j holds digit j of the number
# in base 2^32, lowest digit first.
ref_as_bigz <- function(x) {
    out <- gmp::as.bigz(rep(0, nrow(x)))
    for (j in ncol(x):1) {
        out <- out * gmp::as.bigz(2)^32 + gmp::as.bigz(unclass(x)[, j])
    }
    out
}

# Every assignment of m treated units among n, one in each column.
all_assignments <- function(n, m) {
    assign_CRE(n, m, Inf)
}
