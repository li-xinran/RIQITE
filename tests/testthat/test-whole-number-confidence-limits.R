# Tests that confidence limits from rank-sum statistics are computed without
# rounding.
#
# conf_quant_larger() never computes a p-value. It sorts the null statistics,
# takes one of them as a threshold, and compares the statistic under each
# hypothesis with that threshold. When treatment and control labels are swapped
# it also subtracts each null statistic from the sum of all the scores. These
# tests check the limits against reference p-values computed with gmp in
# helper-gmp-reference.R, so they check the sorting, the comparisons, and the
# subtraction together. test-whole-number-pvalues.R states the principle.

test_that("each confidence limit is where the reference p-value crosses alpha", {
    skip_if_not_installed("gmp")

    # ci_quantile(alternative = "greater") returns, for each k, the smallest c
    # on a grid of width tol at which H_{k,c} is not rejected. So at the limit
    # the reference p-value is above alpha, and one grid step below the limit it
    # is at most alpha. conf_quant_larger() never computes a p-value. It
    # compares the statistic with a threshold taken from the sorted null
    # statistics, so this test checks the sorting and the comparisons against
    # p-values computed another way.
    set.seed(7)
    n <- 100
    m <- 50
    Z <- sample(rep(0:1, each = m))
    Y <- rnorm(n) + 2 * Z * rexp(n)
    Zp <- assign_CRE(n, m, 500)
    alpha <- 0.1
    tol <- 1e-3
    for (s in c(2, 30)) {
        ml <- list(name = "Stephenson", s = s)
        null <- ref_null(Zp, ref_scores(n, ml))
        ci <- ci_quantile(Z, Y, alternative = "greater", method.list = ml,
                          Z.perm = Zp, alpha = alpha, tol = tol, switch = FALSE)
        finite <- which(is.finite(ci$lower))
        expect_gt(length(finite), 10)
        for (k in finite) {
            limit <- ci$lower[k]
            expect_gt(ref_pval(Z, Y, k, limit, ml, Zp, null = null), alpha)
            expect_lte(ref_pval(Z, Y, k, limit - tol, ml, Zp, null = null), alpha)
        }
    }
})

test_that("upper and two-sided confidence limits are where the reference p-value crosses alpha", {
    skip_if_not_installed("gmp")

    # The upper limit for tau_(k) is minus the lower limit that the data (Z, -Y)
    # give for rank n + 1 - k. So at the upper limit the reference p-value for
    # "less" is above alpha, and one grid step above the limit it is at most
    # alpha. A two-sided interval uses alpha / 2 on each side.
    set.seed(13)
    n <- 60
    m <- 30
    Z <- sample(rep(0:1, each = m))
    Y <- rnorm(n) + Z * rexp(n)
    Zp <- assign_CRE(n, m, 500)
    alpha <- 0.1
    tol <- 1e-3
    ml <- list(name = "Stephenson", s = 25)
    null <- ref_null(Zp, ref_scores(n, ml))
    p_greater <- function(k, c) { ref_pval(Z, Y, k, c, ml, Zp, null = null) }
    p_less <- function(k, c) { ref_pval(Z, -Y, n + 1 - k, -c, ml, Zp, null = null) }

    ci <- ci_quantile(Z, Y, alternative = "less", method.list = ml, Z.perm = Zp,
                      alpha = alpha, tol = tol, switch = FALSE)
    finite <- which(is.finite(ci$upper))
    expect_gt(length(finite), 5)
    for (k in finite) {
        expect_gt(p_less(k, ci$upper[k]), alpha)
        expect_lte(p_less(k, ci$upper[k] + tol), alpha)
    }

    ci <- ci_quantile(Z, Y, alternative = "two.sided", method.list = ml, Z.perm = Zp,
                      alpha = alpha, tol = tol, switch = FALSE)
    for (k in which(is.finite(ci$lower))) {
        expect_gt(p_greater(k, ci$lower[k]), alpha / 2)
        expect_lte(p_greater(k, ci$lower[k] - tol), alpha / 2)
    }
    for (k in which(is.finite(ci$upper))) {
        expect_gt(p_less(k, ci$upper[k]), alpha / 2)
        expect_lte(p_less(k, ci$upper[k] + tol), alpha / 2)
    }
})

test_that("confidence limits agree with the reference when called with k.vec, as CMRSS calls ci_quantile()", {
    skip_if_not_installed("gmp")

    # CMRSS asks for the limits of the m largest quantiles only, through
    # k.vec, and conf_quant_larger() handles k.vec in a block of code of its
    # own. CMRSS also calls ci_quantile() on (1 - Z, -Y) with the assignments
    # 1 - Z.perm, for effects among the control units. Both calls use
    # switch = FALSE.
    set.seed(17)
    n <- 60
    m <- 24
    Z <- sample(rep(c(1, 0), c(m, n - m)))
    Y <- rnorm(n) + Z * rexp(n)
    Zp <- assign_CRE(n, m, 500)
    alpha <- 0.1
    tol <- 1e-3
    for (s in c(6, 30)) {
        ml <- list(name = "Stephenson", s = s)

        # the treated units' quantiles
        k_treat <- (n - m + 1):n
        ci_k <- ci_quantile(Z, Y, k.vec = k_treat, alternative = "greater",
                            method.list = ml, Z.perm = Zp, alpha = alpha, tol = tol,
                            switch = FALSE)
        ci_all <- ci_quantile(Z, Y, alternative = "greater", method.list = ml,
                              Z.perm = Zp, alpha = alpha, tol = tol, switch = FALSE)
        # conf_quant_larger() has one block of code for a call with k.vec
        # and one for a call without. The two must give the same limits
        expect_equal(ci_k$lower, ci_all$lower[k_treat])
        # and with the reference p-values
        null <- ref_null(Zp, ref_scores(n, ml))
        for (j in which(is.finite(ci_k$lower))) {
            k <- k_treat[j]
            expect_gt(ref_pval(Z, Y, k, ci_k$lower[j], ml, Zp, null = null), alpha)
            expect_lte(ref_pval(Z, Y, k, ci_k$lower[j] - tol, ml, Zp, null = null), alpha)
        }

        # the control units' quantiles, on the relabelled data
        k_control <- (n - (n - m) + 1):n
        ci_c <- ci_quantile(1 - Z, -Y, k.vec = k_control, alternative = "greater",
                            method.list = ml, Z.perm = 1 - Zp, alpha = alpha, tol = tol,
                            switch = FALSE)
        null_c <- ref_null(1 - Zp, ref_scores(n, ml))
        for (j in which(is.finite(ci_c$lower))) {
            k <- k_control[j]
            expect_gt(ref_pval(1 - Z, -Y, k, ci_c$lower[j], ml, 1 - Zp, null = null_c), alpha)
            expect_lte(ref_pval(1 - Z, -Y, k, ci_c$lower[j] - tol, ml, 1 - Zp, null = null_c), alpha)
        }
    }
})

test_that("confidence limits are the same whether ci_quantile() gets Z.perm or a null distribution", {

    # A simulation can compute the null statistics once and pass them to every
    # call in stat.null. The limits must be the ones ci_quantile() finds when
    # it computes the null statistics itself from the same assignments.
    set.seed(19)
    n <- 60
    m <- 24
    Z <- sample(rep(c(1, 0), c(m, n - m)))
    Y <- rnorm(n) + Z * rexp(n)
    Zp <- assign_CRE(n, m, 500)
    ml <- list(name = "Stephenson", s = 30)
    null <- null_dist(n, m, method.list = ml, Z.perm = Zp)
    ci_zperm <- ci_quantile(Z, Y, method.list = ml, Z.perm = Zp, alpha = 0.1,
                            switch = FALSE)
    ci_null <- ci_quantile(Z, Y, method.list = ml, stat.null = null, alpha = 0.1,
                           switch = FALSE)
    expect_equal(ci_null$lower, ci_zperm$lower)

    # With switch = TRUE and fewer than half the units treated, ci_quantile()
    # relabels the data and subtracts each supplied null statistic from the
    # sum of all the scores. The limits must equal those of the relabelled
    # problem with the relabelled assignments.
    ci_switch <- ci_quantile(Z, Y, method.list = ml, stat.null = null, alpha = 0.1,
                             switch = TRUE)
    ci_byhand <- ci_quantile(1 - Z, -Y, method.list = ml, Z.perm = 1 - Zp, alpha = 0.1,
                             switch = FALSE)
    expect_equal(ci_switch$lower, ci_byhand$lower)
})
