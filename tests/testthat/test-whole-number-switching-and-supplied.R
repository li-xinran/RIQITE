# Tests of two things a caller can supply: the label switching that
# pval_quantile() and ci_quantile() do when fewer than half the units are
# treated, and scores or null statistics that the caller computed.
#
# These tests belong with the whole-number rank sums for two reasons. Switching
# the labels turns supplied null statistics into the statistics of the other
# group by a subtraction, which must not round, and it has to relabel supplied
# assignments too. Scores that a caller supplies as ordinary numbers cannot be
# added without rounding, so for them the rule is that the observed statistic is
# added in the same order as the others. test-whole-number-pvalues.R states the
# principle.

test_that("label switching with a supplied null distribution equals the reference", {
    skip_if_not_installed("gmp")

    # When fewer than half the units are treated, pval_quantile() relabels
    # treatment and control, and turns a supplied null distribution for m
    # treated units into one for n - m by subtracting each statistic from the
    # sum of all the scores. That subtraction must not round either. With every
    # assignment listed, the result must equal the reference p-value of the
    # relabelled problem.
    n <- 100
    m <- 2
    Y <- 1:100 + 0
    Z <- rep(0, n)
    Z[c(31, 100)] <- 1
    ml <- list(name = "Stephenson", s = 30)
    Zp <- all_assignments(n, m)
    null_m <- null_dist(n, m, method.list = ml, Z.perm = Zp)
    for (k in c(100, 99, 50)) {
        p_switched <- pval_quantile(Z, Y, k = k, c = 0, method.list = ml,
                                    stat.null = null_m, switch = TRUE)
        p_reference <- ref_pval(1 - Z, -Y, k, 0, ml, 1 - Zp)
        expect_equal(p_switched, p_reference)
    }
})


test_that("scores supplied by the user still work as before", {

    # A user can pass any numeric scores, and those need not be whole numbers,
    # so they cannot be added without rounding. They keep the behaviour of
    # 1a0cbd6: doubles, with statistics within 1e-9 treated as tied.
    set.seed(54321)
    n <- 50
    m <- 25
    Z <- sample(c(rep(1, m), rep(0, n - m)))
    Y <- rnorm(n)
    set.seed(98765)
    Zp <- assign_CRE(n, m, 1000)
    p_user <- pval_quantile(Z, Y, k = 45, c = 0, score = (1:n) / n,
                            method.list = list(name = "user"),
                            Z.perm = Zp, switch = FALSE)
    expect_equal(p_user, 0.772)
})


test_that("supplied assignments are relabelled when treatment and control are swapped", {

    # With fewer than half the units treated and switch = TRUE, pval_quantile()
    # and ci_quantile() relabel the data: Z becomes 1 - Z and Y becomes -Y.
    # Assignments supplied in Z.perm describe the original labels, so they must
    # become 1 - Z.perm too. Before this was fixed the ten-unit example gave a
    # p-value of 0 here, where the reference p-value is 4/45.
    Y <- c(12, 15, 17, 20, 24, 27, 30, 33, 38, 41)
    Z <- c(0, 0, 0, 0, 0, 0, 0, 1, 1, 0)
    ml <- list(name = "Wilcoxon")
    Zp <- all_assignments(10, 2)
    expect_equal(pval_quantile(Z, Y, k = 10, c = 0, method.list = ml, Z.perm = Zp,
                               switch = TRUE),
                 pval_quantile(1 - Z, -Y, k = 10, c = 0, method.list = ml,
                               Z.perm = 1 - Zp, switch = FALSE))
    expect_equal(pval_quantile(Z, Y, k = 10, c = 0, method.list = ml, Z.perm = Zp,
                               switch = TRUE),
                 4 / 45)

    set.seed(31)
    n <- 40
    m <- 12
    Z <- sample(rep(c(1, 0), c(m, n - m)))
    Y <- rnorm(n) + Z
    Zp <- assign_CRE(n, m, 300)
    ml <- list(name = "Stephenson", s = 8)
    ci_switch <- ci_quantile(Z, Y, method.list = ml, Z.perm = Zp, alpha = 0.1,
                             switch = TRUE)
    ci_byhand <- ci_quantile(1 - Z, -Y, method.list = ml, Z.perm = 1 - Zp,
                             alpha = 0.1, switch = FALSE)
    expect_equal(ci_switch$lower, ci_byhand$lower)
})


test_that("with supplied scores the observed statistic is added in the same order as the others", {

    # Scores that a user supplies are added in doubles, so the order of
    # addition can change the last digits of a sum. The observed statistic
    # must therefore be added in the order null_dist() uses, the order of the
    # ranks. Then an assignment's statistic is the same number whether it is
    # the observed assignment or one of the others. The outcomes are shuffled
    # so that the order of the units is not the order of the ranks.
    set.seed(1)
    n <- 10
    Y <- sample(n) + 0
    Zp <- all_assignments(n, 3)
    score <- (1:n) / n
    user <- list(name = "user")
    null <- null_dist(n, 3, method.list = user, score = score, Z.perm = Zp)
    for (j in seq_len(ncol(Zp))) {
        # the assignment in which the units with ranks Zp[, j] == 1 are treated
        Z <- Zp[rank(Y), j]
        observed <- RIQITE:::min_stat(Z, Y, k = n, c = 0, method.list = user,
                                      score = score)
        expect_identical(observed, null[j])
    }
})


test_that("a warning says when smaller statistics are included in the p-value", {

    # The p-value is the share of null statistics that are at least as large
    # as the observed one. For scores that a user supplies as ordinary
    # numbers, RIQITE keeps the rule of 1a0cbd6: a null statistic that is
    # smaller than the observed one by no more than 1e-9 is treated as equal
    # to it, and so it is included in that share. The rule is there for sums
    # that are equal on paper and differ only through rounding. Rounding moves
    # a sum of doubles by about 1e-16 of its size for each addition. So a null
    # statistic that is smaller than the observed one by more than 1e-12 of
    # its size is smaller on paper too. When the rule includes such a
    # statistic, the p-value is larger than it should be, and the user has to
    # be told.

    # Sixty units, units 11 and 60 treated, with the divided Stephenson scores
    # supplied by hand. Ten statistics are below the observed one by about
    # 8e-10. The rule includes them, which gives 75/1770 where the reference
    # p-value is 65/1770.
    Y <- 1:60 + 0
    Z <- rep(0, 60)
    Z[c(11, 60)] <- 1
    Zp <- all_assignments(60, 2)
    divided <- choose(0:59, 9) / choose(59, 9)
    user <- list(name = "user")
    expect_warning(p <- pval_quantile(Z, Y, k = 60, c = 0, score = divided,
                                      method.list = user, Z.perm = Zp,
                                      switch = FALSE),
                   "may be too large")
    expect_equal(p, 75 / 1770)

    # The same scores as whole numbers, through as_whole(), give the reference
    # p-value and no warning.
    expect_warning(p <- pval_quantile(Z, Y, k = 60, c = 0,
                                      score = as_whole(choose(0:59, 9)),
                                      method.list = user, Z.perm = Zp,
                                      switch = FALSE),
                   NA)
    expect_equal(p, 65 / 1770)

    # Ten units with the divided Wilcoxon scores supplied by hand. Here the
    # only statistics that the rule adds are equal to the observed one on
    # paper (0.7 + 1 against 0.8 + 0.9), so there is nothing to warn about.
    Y <- c(12, 15, 17, 20, 24, 27, 30, 33, 38, 41)
    Z <- c(0, 0, 0, 0, 0, 0, 0, 1, 1, 0)
    expect_warning(p <- pval_quantile(Z, Y, k = 10, c = 0, score = (1:10) / 10,
                                      method.list = user,
                                      Z.perm = all_assignments(10, 2),
                                      switch = FALSE),
                   NA)
    expect_equal(p, 4 / 45)
})


test_that("a warning says when the same rule may have changed a confidence limit", {

    # conf_quant_larger() uses the same rule when it asks whether a statistic
    # is above the threshold for rejection. In the sixty-unit
    # example with alpha between 65/1770 and 66/1770, the threshold is the
    # statistic of units 10 and 60, and the observed statistic of units 11 and
    # 60 is above it by 7e-10. The rule treats the two as equal, so the test
    # does not reject and the lower limit for the largest effect drops from
    # 1.001 to -0.999.
    Y <- 1:60 + 0
    Z <- rep(0, 60)
    Z[c(11, 60)] <- 1
    Zp <- all_assignments(60, 2)
    user <- list(name = "user")
    alpha <- 65.5 / 1770
    expect_warning(ci <- ci_quantile(Z, Y, k.vec = 60,
                                     score = choose(0:59, 9) / choose(59, 9),
                                     method.list = user, Z.perm = Zp, alpha = alpha,
                                     switch = FALSE),
                   "threshold")
    expect_equal(ci$lower, -0.999)

    # The same scores as whole numbers give the sharper limit and no warning,
    # and so do RIQITE's own Stephenson scores.
    expect_warning(ci <- ci_quantile(Z, Y, k.vec = 60,
                                     score = as_whole(choose(0:59, 9)),
                                     method.list = user, Z.perm = Zp, alpha = alpha,
                                     switch = FALSE),
                   NA)
    expect_equal(ci$lower, 1.001)
    ci <- ci_quantile(Z, Y, k.vec = 60, method.list = list(name = "Stephenson", s = 10),
                      Z.perm = Zp, alpha = alpha, switch = FALSE)
    expect_equal(ci$lower, 1.001)
})
