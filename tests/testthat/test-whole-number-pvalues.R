# Tests that p-values from rank-sum statistics are computed without rounding.
#
# The tests rest on one statistical principle. A randomization test rejects a
# true hypothesis with probability at most alpha when one function gives the
# test statistic for the observed assignment and for every other assignment.
# RIQITE's statistic is a sum of rank scores of the treated units. With
# Wilcoxon and Stephenson scores every score is a whole number before RIQITE
# divides by the largest one, so the statistic can be computed with no
# rounding at all. Then (1) tied statistics are equal, (2) statistics that
# differ are never treated as tied, and (3) the answer does not depend on the
# order in which the computer adds, so the observed statistic and the others
# come from one function.
#
# Two things went wrong before. Sums of the divided scores are rounded, and
# the rounding depends on the order of addition. A plain `>=` then missed ties
# (li-xinran/RIQITE#1), which made p-values too small. The fix in 1a0cbd6
# treats statistics within 1e-9 as tied. Stephenson statistics that differ can
# be closer than 1e-9, and then the p-value is too large. The tests below pin
# down the behaviour we want in both directions.
#
# Every reference value comes from helper-gmp-reference.R, which uses gmp.

test_that("p-values equal the reference when every assignment is listed", {
    skip_if_not_installed("gmp")

    # Ten units, Wilcoxon scores, units 8 and 9 treated: 0.8 + 0.9 and
    # 0.7 + 1 are tied at 1.7 but stored as two different doubles. The reference
    # p-value is 4/45. A plain `>=` on the divided scores gave 3/45.
    Y <- c(12, 15, 17, 20, 24, 27, 30, 33, 38, 41)
    Z <- c(0, 0, 0, 0, 0, 0, 0, 1, 1, 0)
    ml <- list(name = "Wilcoxon")
    Zp <- all_assignments(10, 2)
    expect_equal(ref_pval(Z, Y, k = 10, c = 0, ml, Zp), 4 / 45)
    expect_equal(pval_quantile(Z, Y, k = 10, c = 0, method.list = ml,
                               Z.perm = Zp, switch = FALSE),
                 4 / 45)

    # Sixty units, Stephenson s = 10, units 11 and 60 treated. Ten
    # assignments have a statistic smaller than the observed one by less than
    # 1e-9 of it. They are not ties. The reference p-value is 65/1770. The 1e-9
    # tolerance gave 75/1770.
    Y <- 1:60 + 0
    Z <- rep(0, 60)
    Z[c(11, 60)] <- 1
    ml <- list(name = "Stephenson", s = 10)
    Zp <- all_assignments(60, 2)
    expect_equal(ref_pval(Z, Y, k = 60, c = 0, ml, Zp), 65 / 1770)
    expect_equal(pval_quantile(Z, Y, k = 60, c = 0, method.list = ml,
                               Z.perm = Zp, switch = FALSE),
                 65 / 1770)

    # One hundred units, Stephenson s = 30, units 31 and 100 treated. The
    # largest score is choose(99, 29) = 8.8e24, far above 2^53, and the divided
    # score of unit 31 is 3.4e-24, which a double loses when it is added to 1.
    # The reference p-value is 71/4950. Doubles gave 101/4950 with or without a
    # tolerance.
    Y <- 1:100 + 0
    Z <- rep(0, 100)
    Z[c(31, 100)] <- 1
    ml <- list(name = "Stephenson", s = 30)
    Zp <- all_assignments(100, 2)
    expect_equal(ref_pval(Z, Y, k = 100, c = 0, ml, Zp), 71 / 4950)
    expect_equal(pval_quantile(Z, Y, k = 100, c = 0, method.list = ml,
                               Z.perm = Zp, switch = FALSE),
                 71 / 4950)
})


test_that("the observed statistic and the others come from one function, so the test keeps its level", {
    skip_if_not_installed("gmp")

    # Under the hypothesis of no effect at all (k = n, c = 0) the outcomes are
    # fixed, so we can take each assignment in turn as the observed one. The
    # outcomes are shuffled so that the order of the units is not the order of
    # the ranks: min_stat() adds the scores in unit order and null_dist() adds
    # them in rank order, which is where a rounded sum can come out two ways.
    cases <- list(list(n = 10, m = 3, ml = list(name = "Wilcoxon"), seed = 1),
                  list(n = 12, m = 4, ml = list(name = "Stephenson", s = 4), seed = 4))
    for (case in cases) {
        set.seed(case$seed)
        n <- case$n
        Y <- sample(n) + 0
        Zp <- all_assignments(n, case$m)
        null <- ref_null(Zp, ref_scores(n, case$ml))
        p_riqite <- p_reference <- numeric(ncol(Zp))
        for (j in seq_len(ncol(Zp))) {
            Z <- Zp[, j]
            p_riqite[j] <- pval_quantile(Z, Y, k = n, c = 0, method.list = case$ml,
                                         Z.perm = Zp, switch = FALSE)
            p_reference[j] <- ref_pval(Z, Y, k = n, c = 0, case$ml, Zp, null = null)
        }

        # Each p-value is the reference one.
        expect_equal(p_riqite, p_reference)

        # A test keeps its level when it rejects a true hypothesis with
        # probability at most alpha. Here that means that, at every alpha, the
        # share of assignments with a p-value of at most alpha is at most
        # alpha. (The code before 1a0cbd6 rejected for 36 of the 120
        # assignments at alpha = 33/120 in the first case.)
        for (alpha in unique(p_riqite)) {
            expect_lte(mean(p_riqite <= alpha), alpha + 1e-12)
        }
    }
})


test_that("the p-value does not depend on the order of the units", {
    skip_if_not_installed("gmp")

    # The statistic is a function of the set of treated ranks. Listing the
    # units in another order changes the order of addition and nothing else.
    # This holds when no two outcomes are equal, as here. RIQITE breaks ties
    # between equal outcomes by the order of the units, so with ties the
    # ranks themselves depend on that order (see the test on tied outcomes).
    set.seed(20261212)
    n <- 50
    m <- 25
    Z <- sample(rep(c(1, 0), c(m, n - m)))
    Y <- rnorm(n)
    Zp <- assign_CRE(n, m, 500)
    shuffle <- sample(n)
    for (ml in list(list(name = "Wilcoxon"), list(name = "Stephenson", s = 6),
                    list(name = "Stephenson", s = 20))) {
        for (k in c(30, 40, 50)) {
            p1 <- pval_quantile(Z, Y, k = k, c = 0.2, method.list = ml,
                                Z.perm = Zp, switch = FALSE)
            p2 <- pval_quantile(Z[shuffle], Y[shuffle], k = k, c = 0.2,
                                method.list = ml, Z.perm = Zp, switch = FALSE)
            expect_identical(p1, p2)
            expect_equal(p1, ref_pval(Z, Y, k, 0.2, ml, Zp))
        }
    }
})


test_that("p-values equal the reference with random assignments when the scores pass 2^53", {
    skip_if_not_installed("gmp")

    # The setting of the simulations that use this package: 100 units, 50
    # treated, Stephenson s up to 30. At s = 30 the whole-number scores have
    # up to 25 decimal digits.
    set.seed(1)
    n <- 100
    m <- 50
    Z <- sample(rep(0:1, each = m))
    Y <- rnorm(n) + 2 * Z * rexp(n)
    Zp <- assign_CRE(n, m, 1000)
    grid <- expand.grid(k = c(51, 60, 75, 90, 100), c = c(-1, 0, 0.5, 1, 2))
    for (s in c(2, 14, 30)) {
        ml <- list(name = "Stephenson", s = s)
        null <- ref_null(Zp, ref_scores(n, ml))
        for (i in seq_len(nrow(grid))) {
            expect_equal(pval_quantile(Z, Y, k = grid$k[i], c = grid$c[i],
                                       method.list = ml, Z.perm = Zp, switch = FALSE),
                         ref_pval(Z, Y, grid$k[i], grid$c[i], ml, Zp, null = null))
        }
    }
})


test_that("p-values equal the reference with tied outcomes", {
    skip_if_not_installed("gmp")

    # RIQITE ranks equal outcomes by the order of the units
    # (ties.method = "first"). The reference uses the same rule, so the
    # p-values must still be equal.
    set.seed(5)
    n <- 40
    m <- 20
    Z <- sample(rep(0:1, each = m))
    Y <- sample(1:6, n, replace = TRUE) + 0
    Zp <- assign_CRE(n, m, 500)
    for (ml in list(list(name = "Wilcoxon"), list(name = "Stephenson", s = 12))) {
        for (k in c(25, 33, 40)) {
            expect_equal(pval_quantile(Z, Y, k = k, c = 1, method.list = ml,
                                       Z.perm = Zp, switch = FALSE),
                         ref_pval(Z, Y, k, 1, ml, Zp))
        }
    }
})


test_that("p-values equal the reference for the alternatives less and two.sided", {
    skip_if_not_installed("gmp")

    # For "less", pval_quantile() tests H: tau_(k) >= c by applying the test
    # for "greater" to -Y, with k replaced by n + 1 - k and c by -c. For
    # "two.sided" it doubles the smaller of the two p-values.
    set.seed(11)
    n <- 60
    m <- 30
    Z <- sample(rep(0:1, each = m))
    Y <- rnorm(n) + Z
    Zp <- assign_CRE(n, m, 500)
    for (ml in list(list(name = "Wilcoxon"), list(name = "Stephenson", s = 25))) {
        null <- ref_null(Zp, ref_scores(n, ml))
        for (k in c(10, 30, 55)) {
            p_greater <- ref_pval(Z, Y, k, 0.3, ml, Zp, null = null)
            p_less <- ref_pval(Z, -Y, n + 1 - k, -0.3, ml, Zp, null = null)
            expect_equal(pval_quantile(Z, Y, k = k, c = 0.3, alternative = "less",
                                       method.list = ml, Z.perm = Zp, switch = FALSE),
                         p_less)
            expect_equal(pval_quantile(Z, Y, k = k, c = 0.3, alternative = "two.sided",
                                       method.list = ml, Z.perm = Zp, switch = FALSE),
                         2 * min(p_greater, p_less))
        }
    }
})


test_that("p-values equal the reference when the scores are too large for a double", {
    skip_if_not_installed("gmp")

    # A study that uses this code has 1,157 units and Stephenson s = 500.
    # choose(1156, 499) is larger than the largest double, so the scores from
    # choose() are Inf and every p-value was NA.
    expect_true(is.infinite(choose(1156, 499)))
    set.seed(23)
    n <- 1157
    m <- 578
    Z <- sample(rep(c(1, 0), c(m, n - m)))
    Y <- rnorm(n) + Z * rexp(n)
    Zp <- assign_CRE(n, m, 200)
    ml <- list(name = "Stephenson", s = 500)
    null <- ref_null(Zp, ref_scores(n, ml))
    for (k in c(n, 1100, 900)) {
        p <- pval_quantile(Z, Y, k = k, c = 0, method.list = ml, Z.perm = Zp,
                           switch = FALSE)
        expect_false(is.na(p))
        expect_equal(p, ref_pval(Z, Y, k, 0, ml, Zp, null = null))
    }
})


test_that("pval_bound() equals the reference for rank scores", {
    skip_if_not_installed("gmp")

    # pval_bound() tests a bound on every effect with the same rank-sum
    # statistics and the same comparison, so it had the same two faults. With c
    # = 0 and the control outcomes imputed, its p-value is the reference p-value
    # of the hypothesis of no effect: 65/1770 in the sixty-unit example, where
    # the 1e-9 tolerance gave 75/1770.
    Y <- 1:60 + 0
    Z <- rep(0, 60)
    Z[c(11, 60)] <- 1
    Zp <- all_assignments(60, 2)
    ml <- list(name = "Stephenson", s = 10)
    expect_equal(pval_bound(Z, Y, c = 0, method.list = ml, Z.perm = Zp,
                            impute = "control"),
                 65 / 1770)

    # With Wilcoxon scores pval_bound() stopped with an error, because the
    # code read the number of units before setting it. Ten units, units 8 and
    # 9 treated: the reference p-value is 4/45.
    Y <- c(12, 15, 17, 20, 24, 27, 30, 33, 38, 41)
    Z <- c(0, 0, 0, 0, 0, 0, 0, 1, 1, 0)
    expect_equal(pval_bound(Z, Y, c = 0, method.list = list(name = "Wilcoxon"),
                            Z.perm = all_assignments(10, 2), impute = "control"),
                 4 / 45)
})
