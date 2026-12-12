# Tests of the exported functions that add and compare whole numbers without
# rounding. Other
# packages (CMRSS) will call them, so their behaviour is part of what RIQITE
# promises.
#
# A whole number is stored in pieces: a numeric matrix of class "whole" with
# one number in each row. Column j holds digit j of the
# number written in base 2^32, lowest digit first, and every digit is a whole
# number from 0 to 2^32 - 1. ref_as_bigz() in the helper file turns such a
# matrix into gmp numbers, for comparison only.

test_that("whole_scores() gives the whole-number scores, including where choose() does not", {
    skip_if_not_installed("gmp")

    # R's choose() returns a whole number that is off by 1 for some values
    # below 2^53, for example choose(54, 22), so the scores must not come from
    # it.
    expect_false(gmp::as.bigz(choose(54, 22)) == gmp::chooseZ(54, 22))
    for (case in list(c(10, 2), c(55, 23), c(60, 10), c(100, 30), c(200, 100),
                      c(1157, 500))) {
        ml <- list(name = "Stephenson", s = case[2])
        scores <- whole_scores(case[1], ml)
        expect_true(is_whole(scores))
        expect_true(all(ref_as_bigz(scores) == ref_scores(case[1], ml)))
    }
    wilcoxon <- list(name = "Wilcoxon")
    expect_true(all(ref_as_bigz(whole_scores(50, wilcoxon)) == ref_scores(50, wilcoxon)))
})

test_that("as_whole() takes whole numbers from doubles, digit strings, and gmp", {
    skip_if_not_installed("gmp")

    # Other packages have scores of their own (CMRSS has polynomial scores).
    # as_whole() lets them hand RIQITE any non-negative whole numbers.
    big <- gmp::as.bigz(2)^c(0, 31, 32, 33, 53, 64, 100) + 12345
    expect_true(all(ref_as_bigz(as_whole(big)) == big))
    expect_true(all(ref_as_bigz(as_whole(as.character(big))) == big))
    small <- c(0, 1, 7, 2^32 - 1, 2^32, 2^53 - 1)
    expect_true(all(ref_as_bigz(as_whole(small)) == gmp::as.bigz(small)))

    # Anything that is not a non-negative whole number is refused, and so is a
    # double too large to be known without rounding.
    expect_error(as_whole(c(1, 2.5)), "whole")
    expect_error(as_whole(c(1, -2)), "negative")
    expect_error(as_whole(c(1, NA)), "missing")
    expect_error(as_whole(2^53), "2\\^53")
    expect_error(as_whole("12a4"), "digits")
})

test_that("whole_sums() adds the scores of the treated units without rounding", {
    skip_if_not_installed("gmp")

    set.seed(29)
    for (case in list(c(100, 50, 30), c(1157, 578, 500))) {
        n <- case[1]
        ml <- list(name = "Stephenson", s = case[3])
        Zp <- assign_CRE(n, case[2], 50)
        sums <- whole_sums(Zp, whole_scores(n, ml))
        expect_true(is_whole(sums))
        expect_true(all(ref_as_bigz(sums) == ref_null(Zp, ref_scores(n, ml))))
    }
})

test_that("whole_compare(), whole_order(), and whole_subtract() agree with gmp", {
    skip_if_not_installed("gmp")

    # Numbers chosen to sit on the joins between pieces: equal numbers,
    # neighbours one apart, and numbers on both sides of 2^32 and 2^64.
    big <- c(gmp::as.bigz(2)^32 + c(-1, 0, 1), gmp::as.bigz(2)^64 + c(-1, 0, 1),
             gmp::as.bigz(2)^64, gmp::chooseZ(99, 29) + c(0, 1), gmp::as.bigz(c(0, 5)))
    x <- as_whole(big)

    # whole_compare(x, y) is -1, 0, or 1 for each number in x against the one
    # number y.
    for (i in seq_along(big)) {
        expect_equal(whole_compare(x, x[i, , drop = FALSE]),
                     as.numeric(sign(big - big[i])))
    }

    # whole_order() sorts as gmp's values sort. Equal numbers may come in
    # either order, so compare the sorted values.
    sorted <- big[whole_order(x)]
    expect_true(all(sorted[-1] >= sorted[-length(sorted)]))
    sorted_down <- big[whole_order(x, decreasing = TRUE)]
    expect_true(all(sorted_down[-1] <= sorted_down[-length(sorted_down)]))

    # whole_subtract(total, x) is total - x for each number in x. RIQITE uses
    # it with the sum of all the scores as the total. A negative result is
    # refused, because the pieces hold only non-negative numbers.
    total <- gmp::chooseZ(100, 30)
    expect_true(all(ref_as_bigz(whole_subtract(as_whole(total), x)) == total - big))
    expect_error(whole_subtract(as_whole(5), as_whole(7)), "negative")
})

test_that("the whole-number code stops when it would have to round", {

    # A wrong sum that raises no error is the worst outcome, so the whole-number
    # code must refuse inputs it cannot handle.
    scores <- whole_scores(10, list(name = "Stephenson", s = 3))

    # An assignment matrix must hold only 0s and 1s. Other numbers would be
    # multiplied into the sums.
    Zp <- assign_CRE(10, 3, 5)
    expect_silent(whole_sums(Zp, scores))
    Zp_bad <- Zp
    Zp_bad[1, 1] <- 0.5
    expect_error(whole_sums(Zp_bad, scores), "0 and 1")
    Zp_bad[1, 1] <- NA
    expect_error(whole_sums(Zp_bad, scores), "0 and 1")

    # The assignment matrix must have one row for each score.
    expect_error(whole_sums(assign_CRE(9, 3, 5), scores), "rows")

    # Each sum of pieces must stay below 2^53. A piece is below 2^32, so a sum
    # of 2^21 scores is safe and a sum of 2^21 + 1 is not.
    # whole_capacity_check() is the internal function that stops such a sum.
    # whole_sums() calls it with the number of scores one sum can add.
    expect_silent(RIQITE:::whole_capacity_check(2^21))
    expect_error(RIQITE:::whole_capacity_check(2^21 + 1), "2\\^53")

    # Ordinary arithmetic on whole numbers in pieces would treat the pieces as
    # separate numbers and give a wrong answer with no error, as x * 0.5 does
    # for gmp numbers. So arithmetic and comparison operators stop with a
    # message that names the function to use.
    expect_error(scores * 0.5, "whole numbers")
    expect_error(scores + 1, "whole numbers")
    expect_error(scores >= scores, "whole_compare")
})

test_that("null_dist() returns whole numbers in pieces for RIQITE's own scores", {

    # For Wilcoxon and Stephenson scores null_dist() adds without rounding, and
    # its result goes back into pval_quantile() and ci_quantile() as stat.null.
    # For scores that the user supplies it stays an ordinary numeric vector.
    Zp <- assign_CRE(20, 10, 30)
    expect_true(is_whole(null_dist(20, 10, method.list = list(name = "Stephenson", s = 5),
                                   Z.perm = Zp)))
    expect_true(is_whole(null_dist(20, 10, method.list = list(name = "Wilcoxon"),
                                   Z.perm = Zp)))
    user_null <- null_dist(20, 10, method.list = list(name = "user"),
                           score = (1:20) / 20, Z.perm = Zp)
    expect_false(is_whole(user_null))
    expect_true(is.numeric(user_null))
    expect_length(user_null, 30)
})

test_that("whole numbers in pieces print as ordinary whole numbers", {
    skip_if_not_installed("gmp")

    # format() gives the digits of each number, so that a person can read a
    # statistic and compare it with a number from another program.
    big <- c(gmp::as.bigz(0), gmp::as.bigz(1000000), gmp::chooseZ(99, 29),
             gmp::as.bigz(2)^64)
    expect_equal(format(as_whole(big)), as.character(big))
})
