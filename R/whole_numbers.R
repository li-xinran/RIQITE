# Sums of whole-number rank scores, added and compared without rounding.
#
# This file exists for one reason. A rank-sum statistic is a sum of scores of
# the treated units. Wilcoxon and Stephenson scores are whole numbers: the
# rank r, and choose(r - 1, s - 1). A p-value asks only which statistics are
# at least as large as the observed one, so the statistics must be added and
# compared with no rounding. Doubles add whole numbers without rounding only
# below 2^53, and Stephenson scores pass that quickly (choose(99, 29) is about
# 8.8e24).
#
# The code works as follows. We write a whole number in base 2^32 and keep each
# of its base-2^32 digits in a double. We call those digits pieces. A piece is
# below 2^32, so a sum of up to 2^21 pieces is below 2^53. A double holds such a
# sum with no rounding, in whatever order we add. So one matrix product adds the
# scores of the treated units for every assignment. Afterwards we carry the part
# of each piece that is 2^32 or more into the next piece. We compare two numbers
# from the highest piece down, as we compare two decimal numbers.
#
# A whole number in pieces is stored as a numeric matrix of class "whole" with
# one number in each row. Column j holds piece j, and the lowest piece comes
# first.

whole_base <- 2^32

# Mark a matrix of pieces as whole numbers.
new_whole <- function(x) {
    stopifnot(is.matrix(x), is.numeric(x))
    class(x) <- "whole"
    x
}

#' Whole numbers for rank-sum statistics
#'
#' `is_whole()` says whether an object holds whole numbers made by
#' [whole_scores()], [as_whole()], or [whole_sums()].
#'
#' @param x Any object.
#' @return `TRUE` or `FALSE`.
#' @export
is_whole <- function(x) {
    inherits(x, "whole")
}

# Stop unless a sum of `n_terms` pieces is sure to stay below 2^53. Below
# 2^53 a double holds every whole number. A piece is at most 2^32 - 1.
whole_capacity_check <- function(n_terms) {
    if (n_terms * (whole_base - 1) >= 2^53) {
        stop("A sum of ", n_terms, " scores could pass 2^53, so it would not ",
             "be free of rounding. This code adds at most 2^21 scores in one sum.")
    }
    invisible(TRUE)
}

# Move the part of each piece that is 2^32 or more into the next piece, and
# add a column when the highest piece is 2^32 or more. x is a plain matrix
# with one number in each row. Every entry is a whole number below 2^53.
whole_carry <- function(x) {
    j <- 1
    while (j <= ncol(x)) {
        extra <- floor(x[, j] / whole_base)
        if (any(extra > 0)) {
            if (j == ncol(x)) {
                x <- cbind(x, 0)
            }
            x[, j] <- x[, j] - extra * whole_base
            x[, j + 1] <- x[, j + 1] + extra
        }
        j <- j + 1
    }
    x
}

# Widen a plain matrix of pieces to n_col columns by adding zeros as the
# highest pieces.
whole_pad <- function(x, n_col) {
    if (ncol(x) < n_col) {
        x <- cbind(x, matrix(0, nrow = nrow(x), ncol = n_col - ncol(x)))
    }
    x
}

# TRUE for Wilcoxon and Stephenson scores, the two kinds for which
# whole_scores() can make whole numbers.
has_whole_scores <- function(method.list) {
    !is.null(method.list$name) && method.list$name %in% c("Wilcoxon", "Stephenson")
}

#' Whole-number rank scores
#'
#' The scores of ranks 1 to n as whole numbers: the rank itself for
#' Wilcoxon scores, and `choose(r - 1, s - 1)` for Stephenson scores. They are
#' the scores of [rank_score()] before the division by the largest score. A
#' common positive factor does not change which sums of scores are at least as
#' large as another, so they define the same tests.
#'
#' The Stephenson scores are built with Pascal's rule, which only adds, because
#' `choose()` returns a whole number that is off by 1 for some values below
#' 2^53 and returns `Inf` for large ones.
#'
#' @param n Number of units.
#' @param method.list `list(name = "Wilcoxon")` or
#'   `list(name = "Stephenson", s = )`.
#' @return Whole numbers, one for each rank. See [as_whole()] for the
#'   form.
#' @export
whole_scores <- function(n, method.list = list(name = "Wilcoxon")) {
    if (!has_whole_scores(method.list)) {
        stop("whole_scores() knows Wilcoxon and Stephenson scores. For other ",
             "whole-number scores use as_whole().")
    }
    if (method.list$name == "Wilcoxon") {
        return(as_whole(seq_len(n)))
    }
    s <- method.list$s
    if (is.null(s) || length(s) != 1 || s != round(s) || s < 1) {
        stop("Stephenson scores need s, a whole number that is at least 1.")
    }
    # The loop goes through r = 1, ..., n - 1. In each pass the matrix `row`
    # holds choose(r, j) in its row j + 1, for j = 0, ..., s - 1. Pascal's rule
    # gives the next pass from this one:
    # choose(r, j) = choose(r - 1, j) + choose(r - 1, j - 1).
    row <- matrix(0, nrow = s, ncol = 1)
    row[1, 1] <- 1
    digits <- vector("list", n)
    digits[[1]] <- row[s, ]
    for (r in seq_len(n - 1)) {
        shifted <- rbind(0, row[-s, , drop = FALSE])
        row <- whole_carry(row + shifted)
        digits[[r + 1]] <- row[s, ]
    }
    n_col <- max(lengths(digits))
    out <- t(vapply(digits, function(d) { c(d, rep(0, n_col - length(d))) },
                    numeric(n_col)))
    if (n_col == 1) {
        out <- matrix(out, ncol = 1)
    }
    new_whole(out)
}

#' Keep whole numbers in pieces, so that sums need no rounding
#'
#' Turns non-negative whole numbers into the form that [whole_sums()],
#' [whole_compare()], [whole_order()], and [whole_subtract()] use. Other
#' packages can pass their own whole-number scores this way.
#'
#' A whole number is stored as a numeric matrix of class `"whole"` with one
#' number in each row. The number is written in base 2^32. Column j holds its
#' digit j in that base, and the lowest digit comes first.
#'
#' @param x Non-negative whole numbers: a numeric vector with every value
#'   below 2^53, a character vector of decimal digits, or big integers from
#'   the gmp package.
#' @return Whole numbers.
#' @export
as_whole <- function(x) {
    if (is_whole(x)) {
        return(x)
    }
    if (inherits(x, "bigz")) {
        x <- as.character(x)
    }
    if (anyNA(x)) {
        stop("as_whole() cannot take missing values.")
    }
    if (is.character(x)) {
        return(whole_from_digits(x))
    }
    if (!is.numeric(x)) {
        stop("as_whole() takes whole numbers as numbers, as strings of digits, ",
             "or as gmp big integers.")
    }
    if (any(x < 0)) {
        stop("as_whole() cannot take negative numbers.")
    }
    if (any(x != round(x))) {
        stop("as_whole() takes whole numbers only.")
    }
    if (any(x >= 2^53)) {
        stop("A double of 2^53 or more may not be the whole number that was ",
             "meant. Pass such numbers as strings of digits or as gmp big ",
             "integers.")
    }
    high <- floor(x / whole_base)
    new_whole(cbind(x - high * whole_base, high, deparse.level = 0))
}

# whole_from_digits() turns strings of decimal digits into whole numbers in
# pieces. We take the decimal digits six
# at a time: number <- number * 10^6 + next six decimal digits. A piece is
# below 2^32, and 2^32 times 10^6 is below 2^52, so no step rounds.
whole_from_digits <- function(x) {
    if (any(!grepl("^[0-9]+$", x))) {
        stop("as_whole() takes strings that hold only the digits 0 to 9.")
    }
    width <- 6 * ceiling(max(nchar(x)) / 6)
    x <- paste0(strrep("0", width - nchar(x)), x)
    out <- matrix(0, nrow = length(x), ncol = 1)
    for (start in seq(1, width, by = 6)) {
        out <- out * 1e6
        out[, 1] <- out[, 1] + as.numeric(substr(x, start, start + 5))
        out <- whole_carry(out)
    }
    new_whole(out)
}

#' Sums of whole-number scores for each assignment, without rounding
#'
#' Adds the scores of the treated units for every column of an assignment
#' matrix, with no rounding. Row r of `Z.perm` stands for rank r, as in
#' [null_dist()].
#'
#' @param Z.perm A matrix of 0s and 1s with one row for each score and one
#'   column for each assignment.
#' @param scores Whole-number scores from [whole_scores()] or
#'   [as_whole()].
#' @return Whole numbers, one for each column of `Z.perm`.
#' @export
whole_sums <- function(Z.perm, scores) {
    if (!is_whole(scores)) {
        stop("whole_sums() needs whole-number scores from whole_scores() or ",
             "as_whole().")
    }
    if (!is.matrix(Z.perm) || anyNA(Z.perm) || any(Z.perm != 0 & Z.perm != 1)) {
        stop("The assignment matrix must hold only the numbers 0 and 1.")
    }
    if (nrow(Z.perm) != nrow(scores)) {
        stop("The assignment matrix has ", nrow(Z.perm), " rows, and there are ",
             nrow(scores), " scores. The two numbers must be equal.")
    }
    whole_capacity_check(max(colSums(Z.perm)))
    new_whole(whole_carry(base::crossprod(Z.perm, unclass(scores))))
}

#' Compare whole numbers
#'
#' @param x Whole numbers.
#' @param y One whole number, or as many as there are in `x`.
#' @return A numeric vector with -1 where the number in `x` is smaller than
#'   the one in `y`, 0 where the two are equal, and 1 where it is larger.
#' @export
whole_compare <- function(x, y) {
    if (!is_whole(x) || !is_whole(y)) {
        stop("whole_compare() needs whole numbers from as_whole() on both sides.")
    }
    n_col <- max(ncol(x), ncol(y))
    x <- whole_pad(unclass(x), n_col)
    y <- whole_pad(unclass(y), n_col)
    if (nrow(y) == 1) {
        y <- y[rep(1, nrow(x)), , drop = FALSE]
    }
    if (nrow(y) != nrow(x)) {
        stop("whole_compare() compares each number in x with one number, or ",
             "with the number in the same place in y.")
    }
    # Go from the highest piece down. The first piece in which two numbers
    # differ shows which of the two is larger.
    result <- numeric(nrow(x))
    for (j in n_col:1) {
        undecided <- result == 0
        result[undecided] <- sign(x[undecided, j] - y[undecided, j])
    }
    result
}

#' Order whole numbers
#'
#' @param x Whole numbers.
#' @param decreasing Largest first?
#' @return The permutation that sorts `x`, as [order()] gives for ordinary
#'   numbers.
#' @export
whole_order <- function(x, decreasing = FALSE) {
    if (!is_whole(x)) {
        stop("whole_order() needs whole numbers from as_whole().")
    }
    x <- unclass(x)
    keys <- lapply(ncol(x):1, function(j) { x[, j] })
    do.call(order, c(keys, list(decreasing = decreasing)))
}

#' Subtract whole numbers from one whole number
#'
#' RIQITE uses this when treatment and control labels are swapped: the scores
#' of one group add up to the sum of all the scores minus the scores of the
#' other group.
#'
#' @param x One whole number.
#' @param y Whole numbers, none larger than `x`.
#' @return The whole numbers `x - y`.
#' @export
whole_subtract <- function(x, y) {
    if (!is_whole(x) || !is_whole(y) || nrow(x) != 1) {
        stop("whole_subtract() subtracts whole numbers from one whole number, ",
             "all made by as_whole().")
    }
    if (any(whole_compare(y, x) > 0)) {
        stop("whole_subtract() cannot give a negative number.")
    }
    n_col <- max(ncol(x), ncol(y))
    y <- whole_pad(unclass(y), n_col)
    x <- whole_pad(unclass(x), n_col)[rep(1, nrow(y)), , drop = FALSE]
    out <- x - y
    # Wherever a piece came out negative, borrow 2^32 from the next piece.
    for (j in seq_len(n_col - 1)) {
        borrow <- out[, j] < 0
        out[borrow, j] <- out[borrow, j] + whole_base
        out[borrow, j + 1] <- out[borrow, j + 1] - 1
    }
    new_whole(out)
}
