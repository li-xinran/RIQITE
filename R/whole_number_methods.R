# Methods for whole numbers kept in pieces (see whole_numbers.R): picking
# numbers, refusing
# ordinary arithmetic, and printing.

#' @export
`[.whole` <- function(x, i, ...) {
    # x[i] and x[i, ] both pick the numbers i. The columns are pieces of the
    # numbers, so they are never picked.
    new_whole(unclass(x)[i, , drop = FALSE])
}

#' @export
Ops.whole <- function(e1, e2) {
    # Ordinary arithmetic would treat the pieces as separate numbers and give a
    # wrong answer with no error.
    stop("Arithmetic and comparison operators do not work on whole numbers ",
         "kept in pieces. ",
         "Use whole_compare(), whole_subtract(), and whole_sums().")
}

#' @export
format.whole <- function(x, ...) {
    # We get the decimal digits six at a time, by dividing by 10^6 until nothing
    # is left.
    x <- unclass(x)
    chunks <- list()
    repeat {
        remainder <- numeric(nrow(x))
        for (j in ncol(x):1) {
            current <- remainder * whole_base + x[, j]
            x[, j] <- floor(current / 1e6)
            remainder <- current - x[, j] * 1e6
        }
        chunks <- c(list(sprintf("%06d", as.integer(remainder))), chunks)
        if (all(x == 0)) {
            break
        }
    }
    digits <- do.call(paste0, chunks)
    sub("^0+(?=[0-9])", "", digits, perl = TRUE)
}

#' @export
print.whole <- function(x, ...) {
    cat("Whole numbers:\n")
    print(format(x), quote = FALSE)
    invisible(x)
}
