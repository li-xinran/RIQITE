# Helpers for the rank-sum code in RI_Quantile_20220919.R: which scores a
# test uses, how supplied null statistics are handled, and the tie tolerance
# that sums of ordinary numbers need.
#
# RIQITE has two ways to add scores, and these helpers choose between them. Its
# own Wilcoxon and Stephenson scores are whole numbers and are added without
# rounding (whole_numbers.R). Scores that a caller supplies as ordinary numbers
# are added in doubles, where rounding can separate two sums that are equal on
# paper, so those keep a tie tolerance. These helpers decide which way applies
# and keep the scores and the null statistics of one test in the same form.

# The scores RIQITE uses when the caller supplies none: whole numbers
# for Wilcoxon and Stephenson scores, and the divided scores of rank_score()
# for anything else.
default_score <- function( n, method.list ){
    if(has_whole_scores(method.list)){
        return( whole_scores(n, method.list) )
    }
    rank_score( n, method.list )
}

# The scores for a test whose null statistics may have been supplied. Null
# statistics that are whole numbers in pieces need scores of the same kind. Null
# statistics supplied as ordinary numbers were added in doubles, so the observed
# statistic must be too.
score_for_null <- function( n, method.list, score, stat.null ){
    if(is.null(score)){
        if(is.null(stat.null) || is_whole(stat.null)){
            score = default_score( n, method.list )
        } else {
            score = rank_score( n, method.list )
        }
    }
    if(!is.null(stat.null) && is_whole(stat.null) != is_whole(score)){
        stop( "The null statistics and the scores must both be whole numbers ",
              "kept in pieces (see as_whole()) or both be ordinary numbers." )
    }
    score
}

# count_stats() returns the number of null statistics.
count_stats <- function( stat.null ){
    if(is_whole(stat.null)){
        return( nrow(stat.null) )
    }
    length(stat.null)
}

# The null statistics after treatment and control labels are swapped: the
# scores of one group add up to the sum of all the scores minus the scores of
# the other group.
switch_null <- function( stat.null, score, n, method.list ){
    if(is_whole(stat.null)){
        if(is.null(score)){
            score = whole_scores( n, method.list )
        }
        total = whole_sums( matrix(1, nrow = n, ncol = 1), score )
        return( whole_subtract(total, stat.null) )
    }
    if(is.null(score)){
        score = rank_score( n, method.list )
    }
    sum(score) - stat.null
}


# tie_tolerance() returns the tie tolerance for a statistic x. Two sums of
# doubles that differ by no more than the tolerance count as tied
# (li-xinran/RIQITE#1).
tie_tolerance <- function(x){
    1e-9 * max(1, abs(x))
}

# tolerance_hides_difference() is TRUE where a gap between two statistics is
# inside the tie tolerance and yet too large to come from rounding. One
# addition of doubles can be off by about 1e-16 of the sum. A sum of 5,000
# scores can then be off by about 5,000 * 1e-16 = 5e-13 of the sum, which is
# below 1e-12 of the sum. The tolerance is 1e-9 of the sum, so 1e-12 of the
# sum is a thousandth of the tolerance. A gap larger than that means the two
# statistics really differ, and yet the comparison treats them as equal.
tolerance_hides_difference <- function(gap, tolerance){
    gap > tolerance / 1000 & gap <= tolerance
}
