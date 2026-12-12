# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
####### basics for testing quantiles of individual effects ########
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

#' score function of the ranks
#'
#' Calculate the scores of n units (ordered from low to high score) given a
#' specified test statistic, not allowing for ties.
rank_score <- function( n, method.list = list(name = "Wilcoxon") ){

    if ( method.list$name == "DIM" ) {
        stop( "Can't calculate rank scores for DIM" )
    }

    if(method.list$name == "Wilcoxon"){
        score = c(1:n)
        score = score/max(score)
        return(score)
    }

    if(method.list$name == "Stephenson"){
        score = choose( c(1:n) - 1, method.list$s - 1 )
        score = score/max(score)
        return(score)
    }

}


#' Generate matrix of complete randomization assignments
#'
#' Draw multiple assignments from a completely randomized experiment
#'
#' @param n Sample size
#' @param m Number units treated
#' @param nperm number of permutations.  Inf will generate all possible
#'   permutations.
#'
#' @export
assign_CRE <- function(n, m, nperm){
    if(is.finite(nperm)){
        Z.perm = matrix(0, nrow = n, ncol = nperm)
        for(iter in 1:nperm){
            Z.perm[sample( c(1:n), m, replace = FALSE ), iter] = 1
        }
    }

    if(is.infinite(nperm)){
        comb.all = combn(n, m)
        nperm = ncol(comb.all)
        Z.perm = matrix(0, nrow = n, ncol = nperm)
        for(iter in 1:nperm){
            Z.perm[comb.all[, iter], iter] = 1
        }
    }

    return(Z.perm)
}


#' Generate randomization dist of the rank score stat
#'
#'   Generate the null distribution of the given test statistic for an
#'   experiment with m treated out of n units.
#'
#' @param Z.perm Matrix of possible treatment assignments.  NULL will generate
#'   complete rand with nperm combinations.
#'
#' @param score The list of possible scores of the units (under a null,
#'   invariant under treatment assignment).  If null will generate from the
#'   passed method.list and given n, m.
#'
#' @return The statistic for each assignment. For Wilcoxon and Stephenson
#'   scores, and for scores made with [as_whole()], these are whole
#'   numbers kept in pieces (see [whole_sums()]). They can be passed on as `stat.null`. For
#'   other supplied scores they are an ordinary numeric vector.
#'
#' @export
null_dist <- function(n, m, method.list = NULL, score = NULL, nperm = 10^5, Z.perm = NULL){

    if ( method.list$name == "DIM" ) {
        stop( "Can't calculate canonical null distribution for DIM" )
    }

    # RIQITE's own scores are whole numbers and are added without rounding
    # (whole_numbers.R).
    if(is.null(score)){
        score = default_score( n, method.list )
    }

    if(is.null(Z.perm)){
        Z.perm = assign_CRE(n, m, nperm)
    } else {
        stopifnot( is.matrix(Z.perm) )
    }

    if(is_whole(score)){
        return( whole_sums(Z.perm, score) )
    }

    stat_null = rep(NA, ncol(Z.perm))
    for(iter in 1:ncol(Z.perm)){
        stat_null[iter] = sum( score[ Z.perm[, iter] == 1 ] )
    }

    return(stat_null)
}




#' @title fraction of null draws at least as extreme as the observed statistic
#'
#' @description Rank-score statistics are sums of rational scores, and
#'   floating point addition is not associative: two sums that are
#'   mathematically tied (summing the same multiset of scores in a
#'   different order) can differ in their last bit. A strict `>=`
#'   comparison then drops a null draw that should count as tied,
#'   undercounting the p-value (see li-xinran/RIQITE#1). This treats
#'   null draws within a small relative tolerance of `stat.obs` as tied.
#'
#' @param stat.null Vector of the test statistic under the null
#'   (e.g. from `null_dist()`).
#' @param stat.obs The observed (or hypothesized minimum) value of the
#'   test statistic to compare the null draws against.
pval_from_null <- function(stat.null, stat.obs){
    # Whole numbers are compared as they are: equal statistics are tied
    # and no others are.
    if(is_whole(stat.null)){
        return( mean( whole_compare(stat.null, stat.obs) >= 0 ) )
    }
    tolerance = tie_tolerance(stat.obs)
    n.doubtful = sum( tolerance_hides_difference(stat.obs - stat.null, tolerance) )
    if(n.doubtful > 0){
        warning( n.doubtful, " null statistic(s) are smaller than the ",
                 "observed statistic by more than rounding can explain, but ",
                 "by less than ", format(tolerance, digits = 2), ". RIQITE ",
                 "treats two sums of supplied scores that are this close as ",
                 "equal, so it included them among the statistics that are ",
                 "at least as large as the observed one, and the p-value may ",
                 "be too large. Scores that are whole numbers can be passed ",
                 "through as_whole(). RIQITE then adds them without rounding ",
                 "and compares them as they are." )
    }
    mean( stat.null >= stat.obs - tolerance )
}


#' @title sort the treated units using the "first" method
sort_treat <- function(Y, Z){
    r = rank(Y, ties.method = "first")
    ind.sort = sort.int(r, index.return = TRUE)$ix
    ind.sort.treat = ind.sort[Z[ind.sort] == 1]
    return(ind.sort.treat)
}



#' @title minimum stat value in H_{k,c}
min_stat <- function(Z, Y, k, c, method.list = NULL, score = NULL, ind.sort.treat = NULL) {
    n = length(Y)
    m = sum(Z)
    if(is.null(score)){
        score = default_score( n, method.list )
    }

    # sort the treated units
    if(is.null(ind.sort.treat)){
        ind.sort.treat = sort_treat(Y, Z)
    }

    # get xi vector
    xi = rep(c, n)
    if(k < n){
        xi[ ind.sort.treat[ ( m + 1 - min(m, n-k) ):m ] ] = Inf
    }

    # The ranks of the treated units under the hypothesis.
    treated.ranks = rank( Y - Z * xi, ties.method = "first" )[Z==1]

    if(is_whole(score)){
        treated = rep(0, n)
        treated[treated.ranks] = 1
        return( whole_sums( matrix(treated, ncol = 1), score ) )
    }

    # null_dist() adds the scores in the order of the ranks, and the order of
    # addition can change the last digits of a sum of doubles. Adding in the
    # same order here makes the observed statistic and the null statistics one
    # function of the set of treated ranks.
    stat.min = sum( score[ sort(treated.ranks) ] )

    return(stat.min)
}



### p-val for testing tau_{(k)} <= c ###
pval_H_k_c <- function(Z, Y, k, c,
                       method.list = NULL, score = NULL, stat.null = NULL,
                       nperm = 10^5, Z.perm = NULL, ind.sort.treat = NULL){
    n = length(Z)
    m = sum(Z)

    # get score if score is null #
    score = score_for_null( n, method.list, score, stat.null )

    # emp null dist #
    if(is.null(stat.null)){
        stat.null = null_dist(n, m, score = score, nperm = nperm, Z.perm = Z.perm, method.list = method.list )
    }

    # min stat value under H_{k,c} #
    stat.min = min_stat(Z, Y, k, c, score = score, ind.sort.treat = ind.sort.treat, method.list = method.list )

    # p-value #
    pval = pval_from_null( stat.null, stat.min )

    return(pval)
}


#' @title one-sided confidence interval (c, Inf) for all quantiles
#'
#' @description generate one-sided confidence intervals
#'
#' @param Z treatment assignment (vector)
#' @param Y outcome (vector)
conf_quant_larger <- function( Z, Y, k.vec = NULL, method.list = NULL, score = NULL, stat.null = NULL, nperm = 10^5,
                               Z.perm = NULL, alpha = 0.05, tol = 10^(-3), ind.sort.treat = NULL ){
    n = length(Z)
    m = sum(Z)

    # get score if score is null #
    score = score_for_null( n, method.list, score, stat.null )

    # emp null dist #
    if(is.null(stat.null)){
        stat.null = null_dist(n, m, score = score, nperm = nperm, Z.perm = Z.perm, method.list = method.list )
    }
    nperm = count_stats(stat.null)
    whole = is_whole(stat.null)

    # find threshold such that p-value <= alpha <===> test stat > threshold #
    if(whole){
        thres = stat.null[ whole_order(stat.null, decreasing = TRUE)[ floor(nperm * alpha) + 1 ] ]
        # Whole numbers need no tolerance.
        e = 0
    } else {
        thres = sort(stat.null, decreasing = TRUE)[ floor(nperm * alpha) + 1 ]

        # Tolerance for floating point ties between stat.min(c) and thres:
        # sums of doubles that are mathematically tied can land on either side
        # of a strict comparison (see li-xinran/RIQITE#1 and pval_from_null()
        # above).
        e = tie_tolerance(thres)
    }

    # Set to TRUE below if a statistic is ever larger than the threshold by
    # more than rounding can explain and is still treated as equal to it.
    doubtful = FALSE

    # f > e <==> the statistic is above the threshold <==> p-value <= alpha.
    # With whole numbers f is 1 above the threshold and -1 at or below
    # it. It is never 0, so that uniroot() goes to the place where the
    # statistic crosses the threshold and does not stop inside a run of ties.
    stat_minus_thres <- function(stat.min){
        if(whole){
            if( whole_compare(stat.min, thres) > 0 ){
                return( 1 )
            }
            return( -1 )
        }
        if( tolerance_hides_difference(stat.min - thres, e) ){
            doubtful <<- TRUE
        }
        stat.min - thres
    }

    # range of c #
    Y1.max = max(Y[Z==1])
    Y1.min = min(Y[Z==1])
    Y0.max = max(Y[Z==0])
    Y0.min = min(Y[Z==0])

    c.max = Y1.max - Y0.min + tol
    c.min = Y1.min - Y0.max - tol



    # sort the treated units
    if(is.null(ind.sort.treat)){
        ind.sort.treat = sort_treat(Y, Z)
    }

    if( is.null(k.vec) ){

        # conf interval for all quantiles tau_{(k)} #
        c.limit = rep(NA, n)

        for(k in n:(n-m)){
            # define the target fun #
            # f > 0 <==> p-value <= alpha
            # f decreases in c, p value increases in c
            if(k < n){
                c.max = c.limit[k+1]
            }
            f <- function(c){
                stat.min = min_stat(Z, Y, k, c, score = score, ind.sort.treat = ind.sort.treat)
                return( stat_minus_thres(stat.min) )
            }
            # check whether f(-Inf) = f(c.min) > 0 #
            if( f(c.min) <= e ){
                c.sol = -Inf
            }
            if( f(c.max) > e){
                c.sol = c.max
            }
            if( f(c.min) > e & f(c.max) <= e ){
                c.sol = uniroot(f, interval = c(c.min, c.max), extendInt = "downX", tol = tol)$root
                # find the min c st p-value > alpha <==> f <= 0 #
                c.sol = round(c.sol, digits = -log10(tol))
                if( f(c.sol) <= e ){
                    while( f(c.sol) <= e ){
                        c.sol = c.sol - tol
                    }
                    c.sol = c.sol + tol
                }else{
                    while(f(c.sol) > e ){
                        c.sol = c.sol + tol
                    }
                }
            }
            c.limit[k] = c.sol
        }

        if( n-m > 1){
            c.limit[1:(n-m-1)] = c.limit[n-m]
        }

        c.limit[c.limit > (Y1.max - Y0.min) + tol/2] = Inf
    }else{

        k.vec.sort = sort(k.vec, decreasing = FALSE)
        j.max = length(k.vec.sort)
        j.min = max( sum(k.vec <= (n-m)), 1)

        # conf interval for tau_{(k)} with k in k.vec#
        c.limit = rep(NA, j.max)

        for(j in j.max:j.min){
            # define the target fun #
            # f > 0 <==> p-value <= alpha
            # f decreases in c, p value increases in c
            k = k.vec.sort[j]
            if(j < j.max){
                c.max = c.limit[j+1]
            }
            f <- function(c){
                stat.min = min_stat(Z, Y, k, c, score = score, ind.sort.treat = ind.sort.treat)
                return( stat_minus_thres(stat.min) )
            }
            # check whether f(-Inf) = f(c.min) > 0 #
            if( f(c.min) <= e ){
                c.sol = -Inf
            }
            if( f(c.max) > e){
                c.sol = c.max
            }
            if( f(c.min) > e & f(c.max) <= e ){
                c.sol = uniroot(f, interval = c(c.min, c.max), extendInt = "downX", tol = tol)$root
                # find the min c st p-value > alpha <==> f <= 0 #
                c.sol = round(c.sol, digits = -log10(tol))
                if( f(c.sol) <= e ){
                    while( f(c.sol) <= e ){
                        c.sol = c.sol - tol
                    }
                    c.sol = c.sol + tol
                }else{
                    while(f(c.sol) > e ){
                        c.sol = c.sol + tol
                    }
                }
            }
            c.limit[j] = c.sol
        }


        if(j.min > 1){
            c.limit[1:(j.min-1)] = c.limit[j.min]
        }

        c.limit[c.limit > (Y1.max - Y0.min) + tol/2] = Inf
    }

    if(doubtful){
        warning( "At least one statistic was larger than the threshold ",
                 "for rejection by more than rounding can explain, but by ",
                 "less than ", format(e, digits = 2), ". RIQITE treats two ",
                 "sums of supplied scores that are this close as equal, so ",
                 "it did not reject there, and a confidence limit may be ",
                 "less sharp than it should be. Scores that are whole ",
                 "numbers can be passed through as_whole(). RIQITE then ",
                 "adds them without rounding and compares them as they are." )
    }

    return( c.limit )
}

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
#####  functions for testing quantiles of individual effects ######
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

### p value for testing tau_{(k)} <= or >= c ###


#' Randomization test for quantiles of individual treatment effects
#'
#' Obtain the p-value for testing the null hypothesis H0:
#' \eqn{\tau_{(k)} \leq c}, or \eqn{H0: \tau_{(k)} \geq c}, or
#' \eqn{H0: \tau_{(k)} = c}, where \eqn{\tau_{(k)}} denotes individual
#' treatment effect at rank k.
#'
#' @param Z An \eqn{n} dimensional treatment assignment vector.
#' @param Y An \eqn{n} dimensional observed outcome vector.
#' @param k An integer between 1 and n specifying which quantile of
#'   individual effect is of interest.
#' @param c A numerical object specifying the threshold for the null
#'   hypothesis.
#' @param alternative A character takes value "greater", "less" and
#'   "two.sided", indicating the alternative hypothesis.
#' @param method.list A list specifies the choice of the rank sum test
#'   statistic. For example, list(name="Wilcoxon") means the Wilcoxon
#'   rank sum statistic, and list(name = "Stephenson", s = 10) means
#'   the Stephenson rank sum statistic with parameter s=10.
#' @param score An \eqn{n} dimensional transformed ranks, i.e.,
#'   (phi(1), phi(2), ..., phi(n)), where phi() denotes the rank
#'   transformation function. Scores given as ordinary numbers are added
#'   in doubles, and two statistics within a tolerance of 1e-9 of each other
#'   count as tied. A warning says when that tolerance may have taken
#'   different statistics for ties. Whole-number scores given through
#'   [as_whole()] are added without rounding and need no tolerance.
#' @param stat.null An vector whose empirical distribution
#'   approximates the randomization distribution of the rank sum
#'   statistic.
#' @param nperm A positive integer representing the number of
#'   permutations for approximating the randomization distribution of
#'   the rank sum statistic.
#' @param Z.perm A \eqn{n \times nperm} matrix that specifies the
#'   permutated assignments for approximating the null distribution of
#'   the test statistic.
#' @param switch A logical object indicating whether performing
#'   treatment label switching to make the treated group have larger
#'   size.
#'
#' @return The p-value for testing the specified null hypothesis of
#'   interest.
#' @export
pval_quantile <- function(Z, Y, k,
                          c, alternative = "greater",
                          method.list = list( name = "Stephenson", s = 10 ),
                          score = NULL, stat.null = NULL, nperm = 10^6, Z.perm = NULL,
                          switch = TRUE ){

    # Check inputs
    if ( is.null( Y ) || !is.numeric( Y ) ) {
        stop( "Need to pass Y as numeric value for outcome" )
    }
    if ( !(length(unique(Z)) == 2 &&
           all( sort( unique( Z ) ) == c(0,1) ) ) ) {
        stop( "Need to pass Z as vector of 0/1 values for control/treatment assignment" )
    }
    stopifnot( length(Y) == length(Z) )

    n = length(Z)

    # switching for larger treated group #
    if( sum(Z==1) < n/2 & switch ){
        Z = 1-Z
        Y = -1 * Y
        if(!is.null(stat.null)){
            stat.null = switch_null( stat.null, score, n, method.list )
        }
        # Supplied assignments describe the original labels.
        if(!is.null(Z.perm)){
            Z.perm = 1 - Z.perm
        }
    }

    if(alternative == "greater"){
        pval = pval_H_k_c(Z = Z, Y = Y, k = k, c = c, method.list = method.list, score = score,
                          stat.null = stat.null, nperm = nperm, Z.perm = Z.perm)
        return(pval)
    }

    if(alternative == "less"){
        pval = pval_H_k_c(Z = Z, Y = -1 * Y, k = n+1-k, c = -1 * c, method.list = method.list, score = score,
                          stat.null = stat.null, nperm = nperm, Z.perm = Z.perm)
        return(pval)
    }

    if(alternative == "two.sided"){
        pval.greater = pval_H_k_c(Z = Z, Y = Y, k = k, c = c, method.list = method.list, score = score,
                                  stat.null = stat.null, nperm = nperm, Z.perm = Z.perm)
        pval.less = pval_H_k_c(Z = Z, Y = -1 * Y, k = n+1-k, c = -1 * c, method.list = method.list, score = score,
                               stat.null = stat.null, nperm = nperm, Z.perm = Z.perm)
        pval = 2 * min(pval.greater, pval.less)
        return(pval)
    }
}



#' Randomization inference for quantiles of individual treatment
#' effects
#'
#' Obtain one-sided or two-sided confidence intervals for all
#' quantiles of individual treatment effects
#'
#' @param Z An \eqn{n} dimensional treatment assignment vector.
#' @param Y An \eqn{n} dimensional observed outcome vector.
#' @param k.vec A vector that specifies the quantiles of individual
#'   effects under investigation. If it equals NULL, then we consider
#'   all quantiles of individual effects.
#' @param alternative A character takes value "greater", "less" and
#'   "two.sided", indicating whether the confidence intervals are
#'   one-sided with lower or upper confidence limits or two-sided.
#' @param method.list A list specifies the choice of the rank sum test
#'   statistic. For example, list(name="Wilcoxon") means the Wilcoxon
#'   rank sum statistic, and list(name = "Stephenson", s = 10) means
#'   the Stephenson rank sum statistic with parameter s=10.
#' @param score An \eqn{n} dimensional transformed ranks, i.e.,
#'   (phi(1), phi(2), ..., phi(n)), where phi() denotes the rank
#'   transformation function. Scores given as ordinary numbers are added
#'   in doubles, and two statistics within a tolerance of 1e-9 of each other
#'   count as tied. A warning says when that tolerance may have taken
#'   different statistics for ties. Whole-number scores given through
#'   [as_whole()] are added without rounding and need no tolerance.
#' @param stat.null An vector whose empirical distribution
#'   approximates the randomization distribution of the rank sum
#'   statistic.  If NULL, this will be calculated internally.
#' @param nperm A positive integer representing the number of
#'   permutations for approximating the randomization distribution of
#'   the rank sum statistic.
#' @param Z.perm A \eqn{n \times nperm} matrix that specifies the
#'   permutated assignments for approximating the null distribution of
#'   the test statistic.
#' @param alpha A numerical object, where 1-alpha indicates the
#'   confidence level.
#' @param tol A numerical object specifying the precision of the
#'   obtained confidence intervals. For example, if tol = 10^(-3),
#'   then the confidence limits are precise up to 3 digits.
#' @param switch A logical object indicating whether performing
#'   treatment label switching to make the treated group have larger
#'   size.
#'
#' @return A dataframe with each row corresponding to the lower and
#'   upper confidence limits of the given tau(k).  Column names of
#'   "lower" and "upper".
#'
#' @export
ci_quantile <- function(Z, Y, k.vec = NULL, alternative = "greater",
                        method.list = list( name = "Stephenson", s = 10 ),
                        score = NULL, stat.null = NULL, nperm = 10^6, Z.perm = NULL, alpha = 0.05,
                        tol = 10^(-3), switch = TRUE){
    # Check inputs
    if ( is.null( Y ) || !is.numeric( Y ) ) {
        stop( "Need to pass Y as numeric value for outcome" )
    }
    if ( !(length(unique(Z)) == 2 &&
           all( sort( unique( Z ) ) == c(0,1) ) ) ) {
        stop( "Need to pass Z as vector of 0/1 values for control/treatment assignment" )
    }
    stopifnot( length(Y) == length(Z) )

    n = length(Z)

    # switching for larger treated group #
    if( switch && sum(Z==1) < n/2 ){
        Z = 1-Z
        Y = -1 * Y
        if(!is.null(stat.null)){
            stat.null = switch_null( stat.null, score, n, method.list )
        }
        # Supplied assignments describe the original labels.
        if(!is.null(Z.perm)){
            Z.perm = 1 - Z.perm
        }
    }



    if(is.null(k.vec)) {
        conf.int = data.frame(k = c(1:n), lower = rep(NA, n), upper = rep(NA, n))
    } else {
        k.vec = sort(k.vec, decreasing = FALSE)
        conf.int = data.frame(k = k.vec, lower = rep(NA, length(k.vec)), upper = rep(NA, length(k.vec)))
    }


    if( alternative == "greater" ) {
        c.lower = conf_quant_larger(Z = Z, Y = Y, k.vec = k.vec, method.list = method.list, score = score,
                                    stat.null = stat.null, nperm = nperm, Z.perm = Z.perm, alpha = alpha, tol = tol )
        conf.int$upper = Inf
        conf.int$lower = c.lower
    }

    if( alternative == "less" ) {
        if(is.null(k.vec)){
            k.vec.rev = NULL
        }else{
            k.vec.rev = n+1-k.vec
        }
        c.upper = -1 * rev( conf_quant_larger(Z = Z, Y = -1 * Y, k.vec = k.vec.rev, method.list = method.list, score = score,
                                              stat.null = stat.null, nperm = nperm, Z.perm = Z.perm,  alpha = alpha, tol = tol ) )
        conf.int$upper = c.upper
        conf.int$lower = -Inf
    }

    if(alternative == "two.sided") {
        c.lower = conf_quant_larger(Z = Z, Y = Y, k.vec = k.vec, method.list = method.list, score = score,
                                    stat.null = stat.null, nperm = nperm, Z.perm = Z.perm, alpha = alpha/2, tol = tol )

        if(is.null(k.vec)){
            k.vec.rev = NULL
        }else{
            k.vec.rev = n+1-k.vec
        }
        c.upper = -1 * rev( conf_quant_larger(Z = Z, Y = -1 * Y, k.vec = k.vec.rev, method.list = method.list, score = score,
                                              stat.null = stat.null, nperm = nperm, Z.perm = Z.perm,  alpha = alpha/2, tol = tol ) )
        conf.int$upper = c.upper
        conf.int$lower = c.lower
    }


    class( conf.int ) = c( "ciresult", class(conf.int) )
    attr( conf.int, "args" ) <- list( alternative = alternative,
                                      k.vec = k.vec,
                                      alpha = alpha,
                                      tol = tol,
                                      nperm = nperm,
                                      n = length(Z),
                                      m = sum( Z==1 ),
                                      method.list = method.list )
    return(conf.int)
}





#### Testing/Demo code ####

if( FALSE ){
    n = 100
    m = 50
    Z = sample( c(rep(1, m), rep(0, n-m)) )
    Y = rnorm(n) + 2 * Z
    method.list = list( name = "Stephenson", s = 6 )

    k.vec = c(1:n)
    alternative = "two.sided"

    stat.null = RIQITE:::null_dist( n, m, method.list = method.list, nperm = 10^3 )


    a = ci_quantile(Z, Y,
                    alternative = alternative, method.list = method.list,
                    stat.null = stat.null, alpha = 0.05,
                    tol = 10^(-3), switch = FALSE)
    head( a )
    class( a )

    b = ci_quantile(Z, Y, k.vec = k.vec,
                    alternative = alternative, method.list = method.list,
                    stat.null = stat.null, alpha = 0.05,
                    tol = 10^(-3), switch = FALSE)

    cbind(a[k.vec, ], b)
}



