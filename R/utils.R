#' Set an advanced argument
#'
#' @param name Name of the advanced argument to look for in ...
#' @param value The default value of the advanged argument
#' @keywords internal
#' @noRd
.advanced_argument <- function(name, value, ...) {
    args <- list(...)
    if (!name %in% names(args)) {
        return(value)
    } else {
        return(args[[name]])
    }
}

#' Run a function only using it's formal arguments. That is, stop using ...
#' recursively.
#'
#' @param fun A function to use (the actual function, not the character)
#' @param ... A set of arguments. Only those matching the formal definition of
#' `fun` will be used when evaluating `fun`.
#' @param hiddenArgs A named list of additional arguments to use that are not
#' part of the formal definition of the function.
#'
#' @importFrom methods formalArgs
#' @keywords internal
#' @noRd
.runFunFormal <- function(fun, ..., hiddenArgs = NULL) {
    ## Identify the formal arguments and the supplied info
    formal <- formalArgs(fun)
    args <- list(...)

    ## Match any of the remaining formal arguments and drop any of the
    ## extra stuff in ... which doesn't match the formal arguments
    input <- args[names(args) %in% formal]
    if (!is.null(hiddenArgs)) input <- c(input, hiddenArgs)

    ## Evaluate the function
    result <- do.call(fun, input)
    return(result)
}

## Check that 'lowMemDir' was specified when preprocessCoverage() used it.
## Used by calculateStats() and calculatePvalues().
.check_lowMemDir <- function(lowMemDir, coverageProcessed,
        call = rlang::caller_env()) {
    if (is.null(lowMemDir) && is.null(coverageProcessed)) {
        cli::cli_abort(c(
            "{.arg lowMemDir} must be specified.",
            "i" = "{.fn preprocessCoverage} was used with a non-NULL
            {.arg lowMemDir}, so please use the same {.arg lowMemDir} here."
        ), call = call)
    }
    invisible(TRUE)
}
