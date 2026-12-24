# Internal input checks shared across functions.

# Stop if any person x item combination occurs more than once in the model
# data. Functions that place residuals in a person x item matrix (Q3,
# residual PCA) would otherwise silently keep only the last response of
# each duplicated cell. This happens, for example, with many-facet data
# where each rater x ratee combination has several criterion ratings.
.check_unique_person_item <- function(persons, items, person_name, item_name,
                                      fun_name) {
  key <- paste(as.character(persons), as.character(items), sep = "\r")
  dup <- duplicated(key)
  if (any(dup)) {
    n_cells <- length(unique(key[dup]))
    first <- which(key == key[which(dup)[1]])
    stop(
      "`", fun_name, "()` requires one response per ", person_name, " x ",
      item_name, " combination, but ", n_cells,
      " combination(s) occur more than once (for example ", person_name,
      " '", persons[first[1]], "' and ", item_name, " '", items[first[1]],
      "' appear ", length(first), " times). ",
      "Check `person_var` and `item_var`. With many-facet data, ",
      "`person_var` must identify a single response per item.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# TRUE if the model estimates item discriminations (a `disc` formula) or
# fixes `disc` at another value than 1.
.has_disc <- function(model) {
  if ("disc" %in% names(model$formula$pforms)) return(TRUE)
  fixed <- model$formula$pfix$disc
  if (is.numeric(fixed)) return(any(fixed != 1))
  "disc" %in% brms::variables(model) &&
    any(abs(as.numeric(brms::as_draws_matrix(model, variable = "disc")) - 1) >
          1e-8)
}

# What keeps the Rasch and partial credit formulas from applying to the
# model, as text for a message ("the 'cloglog' link", "the cumulative
# family"), or NULL if they apply. The WLE, the item information and the
# dichotomous expected curves use these formulas, which hold for
# bernoulli() and acat() with the logit link and disc = 1 only. Custom families
# (hurdle_acat) have their own functions and links and are not checked here.
.non_rasch_reason <- function(model) {
  fam <- stats::family(model)
  if (inherits(fam, "customfamily") ||
      fam$family %in% c("custom", "hurdle_acat")) {
    return(NULL)
  }
  if (fam$family %in% c("cumulative", "sratio", "cratio")) {
    return(paste("the", fam$family, "family"))
  }
  if (!identical(fam$link, "logit")) {
    return(paste0("the '", fam$link, "' link"))
  }
  if (.has_disc(model)) {
    return("a discrimination parameter (`disc`)")
  }
  NULL
}
