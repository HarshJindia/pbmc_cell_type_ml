source("src/xgb_decode.R")

labels <- c("A", "B", "C")
p <- matrix(c(.8, .1, .1, .1, .2, .7, .1, .8, .1), nrow = 3, byrow = TRUE)
expected <- c("A", "C", "B")
stopifnot(identical(as.character(decode_xgb_probabilities(p, 3L, labels)), expected))
stopifnot(identical(as.character(decode_xgb_probabilities(as.vector(t(p)), 3L, labels)), expected))
stopifnot(identical(levels(decode_xgb_probabilities(p, 3L, labels)), labels))

# R matrix(..., byrow=TRUE) on an existing matrix scrambles row order.
scrambled <- matrix(p, ncol = 3, byrow = TRUE)
stopifnot(!identical(scrambled, p))

bad_shape <- try(decode_xgb_probabilities(p, 2L, labels), silent = TRUE)
stopifnot(inherits(bad_shape, "try-error"))
bad_prob <- p
bad_prob[1, 1] <- 2
stopifnot(inherits(try(decode_xgb_probabilities(bad_prob, 3L, labels), silent = TRUE), "try-error"))
cat("Multiclass decoder regression tests passed.\n")
