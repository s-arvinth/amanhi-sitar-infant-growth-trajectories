# Slow tests (model fitting, bootstrap) run only when AMANHISITAR_SLOW=true
skip_if_fast <- function() testthat::skip_if_not(identical(tolower(Sys.getenv("AMANHISITAR_SLOW")), "true"), "slow test: set AMANHISITAR_SLOW=true to run")
