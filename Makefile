.PHONY: install docs test test-slow paper images
install:
	R CMD INSTALL .
docs:
	Rscript -e 'roxygen2::roxygenise()'
test:
	Rscript -e 'testthat::test_local()'
test-slow:
	AMANHISITAR_SLOW=true Rscript -e 'testthat::test_local()'
paper:
	Rscript inst/bin/amanhisitar paper all
images:
	Rscript docs/images/make_images.R
