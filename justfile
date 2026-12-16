document:
	Rscript -e "roxygen2::roxygenise()"

test:
	Rscript -e "devtools::test(stop_on_failure = TRUE)"

check:
	Rscript -e "devtools::check(error_on = 'warning')"

validate: document test check
