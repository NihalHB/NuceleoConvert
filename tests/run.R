results <- testthat::test_dir("tests/testthat",reporter="summary",stop_on_failure=TRUE)
totals <- as.data.frame(results)
print(colSums(totals[c("passed","failed","skipped","warning","error")]))
