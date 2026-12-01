test_that("the regression workflow demo runs", {
  f <-system.file("demo", "regression_workflow.R", package = "evbtot")
  skip_if(!nzchar(f), "demo not installed")
  expect_error(utils::capture.output(source(f, local = new.env())), NA)
})
