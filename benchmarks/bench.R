a <- commandArgs(trailingOnly=TRUE)
d <- read.csv(a[1])
x <- d[[a[2]]]
y <- d[[a[3]]]
start <- proc.time()[["elapsed"]]
value <- cor(x, y, method=a[4])
elapsed <- proc.time()[["elapsed"]] - start
cat(sprintf("MEASURE %.17g %.12g %d\n", value, elapsed, length(x)))
