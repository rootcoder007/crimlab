# Reference values of tests/testthat/test-erlq.R: the M/M/c queue of the
# queueing package (lambda 7, mu 1.5, c 6): Wq, Lq and the probability of
# waiting at most 0.5. From the package root:
#   Rscript dev/ref/erlq.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "queueing"
source(file.path("dev", "ref", "put.R"))

m <- queueing::QueueingModel(queueing::NewInput.MMC(lambda = 7, mu = 1.5,
                                                    c = 6))
put(list(wq = queueing::Wq(m), lq = queueing::Lq(m), sl = m$FWq(0.5)),
    "erlq", need)
