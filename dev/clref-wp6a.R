# Reference cases of the wp6a functions (queues and forecasts); in the
# format of dev/clref.R (ok() and bad() of its prelude), appended to its
# cases at integration.

# mgq()
ok("mgq", lam = 10 / 60, mu = 1 / 5.5, cs2 = (4 / 5.5)^2)
ok("mgq", lam = 0.5, mu = 0.2, cs2 = 0.6, c = 3, ca2 = 0.8)
ok("mgq", lam = 0.1, mu = 0.25, cs2 = 0.5, ca2 = 2)
bad("mgq", lam = 1, mu = 1)
bad("mgq", lam = 1, mu = 2, c = 1.5)
