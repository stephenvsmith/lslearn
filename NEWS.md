# lslearn 0.0.0.2

* Fixed `snl()`'s skeleton search: separating sets for a pair of nodes
  `(i, j)` within a target's neighborhood are now drawn from `N1(i) \ {j}`
  and `N1(j) \ {i}` (searched separately, short-circuiting the second
  search once the pair is already separated), matching the revised
  Algorithm 2, line 3, and its correspondence to CML's own local-skeleton
  rule (Algorithm 1, line 9) -- SNL is now exactly "CML's local-skeleton
  rule applied to one target at a time."

  Previously, every pair in a target's neighborhood drew candidate
  separating sets from one pool shared across the whole neighborhood
  (`N1(t) u N2(t)`). For targets with large Markov blankets this pool
  grows with the *combined* size of every neighbor's own neighborhood,
  not just the pair's, making the number of candidate conditioning sets
  explode combinatorially near high-degree ("hub") targets and causing
  `snl()` to hang or exhaust memory on some real networks.

# lslearn 0.0.0.1

* Initial version.
