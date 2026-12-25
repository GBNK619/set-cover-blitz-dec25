# Strategy

## Problem

Batch of T (1..64) exact set-cover instances: universe U (1..40), M (1..64)
subsets. Answer per instance: fewest subsets covering the universe, or -1.
Scored on least CPU; per-test wall cap 1.7 s including Python start. The
grader reads `/input/<id>.in` and writes `/output/<id>.out`.

## Method (main.py, v2)

- Subsets as Python int bitmasks. Empty, duplicate and dominated subsets
  (contained in another subset) are dropped.
- Elements are renumbered by increasing degree, so the rarest uncovered
  element is the lowest set bit of the uncovered mask — O(1) branch choice.
- Upper bound: greedy cover, then strip picks made redundant by later ones.
- Lower bounds, both O(1)-ish per search node:
  - subset sizes: smallest d whose d largest subset sizes reach the
    uncovered count (precomputed prefix sums);
  - packings: four greedy maximal sets of elements no two of which share a
    subset (different element orders); `|packing & uncovered|` bounds the
    subsets still needed.
- Proof by iterative deepening: DFS decision search for a cover of
  lb, lb+1, ... subsets, stopping at the greedy upper bound.
  - Branch on the rarest uncovered element; candidates are the subsets
    holding it, filtered by the minimum gain the size bound requires,
    ordered by new coverage (tie-break: coverage of rare elements),
    dominated candidates skipped.
  - Partition branching: branch i bans candidates 0..i-1, so each cover is
    explored once, under the first candidate it uses — no permutation
    duplicates.
  - Failed `(uncovered, banned)` states memoised with the largest depth
    that failed; the table is shared across deepening rounds.

Alternatives measured and rejected: plain rarest-element DFS without the
ban partition (~1.5x nodes), dynamic rarest-element scan, include/exclude
branching on subsets (far worse), level-by-level BFS with dominance
(state explosion), fractional/LP weights (bound cut nodes ~30% but the
weight computation cost more than it saved in pure Python), randomized
greedy upper bounds (cost more than the search they saved).

## Validation

- Public examples, exact match on all four: ex1-brief, ex2-edges (40),
  p1-practice (62), p2-large (49). Local wall time per batch including
  Python start (min of 5, shared/throttled CPU): 29 / 110 / 294 / 241 ms —
  well under the 1.7 s cap.
- Brute force: 3,000 random small instances (U<=14, M<=16, densities
  0.1..0.6, including impossible ones) — 0 mismatches against exhaustive
  combination search.
- Synthetic hard batches, U=40 M=64, 20 instances each: subset size 4 ->
  107 ms, size 5 -> 200 ms, size 7 -> 201 ms, size 8 -> 431 ms.

Validated locally before submission.
