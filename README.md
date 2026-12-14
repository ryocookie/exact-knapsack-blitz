# Exact Knapsack Blitz

[![make.fun · u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5](https://make.fun/badge/u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5.svg)](https://make.fun/bounty/u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5)
[![rank](https://make.fun/badge/u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5/ryocookie/exact-knapsack-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5)
[![reward](https://make.fun/badge/u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5/ryocookie/exact-knapsack-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5)

Exact 0/1 knapsack solver for batches of up to 64 instances with at most
36 items each (weights, values and capacity up to 10^12), in pure
Python 3.13 standard library. Least CPU time wins; every answer is the
exact optimum.

## Method

Each instance goes through the cheapest exact route that fits it:

1. **Preprocessing** — items heavier than the capacity are dropped; if
   everything fits the answer is the total value. Weights are scaled by
   their gcd and identical items are compressed by binary splitting.
2. **Subset sum** (every `v == w`) — a Python int as a reachable-weight
   bitset when the scaled capacity is moderate, otherwise a
   weight-only meet in the middle.
3. **Small d-sum bitset DP** — writing value as
   `scale * weight + sum(v - w)`, instances whose achievable `v - w`
   sums are few (profit ceiling, strongly correlated, ...) are solved
   with one weight bitset per d-sum.
4. **Capacity DP** when the scaled capacity times the item count is
   small.
5. **Core reduction** — items are sorted by exact efficiency `v/w`.
   A lower bound comes from greedy fills, a break-item swap and local
   improvement (1-1 swaps, drop-one/refill). Reduced-cost fixing then
   pins every item whose flipped LP bound cannot beat the lower bound,
   leaving a small core around the break item.
6. **Core solving** — branch and bound with the LP (fractional
   knapsack) bound from prefix sums when efficiencies spread widely;
   otherwise meet in the middle on Pareto lists. Each half's Pareto
   list is built incrementally from packed `(weight << 46 | value)`
   subset sums, merging sorted runs and dropping dominated states, and
   the halves are joined with a two-pointer sweep.

All bounds are computed in exact integer arithmetic (the LP bound is
floored, which stays a valid upper bound).

## Run

In grading the program reads `/input/<id>.in` and writes
`/output/<id>.out` (`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`
override the directories). Without an input directory it reads stdin
and writes stdout:

```sh
python3 main.py < sample.txt
```

Input: line 1 is `T`; each instance is a line `N W` followed by `N`
lines `w v`. Output: one exact maximum total value per line.
