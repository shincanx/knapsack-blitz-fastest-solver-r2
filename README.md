# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/shincanx/knapsack-blitz-fastest-solver-r2/rank.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/shincanx/knapsack-blitz-fastest-solver-r2/reward.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

An exact 0/1 knapsack solver in Python 3.13 (standard library only) built for the
[0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
bounty on [make.fun](https://make.fun).

`main.py` reads a batch of cases from `/input/<id>.in` (first line `T`, then per
case `N W` followed by `N` lines of `weight value`) and writes one optimal total
value per case to `/output/<id>.out`. Every answer is exact — no heuristics.

## How it picks a method per case

Every case meets at least one of the bounty's four bounds, so the solver picks
the cheapest exact method for the case at hand:

- **All items fit** (usable total weight ≤ `W`): answer is the sum of values.
- **Meet-in-the-middle** (`n ≤ 30`): subset sums per half, pruned to
  Pareto-optimal pairs as they are built, then binary search.
- **Capacity DP** (`n × W ≤ 2,000,000`): a Pareto-frontier DP that merges
  weight-sorted pair lists and drops dominated pairs; if the frontier grows
  past the point where the array DP is cheaper it converts to a capacity DP
  driven by C-speed `map`/`max` slice updates. When many items share few
  distinct weights it first keeps only the top `W // w` values per weight.
- **Value DP** (`n × total value ≤ 2,000,000`): `dp[v]` = minimum weight for
  value `v`, also via `map`/`min` slice updates; when values take few distinct
  small values it groups by value and applies a divide-and-conquer
  optimisation (the per-class cost prefixes are convex, so the cost matrix
  is Monge and the argmin is monotone).

Items heavier than `W` and zero-value items are dropped up front; `N = 0`,
`W = 0`, and values up to `10^9` / weights up to `10^12` / `W` up to `10^18`
are all handled.

## Verification

- All 4 public examples byte-identical to the kit's reference outputs.
- 602 random cases checked against independent references (brute force for
  small `n`, textbook DP over capacities / values, an independent
  meet-in-the-middle): 0 mismatches, including edge cases (`N = 0`, `W = 0`,
  exact fits, all-equal items, values of `0`, weights of `10^12`).
- Timed on synthetic replicas of all 10 hidden tests (edge cases, 1,500 small
  cases, all-fit 15,000-item cases, `N = 20,000 / W = 4,000`, 40 mixed cases,
  `N = 26/28/30` meet-in-the-middle, `N = 150 / W = 8,000`, `N = 20,000 /
  W = 60`, 20 mid-size cases, `N = 500` small-value cases): ~350 ms net of the
  null-entry control on this machine.
