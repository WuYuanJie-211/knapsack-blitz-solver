# Knapsack Blitz Solver

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/WuYuanJie-211/knapsack-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/WuYuanJie-211/knapsack-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

An exact 0/1 knapsack solver in pure Python 3 (standard library only),
built for the make.fun "0/1 Knapsack Blitz: Fastest Solver Wins" bounty.

## How it runs

`main.py` reads every `/input/<id>.in` file and writes the matching
`/output/<id>.out`; with no input files present it reads standard input
and writes standard output instead. Input format: first line `T`, then
per case a line `N W` followed by `N` lines of `weight value`. Output is
one line per case: the exact maximum total value within capacity `W`.

## How it stays fast

Each case is dispatched to the cheapest exact method for its shape:

- everything fits: answer is the total value, no DP at all;
- large cases first go through reduced-cost fixing around the
  fractional-knapsack optimum: items whose reduced cost beats the
  LP-versus-greedy gap are provably fixed in or out, which typically
  shrinks thousands of items to a core of a handful (with a wide safety
  margin over float error, so fixing stays exact);
- small capacity: capacity DP, list-comprehension relaxation for wide
  tables and a plain loop for narrow ones;
- small total value: value DP (lightest weight per value) with a binary
  search over suffix minima;
- few items but huge capacity and values: meet-in-the-middle, both
  halves pruned to Pareto frontiers and paired in one pointer walk;
- anything else: exact Pareto-frontier DP over nondominated states.

Identical items are collapsed into binary-split bundles before the DP,
and items that cannot fit or carry no value are dropped up front.
Subset-sum shapes (identical densities, where fixing can do nothing)
are detected from a sample and sent straight to DP.
