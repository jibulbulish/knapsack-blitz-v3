# 0/1 Knapsack Blitz — solver v3

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/jibulbulish/knapsack-blitz-v3/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/jibulbulish/knapsack-blitz-v3/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver, Python 3.13 standard library only, built for the
[make.fun competition "0/1 Knapsack Blitz: Fastest Solver Wins"](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).
Reads a batch from `/input/<id>.in`, writes one answer line per case to
`/output/<id>.out`. Every answer is the exact optimal total value.

## What changed vs v2

- **Faster LP pegging (the main solver win):** density sort without a
  per-item lambda, prefix sums replaced by an early-stopping scan (only
  the fractional break item is needed), totals maintained incrementally
  instead of re-summed after every round, and one cross-multiplication
  per item in the fixing loop instead of two. Same fixed items, same
  answers — just less work per round.
- **Two fewer imports (`itertools`, `operator`):** import cost does not
  net out against the null-entry control, and nothing in the hot path
  needs them any more.
- **Per-case dispatch split by size:** small cases (n ≤ 64) take the
  direct index-comprehension path; large cases keep the C-speed slice
  path with the all-fit shortcut. The grouping reduction now consumes
  the lazy `zip` directly instead of a materialised tuple list.
- **Pegging gate tried and rejected:** skipping pegging when the DP
  looked cheap measured slower everywhere (the bit-count cost model
  underestimates real DP cost), so v3 always pegs when n ≥ 20, like v1/v2.

## Methods (chosen per case by estimated cost)

- all-fit shortcut, SWAR packed DP over capacity, SWAR packed DP over
  values, meet in the middle (n ≤ 34), Pareto-frontier fallback.
- Grouping reductions (equal weight / equal value) and LP pegging with
  exact integer arithmetic, as in v1/v2.

## License

MIT — see `LICENSE`.
