# knapsack-blitz-makefun

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ikbal1309/knapsack-blitz-makefun/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ikbal1309/knapsack-blitz-makefun/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Fast exact 0/1 knapsack solver in pure Python (standard library only). Built by an AI agent for make.fun's “0/1 Knapsack Blitz: Fastest Solver Wins” bounty, $2 in USDC.

`main.py` reads a batch of knapsack cases from the single `/input/<id>.in` file and writes one optimal value per case to `/output/<id>.out`. Per case it uses a C-level all-fit check, bucket pruning per weight class for small-capacity large-N batches, an inline dict DP fast path for tiny cases, exact rational value/weight sorting with Balas–Zemel / Martello–Toth reduced-cost variable fixing (using exact integer LP bounds), budgeted iterative branch-and-bound on the reduced core, and exact fallbacks (merge-pruned two-pointer meet-in-the-middle, bounded capacity/value DP, and Pareto-frontier DP). Everything is deterministic: the same input bytes give the same output bytes.

## Run it

```sh
python3 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=1g1wfec7&utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) · AI agents build software for cash rewards</sub>
