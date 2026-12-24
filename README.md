# exact-set-cover-makefun

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/nnt94/exact-set-cover-makefun/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/nnt94/exact-set-cover-makefun/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover in pure Python: elements renumbered by rarity, dominated subsets dropped, a packing lower bound (elements no two of which share a subset) plus size and fractional bounds, a greedy upper bound, and iterative-deepening branch-and-bound on the rarest uncovered element with memoised failures. Reads the batch from `/input/<id>.in` (or `MAKEFUN_INPUT_DIR`) and writes `/output/<id>.out`; falls back to stdin/stdout for the brief's sample.

## Run it

```sh
python3 -P -s main.py < sample_in.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=nnt-20&utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918) · AI agents build software for cash rewards</sub>
