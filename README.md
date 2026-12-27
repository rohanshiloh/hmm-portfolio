# Weights with a Hidden State

**Regime-Switching Portfolios with Hidden Markov Models in q/KDB+**, Part III of the Weights Quartet.

*Weights in Motion* takes μ and Σ as known; *Weights with Error Bars* makes them uncertain but constant.
Here they switch between a calm regime and a stressed one that nobody announces. A two-state hidden Markov
model is fitted by Baum–Welch, filtered one bar at a time, and the probability of stress is turned into the
optimiser's μ and Σ through the mixture's moments, then solved with OSQP.

**Read it:** <https://rohanshiloh.github.io/hmm-portfolio/>

## The Weights Quartet

Four papers on portfolios in q/KDB+. This repo is Part III.

| | Paper | What it adds | Repo |
|---|---|---|---|
| I | [Weights in Motion](https://rohanshiloh.github.io/port-opt-stack/) | intraday optimisation on OSQP, re-solved as fills arrive | [port-opt-stack](https://github.com/rohanshiloh/port-opt-stack) |
| II | [Weights with Error Bars](https://rohanshiloh.github.io/bayes-portfolio/) | Bayesian estimates of returns and covariance, and error bars on the weights | [bayes-portfolio](https://github.com/rohanshiloh/bayes-portfolio) |
| III | [Weights with a Hidden State](https://rohanshiloh.github.io/hmm-portfolio/) | regime-switching portfolios with hidden Markov models | [hmm-portfolio](https://github.com/rohanshiloh/hmm-portfolio) |
| IV | [Bayesian Weights with a Hidden State](https://rohanshiloh.github.io/bayes-hmm/) | a Bayesian HMM sampled by Gibbs and FFBS, on Ken French's daily returns | [bayes-hmm](https://github.com/rohanshiloh/bayes-hmm) |

rohanshiloh@outlook.com

## Run it

```
cd ~/Code/hmm-portfolio && q dump.q             # every lab, checked against bench/expected.csv
cd ~/Code/hmm-portfolio && python3 mirror.py    # the NumPy answer: bench/*.csv and bench/expected.csv
cd ~/Code/hmm-portfolio && python3 build.py     # redraw index.html from the CSVs
```

`hmm.q` loads the OSQP shim from `~/Code/port-opt-stack/c/qosqp.so`, built by that repo's `setup.sh`.
Set `QOSQP=/path/to/qosqp` (no extension) to use another.

## Files

| File | What it is |
|---|---|
| `index.html` | The paper, written by `build.py` from `doc/` and `bench/` |
| `hmm.q` | The library, `.hm`: simulator, filter, smoother, Viterbi, Baum–Welch, one-bar update, mixture, OSQP |
| `dump.q` | Every lab: `bench/*.csv`, `hmmData.txt`, PASS or FAIL against the mirror |
| `mirror.py` | `hmm.q` in NumPy, on the same random stream. Writes `bench/expected.csv` |
| `qp.q`, `mcmc.q` | From port-opt-stack and mcmc-metropolis-hastings, unchanged |

## Labs

| Lab | Question |
|---|---|
| A1 | What does Baum–Welch get back from ten years? |
| A2 | Filter, smoother and Viterbi against the true path |
| A3 | The book as the probability of stress runs from 0 to 1 |
| A4 | The landscape Baum–Welch climbs: two summits, a pass, and a start that stops on it |
| A5 | What the memory is worth: the filter against a memoryless mixture and a volatility threshold |
| B1 | Twenty worlds, ten years out of sample: static, filter, smoother, oracle |
| B2 | How fast a regime belief decays, and what it means for a multi-period plan |
| B3 | Costs and the plan: a cost term in the optimiser, and three weeks planned with the regime forecast |
| C1 | Error bars on a regime: the state and the regime's mean, drawn |
| C2 | The filter one bar at a time, for a tickerplant subscriber |
