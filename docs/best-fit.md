# How well can a model fit at best?

An optimiser returns the best fit it *found*. It cannot tell you that nothing better exists.
`twindex best-fit` proves both sides:

* **nothing fits better**: whatever the parameters in the stated ranges, the model misses some
  measurement by more than a limit;
* **this fits that well**: a parameter set keeps every measurement within a second limit, very
  close to the first.

"How well" means the largest miss over all measurements, for the exact solution of the
differential equation. Each side is a certificate in rational arithmetic that anyone can replay.

## Try it on real data

```console
$ pip install "twindex[ode]"
$ twindex template flu
$ twindex best-fit flu/model.json flu/data.csv --output flu/out
PROVED: whatever the parameters in the box, the model misses some measurement by more than 24.835.
PROVED: some parameters keep every measurement within 24.861: beta = 1.68127, gamma = 0.452425 (rounded; exact in the file).
(119 boxes, 69 s)
Re-check the proofs anywhere: twindex check flu/out/no-better-fit.json.gz flu/out/best-fit.json.gz
```

The data are the numbers of pupils in bed on 13 days of the 1978 influenza outbreak in an English
boarding school. The classical SIR model misses one of them by at least 24.835 pupils. That is not
a failure of the optimiser or of the starting point. It is a property of the model with these ranges.

## Which model is better, proved

`flu_bed` adds a stage in which the pupils are confined to bed. Some of its parameters keep every miss within
23.877 pupils, and none of the parameters in its box keep them within 23.852. So it fits better than
the SIR model can, and that is proved. The gain is also proved to be small: about one pupil on the
worst day, for one more parameter. The optimiser alone could suggest this but not exclude that
it had stopped too early on one of the models.

## Uses

* **Is my model wrong, or is my fit bad?** Give the noise bound with `--eps`, or a `noise` column
  in the CSV. If the lower limit is at least one noise bound, no parameters in the box explain the
  data. If the upper limit is at most one, some do.
* **Which of two models can fit better?** `--versus other.json` does the same for a second model and
  says so if the proved limits separate the two. Each model takes its ranges from the `prior` in its file.
* **Did my optimiser find the global best fit?** Compare its largest miss with the proved limit.

## Options

| Option | Meaning |
|---|---|
| `--eps` | noise bound; without it (and without a `noise` column) misses are in the units of the data |
| `--box NAME=LO,HI` | range of a parameter; overrides the `prior` in the model file |
| `--digits N` | digits to prove, 3 by default |
| `--versus MODEL` | a second model for the same data |
| `--workers N`, `--max-seconds S` | processes and time limit |

The exit code is 0 if both limits were proved and 2 if not.

From Python:

```python
from twindex.search_limit import best_fit

if __name__ == "__main__":          # the search starts worker processes
    result = best_fit(problem, digits=4, workers=8)   # an ODEProblem
    print(result.lower, result.upper, result.theta)
```

Limits are multiples of the bounds of the problem.

## How it works

The search fits the model numerically and then divides the box into smaller ones. In each it
builds a polynomial approximation of the solution for all parameters of the box, an error bound,
and a weighted sum of the residuals that proves that the box contains no better fit. None of the search is
trusted. The checker replays every box exactly.

Near the best fit, proofs that refute each box by one measurement need more and more boxes as the limit gets
sharper. Weights that vary over the box avoid this: under a regularity condition, one box
of fixed size around the best fit is enough, however many digits are asked for
([Theorems 17 and 18](THEORY.md)). For the model above, 3 digits took 119 boxes and 5 digits 125.

## Limits

* Two parameters take about a minute on a laptop. The three-parameter `flu_bed` template took 33 minutes
  on a busy one, with five processes: 2,791 boxes and a proof of 0.5 GB (0.1 GB compressed). The number of
  boxes grows quickly with the number of parameters and the width of their ranges.
* The checker refuses files above 64 MB of text unless told otherwise. For a larger proof the
  command to re-check it, with `--max-megabytes`, is printed.
* The right-hand side must be built from `+ - * /` and whole powers, not `exp`, `sin` or `cos`.
* The statement holds for the ranges you give. A wider box may contain a better fit.
* The largest miss is the measure. A least-squares fit is a different question.
