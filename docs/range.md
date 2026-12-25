# Between which values must a parameter lie?

A fitting program gives one value of a parameter, often with an interval that rests on an
approximation. `twindex range` proves the range from both sides:

* **nothing outside fits**: if the model explains the data within the noise, the parameter lies between
  two numbers;
* **the range is not narrower**: two parameter sets that fit, one near each end.

The other parameters are free in their ranges. Both sides are certificates in rational arithmetic
that anyone can replay.

## Try it on real data

```console
$ pip install "twindex[ode]"
$ twindex template flu
$ twindex range flu/model.json flu/data.csv --eps 40 --target beta --output flu/range
PROVED: if the model explains these data, beta is at least 1.60068 and at most 1.77459.
PROVED: the range cannot be narrower than 1.60086 to 1.77441 (rounded). Both of these fit:
  beta = 1.60086, gamma = 0.418241
  beta = 1.77441, gamma = 0.451771
(54 boxes)
Re-check the proofs anywhere: twindex check flu/range/nothing-outside.json.gz flu/range/both-fit.json.gz
```

The data are the numbers of pupils in bed in the 1978 school influenza outbreak, and 40 pupils is
the assumed largest error on any day. It takes a few minutes. `--digits 6` gives 1.60077213 to 1.77449732, also with 54 boxes:
under conditions that hold in many problems, the number of boxes does not grow with
the digits ([Theorem 20](THEORY.md)).

From Python:

```python
print(model.range(days, {"I": in_bed}, noise=40, parameter="beta", workers=4))
```

A bound can differ from day to day. If you expect errors of up to 10 pupils plus 30% of the count, write

```python
bound = [10 + 0.3 * count for count in in_bed]
print(model.range(days, {"I": in_bed}, noise=bound, parameter="beta", workers=4))
```

or put the bounds in a `noise` column of the CSV file. This gives 1.69457 to 1.82351, with 74 boxes.

## How to read it

* The statement is about the noise bound you give. A bound is the largest possible error of each
  measurement, not a standard deviation, so this range is not a confidence interval.
* It is about the ranges of the other parameters that you set.
* If the fits reach an end of the range you set, the answer says that the data give no limit there.
  Widen the range to find one.
* If nothing fits, that is proved instead. Then `twindex best-fit` shows how far off the model is.
* The set of values that fit may have gaps. The proof is about its two ends.

## Options

| Option | Meaning |
|---|---|
| `--target NAME` | the parameter |
| `--eps` | noise bound, unless the CSV has a `noise` column |
| `--box NAME=LO,HI` | range of a parameter; overrides the `prior` in the model file |
| `--digits N` | how close the two proofs come, relative to the width of the range; 3 by default |
| `--workers N`, `--max-seconds S` | processes and time limit |

The exit code is 0 if the range was proved and 2 if not. The model must be polynomial or rational.
More than three or four parameters usually take too long.
