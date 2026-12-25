# From Python

Write the equations as text, give the data as lists or arrays, and ask a question.
This is a real outbreak: pupils in bed at an English boarding school in 1978.

```python
import twindex as tw

days = range(1, 14)
in_bed = [8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4]

model = tw.Model("""
    S' = -beta*S*I/763
    I' =  beta*S*I/763 - gamma*I
    """, start={"S": 760, "I": 3}, ranges={"beta": (1, 4), "gamma": (0.1, 1)})
```

**Can these data pin down a parameter?**

```python
print(model.twins(days, {"I": in_bed}, noise=40, parameter="beta"))
```

```text
PROVED: these data cannot pin down beta. Both of these fit every measurement within the noise:
  beta = 1.60085, gamma = 0.418238
  beta = 1.7744, gamma = 0.45177
So any estimate of beta can be off by 0.08678 or more in the worst case (rounded).
```

**Between which values must a parameter lie?**

```python
print(model.range(days, {"I": in_bed}, noise=40, parameter="beta"))
```

```text
PROVED: if the model explains these data, beta is at least 1.60068 and at most 1.77459.
PROVED: the range cannot be narrower than 1.60086 to 1.77441 (rounded). Both of these fit:
  beta = 1.60086, gamma = 0.418241
  beta = 1.77441, gamma = 0.451771
```

[More on ranges](range.md)

**How well can the model fit at best?**

```python
print(model.best_fit(days, {"I": in_bed}))
```

```text
PROVED: no parameters in the ranges keep every miss within 24.835.
PROVED: some keep every miss within 24.861: beta = 1.68127, gamma = 0.452425 (rounded).
```

This one takes a few minutes. `workers=4` uses four processes; in a script, put that call under
`if __name__ == "__main__":`. With the default of one worker neither scripts nor notebooks need it.

Things to know:

* The proofs hold inside the `ranges` you give, and for the noise bound you give.
* `noise` is a bound on every error, not a standard deviation.
* Decimals are read as written: `0.1` means exactly one tenth.
* When a search finds nothing, the answer says so. That is not a proof that nothing exists.
* `Model.load("model.json")` reads the files that `twindex template` writes.

## Reference

::: twindex.simple
