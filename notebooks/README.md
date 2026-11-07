# Does your PINN have a twin?

Open [pinn_twin.ipynb](pinn_twin.ipynb) in Colab and run all cells on CPU.
The saved outputs include an actual PyTorch training run, exact replay, and the
coefficient/solution comparison plot. Installations need internet access.

The notebook uses the public `twindex[search]` API, Torch and Matplotlib. Torch
is not a Twindex dependency. The recorded local run took 2.4 seconds excluding
installation (Python 3.11, Torch 2.14.1); Colab timing will vary.

[pair.json](pinn_twin_evidence/pair.json) and
[truth.json](pinn_twin_evidence/truth.json) contain the saved exact evidence.
Replay independently from the repository root:

```sh
twindex check notebooks/pinn_twin_evidence/pair.json --depth 4
twindex check notebooks/pinn_twin_evidence/truth.json --depth 4
```

The pair proves a theta_0 gap of 1000 at five sensors with epsilon=1/1000.
It gives a worst-case error lower bound of 500 for every point estimator of
that coordinate, including the trained PINN. This does not establish an error
of 500 at the generating parameter, or a probabilistic guarantee.

To refresh the saved notebook outputs from the repository root:

```sh
PYTHONPATH=. python studies/execute_pinn_notebook.py
```

This runs every cell except the Colab dependency installation cell, which is
explicitly marked as skipped in its output. It writes fresh JSON and a PNG
under `pinn_twin_evidence/` in the working directory. The test suite executes
the actual data-generation and proof cells without requiring Torch.
