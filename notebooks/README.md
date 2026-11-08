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

## ODE discovery loop

Open [ode_discovery.ipynb](ode_discovery.ipynb) in Colab and run all cells.
It installs `twindex[general,report]==0.6.0`, generates explicitly synthetic PK
observations, searches for twins, independently replays the certificate, and
ranks measurements within both proved horizons. It needs no local template
files. The future datum bound is epsilon; scores are heuristic and exact
separation concerns these two fixed twins only. No ODE global upper bound or
uniqueness is claimed. The editable repository templates and newer design
wrapper are documented in `docs/applicability.md`.

The recorded local run found a freshly VALID PK pair with
`L = 162728408397/1000000000000` for k10. The pip installation and Colab image
display were skipped locally; all numerical and proof cells were executed.
Saved JSON is in `ode_discovery_evidence/`; replay independently with
`twindex check notebooks/ode_discovery_evidence/certificate.json`.
