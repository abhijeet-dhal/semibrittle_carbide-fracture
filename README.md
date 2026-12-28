# Ceramic indentation and fracture initiation

**Abhijeet Dhal · Materials science and micromechanics**

How does a measured load–depth curve depart from elastic contact, and which sudden changes warrant a closer look under the microscope?

This repository combines a Python tool for screening load drops with MATLAB reference calculations and axisymmetric MOOSE input files. The example uses synthetic data. A flagged drop alone cannot establish crack initiation.

![Synthetic indentation curve showing two candidate load drops](figures/load_depth.png)

## Run the Python example

From the repository root on macOS or Linux, use Python 3.10 or newer.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run_demo.py
python -m unittest discover -s tests
```

Expected candidate depths are **55 and 83 nm**. The script regenerates [synthetic.csv](examples/synthetic.csv), [analysis.csv](examples/analysis.csv) and the figure above. The synthetic trace contains two imposed force offsets. It illustrates detection only.

## Analyze a loading segment

1. Prepare a CSV in acquisition order with headers `depth_nm,load_mN`. Use contact-corrected, nonnegative depths. Keep a copy of the raw trace.
2. Set the tip radius, elastic constants and threshold in [demo.json](simulations/demo.json). The defaults are illustrative.
3. Try the command below, then substitute your own file path.

```bash
python run_demo.py --input examples/synthetic.csv
```

The command replaces `outputs/analysis.csv` and `outputs/load_depth.png` each time. Save results elsewhere before the next run. Keep private measurements outside the repository.

## Models and checks

| Component | What it does |
| --- | --- |
| [Python](src/) | Computes Hertz loads, force deficits and single-step drops |
| [Methods](docs/methods.md) | Explains assumptions, units and how to interpret detections |
| [MATLAB](matlab/) | Includes four original scripts for stress fields, flaw criteria and loading histories |
| [MOOSE](moose/README.md) | Provides five inputs, mesh generation, checks and Exodus postprocessing |

**Check the modulus before using the field models.** The original MATLAB 2D Hertz field script and corresponding MOOSE setup specify 30,150 GPa. Other examples use 150 GPa. Confirm the intended value before interpreting results.

Eight Python unit tests, MOOSE input checks and a synthetic Exodus export were run during packaging. MATLAB and MOOSE solver runs remain unverified. The models do not simulate crack propagation or fit a plastic constitutive law.
