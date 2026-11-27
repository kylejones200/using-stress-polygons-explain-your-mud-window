# Using Stress Polygons to Explain Your Mud Window

Public companion for the Medium article:

https://medium.com/@kyle-t-jones/using-stress-polygons-explain-your-mud-window-a-python-workflow-for-drilling-da7da7bf4987

The article pointed readers at `github.com/kylejones200/geosuite`, which is a private/archived package source. This repo is the **public, runnable example** with a clearly labeled sample CSV.

## Sample CSV

[`data/well_logs.csv`](data/well_logs.csv) — required columns `DEPTH` (m) and `RHOB` (g/cc).

See [`data/README.md`](data/README.md) for the schema and raw download URL.

## Quick start

```bash
pip install -e ".[dev]"
python -m stress_mud_window.analyzer
```

Or:

```bash
mud-window --csv data/well_logs.csv --output-dir outputs
```

Outputs:

- `outputs/stability_results.csv`
- `outputs/stability_analysis.png`

## What it computes

1. Vertical stress from density integration  
2. Pore pressure from a porosity Eaton trend  
3. Horizontal stress estimates for a chosen faulting regime  
4. Collapse / fracture mud weights from a Kirsch vertical-well model  

Related library code lives in the `geosuite` package on PyPI (`pip install geosuite`), but you do **not** need a private GitHub clone to run this tutorial.
