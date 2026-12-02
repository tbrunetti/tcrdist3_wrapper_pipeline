# tcrdist3_wrapper_pipeline
tcrdist3 in an easier-to-use pipeline

## Table of Contents  
- [Installation](#installation)  
- [Usage](#usage)  

## Installation
It is strongly encouraged to create a uv virtual environment to manage the version-controlled python dependencies to ensure all functions and code work appropriately. The `uv.lock` and `pyproject.toml` are included in this repository so the environment can be recreate on your local machine.  If you do not have `uv` installed on your local machine, please visit the [Astral uv Github repo](https://github.com/astral-sh/uv) for instructions on how to install and use `uv` as well as tutorials on best practices.  

> **Prerequisites:** Python 3.14+ and [uv](https://docs.astral.sh/uv/).

1.  **Clone the repo**
    ```bash
    git clone https://github.com/tbrunetti/tcrdist3_wrapper_pipeline.git
    cd tcrdist3_wrapper_pipeline
    ```
2.  **Install dependencies**
    ```bash
    uv sync
    ```
3.  **Activate enviroment**  
    For macOS / Linux  
    ```bash
    source .venv/bin/activate
    ```

    For Windows PowerShell  
    ```powershell
    .venv\Scripts\Activate.ps1
    ```
4.  **Test script**  
    Once active you will see the env name on your terminal change to:  
    ```
    (tcrdist3_env) $
    ```
    Now you can test to see if the wrapper script is working by running the following and seeing if the help section prints to the screen:
    ```bash
    python tcrdist3_wrapper.py --help    
    ```
    
## Usage

This tool has two commands:

| Command | Use it to | Main inputs |
|---|---|---|
| `analyze` | Calculate TCR distances and generate analysis results | Input clonotype CSV/TSV and a TCRdist database |
| `summarize` | Generate motif visuals and summary statistics for selected results | An analysis results CSV and the saved `.dill` file |

### 1. Analyze your data

**You’ll need:** your input CSV or TSV, a TCRdist database file, and the organism.

```bash
python tcrdist3_wrapper.py analyze \
  --inputCSV path/to/input.csv \
  --chain beta \
  --db_file path/to/database.tsv \
  --organism human \
  --save_file results/run1 \
  --hierarchical
```

This writes analysis output files using `results/run1` as the filename prefix, including a saved `.dill` object. Replace the example paths and choose the analysis mode you want.

### 2. Create motif summaries

Run this after `analyze`. Choose the results CSV you want to summarize, the matching saved `.dill` file, and the cluster IDs to inspect.

```bash
python tcrdist3_wrapper.py summarize \
  --inputCSV path/to/analysis_results.csv \
  --chain beta \
  --tcrdist_obj results/run1.dill \
  --cluster_ids 0 1 2 \
  --type hierarchical
```

Use `--type hierarchical` for hierarchical-clustering results or `--type diff_neighbors` for fixed-radius differential-neighbor results. The command creates motif HTML files and clonotype summary data for the selected IDs.

