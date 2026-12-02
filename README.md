# tcrdist3_wrapper_pipeline

tcrdist3 in an easier-to-use pipeline.

## Set up the environment

From the repository directory, sync the project dependencies with `uv`:

```bash
uv sync
```

This creates (or updates) the project environment in `.venv`. Activate it before running the pipeline.

**macOS / Linux**

```bash
source .venv/bin/activate
```

**Windows PowerShell**

```powershell
.venv\Scripts\Activate.ps1
```

When the environment is active, your shell prompt usually shows `(.venv)`. You can then check the available commands and options with:

```bash
python tcrdist3_wrapper.py --help
```
