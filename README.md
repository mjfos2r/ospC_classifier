# OspC Caller

A bioinformatics tool for determining ospC allele type in  B. burgdorferi genome assemblies.

## Installation

```bash
git clone https://github.com/mjfos2r/ospc_caller.git
uv venv && source activate .venv/bin/activate
uv pip install ospc_caller
```

## Usage

```bash
# always work under this venv
source activate .venv/bin/activate
```

```bash
# first usage to make sure bash is groovy
ospc_caller --version
# to use from then on:
ospc_caller --input <input_file> --output <output_dir> --threads <threads>
```
