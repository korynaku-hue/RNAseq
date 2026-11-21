# RNA-seq Analysis Workflow

## Prerequisites
- **Snakemake**
- **Conda**

## Execution

1. **Configure samples and parameters:**
   Edit `config.yaml` and `accessions.txt` if needed.

2. **Run the workflow:**
   - **Dry run:** `snakemake -n`
   - **Single node:** `snakemake --use-conda --cores 8`
   - **With SLURM:** `snakemake --use-conda --executor slurm --jobs 4`

## Output

All results are generated inside the `results/` directory.