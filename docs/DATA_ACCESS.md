# Getting the data

> **Deadline.** AACR states that GENIE data will leave Synapse.org on **2026-12-31**, with details of
> the new location on 2027-01-01 (<https://aacrprojectgenie.org/data/>).

1. Create a Synapse account and submit the data access request:
   <https://genie.synapse.org/Access>. Read and accept the terms yourself.
   Request **NSCLC and CRC** at the same time: they are needed for the positive control
   ([REPLICATION.md](REPLICATION.md)).
2. Download **Prostate v1.0-public**, Synapse ID `syn73719283`, on your personal, encrypted computer.
   The official R package [`genieBPC`](https://genie-bpc.github.io/genieBPC/) can also do it; run
   `synapse_version()` to see the exact version label.
3. Put the files in one folder **outside** this repository. Subfolders are fine.
4. Point the scripts to it and run:

   ```bash
   export GENIE_DATA_DIR="/path/to/GENIE_BPC_Prostate_v1.0"
   Rscript scripts/01_check_data.R
   Rscript scripts/02_feasibility.R
   ```

## Files the study reads

| File | Content |
| :-- | :-- |
| `patient_level_dataset.csv` | One row per patient |
| `cancer_level_dataset_index.csv` | One row per index cancer |
| `regimen_cancer_level_dataset.csv` | One row per drug regimen |
| `cancer_panel_test_level_dataset.csv` | One row per sequencing test |
| `tm_level_dataset.csv` | Tumor markers |
| `data_mutations_extended.txt`, `data_CNA.txt` | Genomic calls |
| `genomic_information.txt` | Regions covered by each panel |

The columns are listed in `R/config.R`. They were transcribed from the public data guides, not from the
data. If a name differs, `01_check_data.R` shows the closest match: check the guide, then edit `SCHEMA`.
`genomic_information.txt` is documented for the main GENIE release (19.0-public). If the prostate
folder lacks it, download it from there.

## Rules

- Do not redistribute the data or try to identify anyone.
- Do not commit patient-level files. `.gitignore` blocks the usual locations, but check every commit.
- Do not paste patient rows into AI assistants. `results/real/shareable/` is designed for sharing;
  `results/real/private/` is not.
