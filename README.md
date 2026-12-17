# What Later Adopters Add to Matrix Completion

**Shizhe Zhang** · [shizhe_zhang@berkeley.edu](mailto:shizhe_zhang@berkeley.edu) · UC Berkeley STAT 256

[Read the paper](What_Later_Adopters_Add_to_Matrix_Completion.pdf) · [Manuscript source](report.md)

When a policy rolls out in stages, what do later adopters tell us about the outcomes early adopters would have experienced without treatment? This project studies identification and precision for a cohort mean and compares predictions on a U.S. residential electricity panel.

Run **./build.sh** from the project root with Pandoc, XeLaTeX and the included vector figures to regenerate the PDF.

- **figures/** contains the four PDFs used by the manuscript.
- **replication/** contains the original Python code, calibration files and prediction tables, plus the table check.

## Verify the results

Run the following from this directory with Python 3.

    python3 replication/verify_table.py

This checks the saved predictions against the table. To regenerate the figures with NumPy and Matplotlib, run

    python3 replication/figures.py replication figures

The underlying [EIA workbook](https://www.eia.gov/electricity/data/state/xls/861m/HS861M%202010-.xlsx) is distributed separately. The analysis used SHA-256
**ac60d38ab6d0ab28093b123e11a696f3f62ecb8d68d3adcba000f797ef6a3ed6**.
Historical figures can change between releases. With the matching workbook named workbook.xlsx, NumPy and SciPy, use fresh output directories.

    OPENBLAS_NUM_THREADS=1 python3 replication/run_eia_independent_validation.py workbook.xlsx fresh_full
    OPENBLAS_NUM_THREADS=1 python3 replication/check_eia_paired_li.py workbook.xlsx fresh_full fresh_ablation
