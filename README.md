# B6 ORCA 6.1 Pipeline

This repository contains a simple pipeline for performing multi‑start
geometry optimisation and vibrational frequency analysis of the boron
cluster B₆ using the ORCA 6.1 program. The workflow is inspired by
the B₁₂ campaign and is suitable for moderately sized VPS machines
(8 cores / 24 GB RAM). It automates the generation of starting
structures, xTB screening, r2SCAN‑3c optimisation, numerical
frequencies and result ranking.

## Workflow

1. **Generate starting geometries** (`make-starts`)

   Generates a set of .xyz files in `starts/` for different motifs and
   B–B distances. Motifs include a regular hexagon, a zigzag chain and
   several random configurations at each distance (1.4–1.8 Å). You
   can tune the distances and the number of random structures by
   editing constants at the top of `pipeline.py`.

2. **Create xTB inputs** (`make-xtb-inputs`)

   Reads all `.xyz` files and writes ORCA input files in
   `jobs/01_xtb/mult_1/` and `mult_3/` for singlet and triplet
   multiplicities. Adjust the number of cores and memory per core in
   `settings.json`.

3. **Run xTB screening**

   Use `run_jobs.sh` to launch all xTB tasks. For example, to run up to
   8 jobs in parallel and log the output:

   ```sh
   ./run_jobs.sh jobs/01_xtb 8 xtb_master.log
   ```

4. **Rank xTB results** (`rank-xtb`)

   Parses all xTB `.out` files and selects the top few unique
   structures (lowest energies) to carry forward. The ranking is
   written to `results/xtb_ranked_all.csv`, and the selected
   candidates are listed in `results/xtb_top_for_dft.csv`.

5. **Create r2SCAN‑3c inputs** (`make-dft-inputs`)

   Builds DFT input files in `jobs/02_r2scan/` for each candidate. The
   geometry is taken from the original `.xyz` file; the r2SCAN
   optimisation will re‑optimise it from scratch.

6. **Run DFT optimisations**

   Run the DFT tasks one at a time (recommended) using all available
   cores per job:

   ```sh
   ./run_jobs.sh jobs/02_r2scan 1 dft_master.log
   ```

7. **Create NumFreq inputs** (`make-numfreq-inputs`)

   Once the DFT jobs finish, generates input files for numerical
   frequency calculations in `jobs/03_numfreq/` for each successful
   optimisation.

8. **Run NumFreq**

   ```sh
   ./run_jobs.sh jobs/03_numfreq 1 freq_master.log
   ```

9. **Final report** (`final-report`)

   Compiles energies and vibrational data into
   `results/final_numfreq_report.csv`, filters out any structures with
   imaginary frequencies and writes the remaining ones to
   `results/final_good_no_imag.csv`. A short textual summary is
   provided in `results/final_summary.txt`.

## Quickstart

1. Edit `settings.json` and set the `orca_path` to your ORCA 6.1
   binary. Adjust `xtb_nprocs`, `dft_nprocs` and `maxcore_mb` to match
   your VPS capabilities.
2. In a terminal, run the following commands:

   ```sh
   cd orca_b6_vps_pack
   python3 pipeline.py make-starts
   python3 pipeline.py make-xtb-inputs
   ./run_jobs.sh jobs/01_xtb 8 xtb_master.log
   python3 pipeline.py rank-xtb
   python3 pipeline.py make-dft-inputs
   ./run_jobs.sh jobs/02_r2scan 1 dft_master.log
   python3 pipeline.py make-numfreq-inputs
   ./run_jobs.sh jobs/03_numfreq 1 freq_master.log
   python3 pipeline.py final-report
   ```

The final results will be in the `results/` folder. For an
interactive session, consider using `tmux` to detach from long‑running
jobs.

## Notes

* This pipeline does **not** guarantee the global minimum on the
  potential energy surface of B₆; it samples a limited set of
  starting geometries. You can expand the search by increasing the
  number of random structures or adding new motifs.
* The frequency analysis uses a simple parser that counts negative
  modes whose magnitude exceeds a small threshold (20 cm⁻¹). You can
  adjust this threshold in `pipeline.py`.
* For reproducibility, random structures are generated with seeds
  derived from the distance value. Changing distances or the number
  of random structures will alter the set of seeds.
