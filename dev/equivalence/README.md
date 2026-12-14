# Equivalence harness (December 2026)

Scripts used to show that the optimised code returns exactly what the original
code (`main` a5d1dc9) returns. Paths are those of the Crick HPC run; replace
`<WORKSPACE>` and adapt the project paths before reuse. Database writes go to
the `test_data` schema only; the password is read from the house password file.

| File | Purpose |
|---|---|
| `capture.R` | wraps all exported functions; logs argument/value hashes per call; hashes files and DB tables |
| `make_seed.py` | builds the test project from the 272B house templates and the RN19010 inputs |
| `run_bulk.R`, `run_bulk.sh`, `preamble.sh` | one run: Part A + B (knitted templates), Part C driver, fixtures, single-cell driver |
| `partC_driver.R`, `fixtures_driver.R`, `sc_driver.R` | package calls of PartC, of all remaining functions, and of the IPF single-cell scripts |
| `prep_ipf.R`, `prep_ipf2.R` | IPF fixture (3,000-cell subsample; bioLOGIC object without `ObjDds`) |
| `static_compare.R` | compares deparsed code of all namespace objects of two installed versions |
| `compare_runs.py`, `compare_files.R` | compare two runs (calls, files, tables; files at content level) |
| `result_*.t*` | results of the final comparison (original run 2 vs new run 3) |

Run (per version, sequentially - runs share one project folder and table prefix):
`sbatch --export=ALL,BST_LIB=<lib with the version>,LABEL=<label>,STAGES=ABCFS run_bulk.sh`,
then `python3 compare_runs.py <old label> <new label>`.
