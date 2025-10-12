# Late DCGF - Analysis Pipeline

This repository contains the reproducible pipeline used in **“Untargeted plasma proteomic signatures and late graft failure in kidney transplant recipients.”**


<p align="left">
  <img src="docs/pipeline.png" alt="High-level pipeline overview" width="800">
  <br>
  <em><a href="https://NaserShehab.github.io/kidney-transplant-pipeline-release/">Interactive version</a></em>
</p>


## Reproduce
1. **Install renv** and restore packages:
   ```r
   install.packages("renv")
   renv::restore()
   ```

2. **Place input data** under `data/` (see `data/README.md` for expected filenames).
3. **Run the pipeline**:

   ```r
   library(targets)
   tar_make()              # run everything
   ```

## Structure

* `R/` – functions used by the pipeline
* `_targets.R` – pipeline definition
* `renv.lock`, `renv/`, `.Rprofile` – reproducible package environment
* `data/` – *not versioned*; add raw files here (see README inside)
* `results/` – pipeline outputs (ignored by git, is created automatically)

## Notes

* We use `targets` for orchestration and `crew` for parallelism.
* Harrell’s C-index and CRPS are evaluated on 100 stratified splits; model comparisons use patient-level within-split sign-flip permutation tests.
* See the manuscript’s Supplementary Methods for full statistical detail.
