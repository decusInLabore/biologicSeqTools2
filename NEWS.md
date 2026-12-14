# biologicSeqTools2 0.1.0 (branch optim_2026_12)

Function names, arguments, defaults and results are unchanged, with one
deliberate exception (security, see below). Every change was checked with an
equivalence harness that runs the house bulk workflow (Part A/B/C templates,
RN19010 data), the single-cell PartC calls (IPF 578) and direct calls of all
other functions with the original and the new code and compares every return
value, written file and database table (`dev/REVIEW_2026-12.md`).

## Speed (identical results)

* The rlog / variance-stabilising transformation of `obj@ObjDds` is computed
  once per object and reused by `addCoVar()`, `doPCA()`, `doLinearFittings()`
  and `createSampleDendrogram()` (it was recomputed by each).
* `DGEanalysis()` and `LRTanalysis()` run the independent DESeq2 fit of each
  comparison in parallel forked processes when several cores are available
  (`options(biologicSeqTools2.cores = n)` or a Slurm allocation); results are
  merged in the original order. Serial by default outside Slurm and on Windows.
* `datatable.to.website.ptm()`: the `"lg2"` and `"lg2.row.avg"` heatmap
  preprocessing no longer loops over data-frame rows.
* `upload.datatable.to.database()`: chunks are taken by index instead of
  copying the remaining table after every chunk.
* `doPCA()`: one `summary()` per loading regression (was four) and no
  `rbind()` growth inside the loop.

## Fixes of code paths that could only fail

* `createSettingsFile()`, `createSettingsJSON()`, `createSeuratSettingsFile()`:
  fall back to `count.sample.colors` (and `prim.data.db`) when no variable
  `sample.colors` (`primDataDB`) exists, instead of stopping.
* `add2labCatSelectionDBtable()`: falls back to `reference.gene.vector` when no
  variable `relevant.genes` exists.
* `createRMDscript()`: falls back to `obj` when no object `Obio` exists.
* `assignDbUsersAndPrivileges()`: misspelt argument (`post`) in the
  `CREATE USER` call.
* `uploadDbTableInfile()`: `port` was not passed to the `DROP TABLE` call.
* `create.website.parameters()`: default of `cat.seletion.table.vec` had a
  trailing comma.
* `createSRAdownloadScript()`: an open `sink()` is closed when the function
  fails.
* `upload.datatable.to.database()`, `add.category.to.lab.reference.table.hs()`:
  a failing upload is retried up to 10 times with back-off, then stops (it was
  retried forever). `upload.datatable.to.database()` no longer fails after the
  upload when the first column class matches no column.
* `import.db.table.from.db()`: stops after 10 attempts for tables with duplicate
  rows (it looped forever) and restores `options(warn)` on exit.

In all these cases a call that succeeded before gives the same result now.

## Security

* `create.gmt.file.from.ref.data.table()`: the hardcoded database password
  default was removed; `pwd` must now be supplied. **This is the only interface
  change.**
* A commented-out block with database credentials was removed from
  `create.website.parameters()`, and the tracked `.Rhistory` file (which also
  contained a password) was removed from the repository. All exposed passwords
  remain in the git history and should be rotated.

## Documentation and structure

* `R/SBwebtools.pckg.r` (14,500 lines) split into ten topic files; code
  reformatted with styler.
* Full roxygen2 documentation for all 78 functions, generics and the
  `bioLOGIC` class (arguments, return values, side effects, global variables
  read, examples); package help page `?biologicSeqTools2`.
* New vignette, README, testthat suite, DESCRIPTION (title, description,
  MIT licence, Suggests).
