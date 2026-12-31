# dev

* Refreshed internal datasets and updated their generation scripts in `data-raw`.
* Optionally use **pedplot** in `plotDVI()` if installed.
* `writeFamDVI()` gains argument `trimUntypedLeaves`, since such individuals may cause Familias to crash.


# dvir 3.6.0

## New features

* Revamped AM and PM summary tables, with revised conclusions and more informative comments.
* Improved handling of symmetries in `dviSolve()`, including groups of two or three missing persons.
* Improved reporting of competing matches and inconclusive results.
* New conclusion `No candidates` distinguishes the absence of eligible pairings from genetic exclusion.
* New argument `sort` in `dviSolve()` and `formatSummary()` for natural sorting of family and individual IDs.
* New argument `complex` in `writeFamDVI()`, allowing export of families with multiple missing persons. (Only the first missing in each family will be marked as missing in the Familias output).

## Other

* Fixed false exclusions in `directMatch()` caused by reversed allele order, e.g. `2/1`.
* `dviJoint()` could give wrong likelihoods if `pairings` was ordered differently from `dvi$pm`.


# dvir 3.5.1

## New features

* `dviData` objects now contain a slot for manually supplied identifications. These are included in the output of `dviSolve()`. 
* `setPairing()` gains argument `prune`, controlling if (i) completed families and (ii) PM samples with no remaining pairings should be removed from the dataset.
* `dviSolve()` has a new logical argument `joint` indicating if joint analysis should be performed.
* `dviSolve()` also gains the argument `strict`, controlling the definition of undisputedness.
* `dviJoint()` and `dviSolve()` have a new argument `computeLR0`, adding reference-free likelihoods and LRs to the joint tables.
* Expanded and improved `mergePM()` and `directMatch()`, including support for allelic dropout, dropin and typing error.
* `familias2dvir()` now performs automatic repair of disconnected reference families, and no longer refuses to load files without PM samples.
* Updated `relabelDVI()` with a revised set of keywords for `missingFormat`.
* New function `buildAM()` for constructing AM pedigrees from relationship tags.
* New function `setVictims()` for replacing the PM part of a DVI dataset.
* New function `isComplexDVI()` for checking if any family has more than one missing person.
* New function `writeFamDVI()` for exporting DVI datasets to Familias.
* New dataset `heli` based on the helicopter case in Chapter 4.9.2 of the Mass Identifications book.

## Other

* Allow unknown sex in DVI pairings.
* Faster `findUndisputed()` by reusing unchanged LRs.
* More efficient exclusion analysis by early identifying un-excludable missing persons.
* Updated the print method for `dviData` objects.
* Fixed a bug causing wrong pairwise LRs in some GLR calculations.
* Updated dependencies to **pedtools** 2.12.0, **pedprobr** 1.2.0 and **pedFamilias** 0.3.0.


# dvir 3.4.2

## New features

* New function `dviGridSize()` calculates the number of combinations for joint analysis.
* `dviSolve()` has a new argument `maxAssign`, used to skip joint analysis if too many combinations.
* `dviSolve()` output now includes detailed timings for each step of the analysis.
* The old parallelisation based on `parallel`/`pbapply` has been removed. A `mirai`-based replacement is planned for a future version. To avoid breaking existing code, the `numCores` argument remains in several functions, but is ignored with a warning. 
* README er partly rewritten, including worked examples of `dviJoint()` and the `dviSolve()` workflow.

## Other

* Updated dependencies for recent pedsuite releases, most notably `pedtools >= 2.11.0`.
* Minor optimisations of several functions, including `dviJoint()`, `pairwiseLR()`.
* Fixed bugs in `setPairing()` and handling of missing pairings.
* Improved robustness of `plotDVI()`.
* Brushed up the legacy function `dviCompare()`.
* Added a `testthat` test suite.


# dvir 3.4.1

## New features
* Include joint tables in `dviSolve()` output.
* Include LR column in joint table.

## Bug fixes
* Fixed a bug sometimes causing wrong pairwise LRs in the joint report.
* Preserve order when swapping orientation.
* Recode the pedigrees in datasets `grave` and `icmp` with better internal order.


# dvir 3.4.0

## New features
* New function `addVictims()` for adding new victim samples to a DVI dataset.
* New function `getDatabase()` for extracting the marker database attached to a DVI dataset.
* Further refinements of the `dviSolve()` workflow.
* The documentation of `dviSolve()` now includes a detailed outline of the workflow.

## Other
* Harmonise markers in `consolidateDVI()`.
* Improve the algorithm for finding nonidentifiable individuals.
* Improve `print.dviData()`.
* Document `plotDVI()` option `ncolAM`.
* `jointDVI()` now shows a legacy message.
* Added column `LR0` in output of `jointDVI()` (work in progress).
* `dviSolve()` gains argument `detailedOutput` (mainly for internal use).
* `findUndisputed()` gains argument `keepLRmatrs` (mainly for internal use).
* Update and rename several example datasets from the KETP book.

## Bug fixes
* More graceful handling of `dviData` objects with empty components.
* Handle duplicated reference individuals in `familias2dvir()`.
* Skip families with no missing persons.
* Handle victims with no remaining pairings.
* `findUndisputed()` no longer skips the first iteration.
* Fix a printing error for `dviData` objects with zero AM or PM individuals.

# dvir 3.3.0

## New features
* Major rewrite of `dviSolve()`, which now uses the *generalised likelihood ratio* (GLR) for identifications in families with more than one missing person.
*	New functions `dviJoint()`, `swapOrientation()` and `formatSummary()`, all used in `dviSolve()`. 
*	`plotDVI()` now allows multiple AM rows, and has a new (experimental) argument `style` for choosing colouring style.
*	`dviSim()` may now do multiple simulations, and gains an argument `conditional`. If TRUE, references are kept unchanged, while the missing persons are simulated conditional on these.
* Added dataset `fire`.

## Other
*	Switch to `pedFamilias::readFam()`.
*	Add dependency `pbapply`. Use `pblapply()` in `dviJoint()`.
*	`directMatch()` is much faster than before, when called from `mergePM()`.


# dvir 3.2.1

## New features
*	Add file `dvi-example.fam` as a system file. Hence avoid internet download during example (gave CRAN error).
*	New function `dviSolve()` implementing a complete pipeline for solving a DVI case.
*	New function `amDrivenDVI()` implementing AM-driven analysis.
* New functions `setPairing()` and `excludePairing()` for manually fixing or disallowing certain pairings.
* In `findUndisputed()` replace argument `relax` with its negation `strict`, and reverse the default to be `strict = FALSE`.
*	Harmonise the output summaries of the main functions.
*	New function `dviSim()` for simulating marker data onto a DVI dataset.
*	New function `findNonidentifiable()`.
*	Export (experimental) `checkDVI()`.
*	`mergePM()` gains argument `verbose`.

## Other
*	Enforce family names in `consolidateDVI()`.
* Reorganise and synchronise code in `findExcluded()` and `exclusionMatrix()`.
*	Use `cat()` instead of `message()` throughout.
*	Remove deprecated `summariseDVI()` (replaced by `print.dviData()`).

## Bug fixes
*	`findUndisputed()` miscounted steps if `verbose = F`.
*	`jointDVI()` sometimes dropped victims after `findUndisputed()`.


# dvir 3.1.0

* The __dvir__ package is now maintained by Magnus D Vigeland.
* In `print.dviData()`, add info on sex of victims/missing.
* Add `report` to output of `findExcluded()`.
* New function `plotUndisputed()`.

# dvir 3.0.1

* Fix bad URL reported by CRAN.


# dvir 3.0.0

Version 3.0.0 constitutes a major rewrite of **dvir**, with many new features reflecting a broader scope of the package. Furthermore, the syntax has been greatly simplified, due to the new `dviData` container class for DVI datasets. 

It should be noted that these syntax changes are not backwards compatible.


### Breaking changes

* Most functions of **dvir** now expects a `dviData` object as input.

* All datasets have been regenerated as `dviData` objects. 

* Datasets from the book Mass Identifications (Kling, Egeland, Tillmar, Prieto) have been renamed with prefix KETP.

* `summariseDVI()` is deprecated in favour of the new `print()` method for `dviData` objects.

* As of version 3.0.0, **dvir** requires R >= 4.1.0 and recent versions of **pedtools**, **forrel** and **pedprobr**.


### New features

* New S3 class `dviData`, and constructor with syntax `dviData(pm, am, missing)`.

* New function `plotDVI()` for visualising DVI datasets.

* New function `relabelDVI()` greatly simplifying relabelling tasks.

* New function `findExcluded()` for identifying victim samples not matching any of the missing persons - and vice versa.

* New functions `directMatch()` and `mergePM()` for analysing and merging victim samples coming from the same individual.

* New function `plotSolution()` helps visualising the output of `jointDVI()`.

* New function `getFamily()` for extracting the family name (or index) of missing persons.

* New internal function `consolidateDVI()` ensures well-formed datasets. This is called in the beginning of all major functions.

* New function `compactJointRes()` simplifies the output of `jointRes()`.

* New function `familias2dvir()` for parsing `.fam` files written by the DVI module of Familias.

* `sequentialDVI()` has more informative output, in sync with `findUndisputed()`. While these functions do almost the same thing, the latter is generally preferred in practice.

* `jointDVI()` gains arguments `nkeep` and `maxAssign`. The latter triggers a gracefully exit if the number of assignments is too large.

* `jointDVI()` now has a progress bar (but only when `numCores = 1`).


### Other

* Revamped docs and examples.
* Several functions are more efficient due to better code organisation.


# dvir 2.2.0

* This is intended to be the last version in the 2.x series. Version 3 will include some breaking changes in syntax.


# dvir 2.1.0

* Various improvements of README and documentation.


# dvir 2.0.0

* Initial CRAN release.
