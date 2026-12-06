# canonDiscrim | 09E editorial checkpoint

Version 0.8.0.9005. Date: 2026-12-05.

## Scope and deliverables

The scientific bibliography, source documentation and English reading materials were consolidated without changing executable statistical code. This is a development checkpoint, not a CRAN-certified release.

### Bibliography

- The active shared BibTeX and RIS bibliography contains 23 distinct records: 20 with a DOI verified against retrieved bibliographic sources and three with verified source URLs but no DOI asserted. Unavailable fields are omitted rather than inferred.
- The ledger records author, title, year where available, venue, source URL, identifier, and relevance. There are 60 vignette–reference associations across 22 vignettes. Pandoc citeproc generated a matching bibliography in each of 22 standalone reading previews.
- Thomas (1992) and Thomas & Zumbo (1996) are primary sources for DRCs. Singh (1981) concerns divergence; Owen & Prieur (2017) and Budescu/Azen provide conceptual foundations for explicit fixed H/E game adaptations, not validation of new CDA estimands.
- The inherited Ringrose and Krzanowski (1991) entry, including the reported DOI `10.1007/BF01890835`, could not be confirmed. It was excluded from the active bibliography; the verified related article by Ringrose (1996), DOI `10.1093/biomet/83.3.575`, is cited instead. This is not asserted to be the same paper. The Witten and Tibshirani (2011) title was paired with the verified DOI `10.1111/j.1467-9868.2011.00783.x`. Earlier candidate ledgers are preserved as historical records.
- Metadata checks do not constitute a systematic literature review or verification of every full text. Software version claims must be rechecked at submission. Existing plain-text historical references are retained in context; the new bibliography links provide the verified source context.

### Manual and examples

- 104 exports, 103 public help topics and 313 documented example cases preserved. The shared `cda_dimensions` / `cda_eigen` help topic remains shared.
- Five previously manual-only topics now have roxygen blocks with exact existing examples and corresponding descriptions, parameters, details and return values: commonality, subspace participation, DRC subsets, suppression and ranking agreement. Existing Rd files remain authoritative for this checkpoint; official regeneration is pending.
- The source-based English reference companion is available in PDF (117 pages, 103 bookmarks) and searchable HTML. The HTML also preserves exact Rd source for each topic. The PDF is a reading aid, not official Rd2pdf output; some long code lines are visually wrapped, so copy code from HTML or original Rd instead.
- Eight English cheatsheets cover fit and interpretation, variable attribution, bootstrap, graphics, fixed agricultural effects, multiple error strata, high-dimensional prediction, and reporting/validation. PDF: 8 pages, 8 bookmarks; HTML: 8 sections. Snippets are source-reviewed, not evaluated.

### Verification

- 325/325 structural heuristics; 134/134 contract checks; 1,733/1,733 example/documentation checks (including five newly reconciled source examples); 858/858 additional editorial checks; five unit tests of the static validator.
- The editorial checker compares active citation keys, rendered reference IDs, case identifiers, PDF page bounds and bookmarks, and preservation of executable R source, existing Rd files, NAMESPACE and tests against 09D. PDF pages were checked for text bounds and sampled visually (all eight cheatsheets and eight selected reference pages). These are static checks, not R runtime checks.
- All 40 phase 09C infographics and the nine independent reference illustrations remain in the source tree. All 22 vignettes are regenerated as standalone HTML previews with citeproc and explicit notices that R was not executed.

## Release gates

R and Rscript were not available. Run the local instructions to parse Rd and R, regenerate roxygen documentation in a disposable copy, execute documented examples, build the official manual, render actual vignettes, inspect graphic outputs, run testthat and R CMD check. Do not overwrite source documents until regeneration differences have been reviewed. Roxygen configuration version is inherited, not updated by actual roxygen execution.

The real authorship and maintainer contact are still not established: DESCRIPTION contains `maintainer@example.org`. Do not invent identities or author order; a publication-ready CITATION entry and manuscript author list are deferred until confirmed. The prior scientific restrictions remain: pointwise bootstrap subcoverage, nonseparable mixed-model inference and convergence, advanced joint sparse methods, incomplete responses, spatial/temporal prediction validation, and Shiny browser validation. No statistical certification or journal acceptance is implied.
