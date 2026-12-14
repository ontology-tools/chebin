# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic
Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- `create_all_files` and `create_all_files_with_backup` now map all of LOTUS
  when there is no mapping cache yet (about 2-3 hours, once), so the "any
  organism" backgrounds are available after a plain run. Before, this needed
  `lotus_mapping=True` (`--lotus-mapping`). Opt out with `lotus_mapping=False`
  (`--no-lotus-mapping`).

## [1.2.0] - 2026-12-04

### Added

- A warning when one study-set input dominates: an input linked to more than one
  leaf that makes up 20% or more of the study-set leaves (glucose, 17 leaves, in
  a small study set). Shown above the graph, with a Details link to the
  Processing Summary, where the input is marked; also printed, written to the
  CSV and given as `dominant` in `study_set_inputs`. Not when counting
  metabolites.

- The results report how many leaves each study-set input was linked to:
  `study_set_inputs` in the results (with `leaves`, `n_leaves` and `share`, the
  input's part of all study-set leaves), the first lines of the CSV ("# Study
  set: 14 inputs linked to 32 leaves" and the inputs linked to several leaves),
  and "Study set" in the website's Processing Summary, per entry as typed.

- elim scoring (Alexa et al. 2006, the `elim` algorithm of topGO), chosen with
  `scoring="elim"` on the unweighted `run_*` functions and as "Scoring" on the
  website. Classes are scored from the most specific up; a class with p <= 0.01
  has its leaves (or metabolites, when counting metabolites) removed from all
  its ancestors, from their counts and from the totals. Structures and roles are
  scored separately. elim p-values are not corrected for multiple testing, and
  the significance threshold defaults to 0.01 (`p_value_threshold` now defaults
  to `None`: 0.05 for classic, 0.01 for elim). Results carry `scoring`; with
  elim each class also has `p_value_classic`, `n_ss_eliminated` and
  `n_bg_eliminated`, which are added to the CSV. Not available for weighted
  study sets.

- Every `run_*` function now also returns `all_tested_results`, with every
  tested class including those hidden by pruning (each with `shown_in_graph`),
  and `correction`, with the correction method and the number of tests per
  hierarchy.

- The CSV export (website download and `csv_output_path`) contains every tested
  class with the columns `name`, `chebi_id`, `hierarchy`, `p_value`,
  `p_value_corrected` and `shown_in_graph`, and starts with `#` lines giving the
  correction method and the number of tests per hierarchy, so it records exactly
  what was corrected for. The name column now holds the name only, since the ID
  has its own column; read the file with `pandas.read_csv(path, comment="#")`.

- Results are sorted: structure classes first, then roles, each with the lowest
  p-value first. This applies to the results table (which now also has a
  Hierarchy column), both CSV exports and the `enrichment_results` and
  `all_tested_results` dicts.

- Every analysis reports how many inputs were submitted, linked and not linked
  (`input_summary`), and why each unlinked input was left out
  (`unlinked_inputs`): a role ID, an ID not found in ChEBI, an old ID ChEBI has
  replaced (naming the current ID), an ID with no chemical structures under it,
  or an input outside a restricted background with expansion switched off. The
  results page shows the count for every run ("20 entries submitted: 18 linked
  to ChEBI and analysed, 2 not analysed") and how many structures were linked
  only through the parent classes Chebifier predicted for them, and lists these
  inputs with their reasons. Structures without a ChEBI entry are now also named
  in the "Not everything you submitted was analysed" box, not only at the bottom
  of the page.

- `create_all_files` writes `chebi_replaced_by_map.json`, mapping old ChEBI IDs
  to their replacements. Data folders without it still work; old IDs are then
  reported as not found.

- The results page states the correction method and how many structure and role
  classes it was applied over.

- The plain enrichment strategy functions take `correction_method`
  (`"benjamini_hochberg"`, the default, `"bonferroni"` or `"none"`).

### Changed

- A ChEBI class in the study set with more than 50 leaves is left out, and
  listed under "ChEBI IDs not analysed" with its number of leaves and a
  suggestion to use a more specific class (`reason` `too_general`, with
  `n_leaves`). Each leaf counts as one observation in the Fisher test, so one
  broad class could dominate the study set (phosphate, CHEBI:26020, adds over
  8,000 leaves). The predicted parents of a study-set structure now have the
  same limit of 50 (was 150). The backgrounds keep 150. Not applied when
  counting metabolites.

- Simpler website workflow. The submit page is the only input page: the pruning
  and correction options are under a collapsed "Advanced options" section, with
  the looping pruning strategy and Benjamini-Hochberg selected by default, and
  the structure hierarchy and full background are preselected, so one click runs
  the analysis. The results open on the graph, with the results table in a
  second tab; a banner on the graph says when not everything submitted was
  analysed. Re-running with new settings returns to the graph. The separate
  pruning page is gone.

- p-values are corrected once, over every tested class, before any pruning.
  Pruning only decides which classes are shown and never changes a p-value or
  the number of tests. Root-children and linear-branch pruning no longer remove
  classes from the tested set, and the plain enrichment strategy no longer
  recomputes Benjamini-Hochberg over the surviving classes on each loop
  iteration, which made corrected p-values too small.

- Structure and role classes are corrected separately, as two families of
  hypotheses, so a structure class's corrected p-value no longer depends on
  whether roles were analysed.

### Fixed

- On the standard background, a role's background count now leaves out the
  leaves that are not structural (atoms and groups), as structure classes and
  the background total already did. ChEBI gives roles to atoms too (oxygen atom
  has role nutrient), so roles such as nutrient, metabolite and some
  pharmacological roles counted a few leaves that the total left out. Role
  p-values change slightly. Restricted backgrounds were already consistent.

- Changing how unmapped SMILES or InChI are handled under Settings on the graph
  page had no effect: the choice was sent but never read.

- ChEBI IDs that yield no chemical structure to analyse (roles, IDs that don't
  exist, old IDs) were dropped without any message, so a run could silently
  analyse fewer inputs than were submitted. They are now reported.

- The plain enrichment strategy ignored the chosen correction method and always
  applied Benjamini-Hochberg. It now uses the chosen method.

- The plain enrichment strategy for the weighted, narrow-background and weighted
  narrow-background analyses now applies the linear-branch collapser in its
  loop, as the Fisher version and the documentation already did. It had been
  left disabled in those copies, so they showed more intermediate classes.

- Role classes that none of the study-set compounds has are no longer tested.
  The candidate roles were taken from `class_to_all_roles_map.json`, which
  expanded each role to its more specific roles (descendants) instead of its
  more general ones, so e.g. caffeine was tested for 254 roles instead of 70.
  The extra roles always had p = 1 but were counted in the multiple-testing
  correction, making role results too conservative. Roles are now tested only
  when at least one study-set leaf has them in `roles_to_leaves_map.json`, the
  map the role counts already came from. Raw p-values are unchanged; corrected
  role p-values become smaller. `create_class_to_all_roles_map` now expands
  roles to their ancestors too.

- The website fell back to no correction when no method had been chosen;
  Benjamini-Hochberg is now the default everywhere.

## [1.1.0] - 2026-10-09

### Added

- InChI input. Study sets can be given as InChI as well as SMILES and ChEBI IDs,
  on the website and in the `_from_smiles` package functions, and the three can
  be mixed. An InChI is parsed into a molecule and then resolved exactly like a
  SMILES; the Chebifier API, which accepts SMILES only, is sent the canonical
  SMILES it was parsed into. A bare InChIKey is not accepted.
- ChEBI IDs are accepted in the formats they are commonly written in:
  `CHEBI:17079`, `chebi:17079`, `ChEBI:17079`, `CHEBI_17079`, `CHEBI 17079`,
  `CHEBI ID: 17079`, the bare number `17079` and the full OBO IRI. Recognition
  lives in one place (`chebin.calculations.chebi_ids`), shared by the website
  and the package.
- A controls panel on the graph canvas for hiding nodes, restoring hidden nodes,
  resetting the view and hiding labels, alongside the existing Show/Hide menu.
  Hidden nodes now stay hidden when the p-value slider is moved. Also in the
  standalone HTML export.
- Graph nodes link to their ChEBI entry: the ID in a node's tooltip is a link,
  and double-clicking a node opens the same page. The tooltip stays open long
  enough to reach the link. Also in the standalone HTML export.
- A choice of colour scale in the graph legend: **relative** (darkest = the
  smallest p-value in this graph, the previous behaviour) or **absolute**
  (darkest = a fixed cutoff, p ≤ 1e-4 by default), so colours can be compared
  between graphs. Also in the standalone HTML export.

### Changed

- Structures without a ChEBI entry of their own are classified with Chebifier's
  `best_model`, replacing the withdrawn `ELECTRA (ChEBI50-3STAR)` model.
- Chebifier-predicted parent classes are filtered by the same two rules for
  study sets as for building the restricted backgrounds: only the deepest of
  several predicted parents is kept, and a class with more than 150 leaf
  descendants is not expanded (`chebin.calculations.predicted_parents`).
  Previously a generic prediction in a study set could expand to tens of
  thousands of leaves. This can change results for SMILES/InChI study sets that
  rely on predicted parents.
- InChIKeys for ChEBI leaf classes are taken from the ChEBI OWL file rather than
  computed from each class's SMILES with RDKit, which is used only as a fallback
  for classes without one. This changes which compounds match by InChIKey, both
  for study sets and when building the backgrounds. Regenerate the data folder
  with `create_all_files` to pick it up.
- The two Homo sapiens backgrounds are now named "broad" (HMDB + LOTUS) and
  "narrow" (Recon3D) throughout the website and documentation. The short names
  passed to `narrow_background_leaves_json` (`"human"`, `"endogenous_human"`)
  are unchanged.
- Renamed the module `chebin.calculations.visualitations_and_pruning` to
  `chebin.calculations.visualizations_and_pruning`, and its function
  `graph_to_cytospace_json` to `graph_to_cytoscape_json`, to fix their spelling.
  Code that imports from the old module path must be updated; imports from the
  top-level `chebin` package are unaffected.
- The graph's node tooltip no longer uses qTip2, which closed the tooltip as
  soon as the pointer left the node. The website and the standalone export now
  share one tooltip implementation, and the graph page no longer loads jQuery,
  qTip2 or `cytoscape-qtip`.
- Removed dead code and development leftovers (commented-out code, the `old/`
  debugging scripts, a notebook and a test script inside the package).

### Fixed

- Structures RDKit cannot parse no longer make the website fail. They are
  reported on the results page, and in the `invalid_structures` list of the
  `_from_smiles` functions' diagnostics, and left out of the analysis.
- Study sets with ChEBI IDs in an unrecognised format no longer run as entities
  that match nothing, which produced an empty result with no explanation. A
  study set of bare numbers (`17079 17080`) is no longer read as one ID plus a
  weight.
- Graph menu and toolbar controls that contain an icon did nothing when the icon
  itself was clicked.
- The p-value filter's drag handle shows its grip icon again (a Font Awesome 4
  icon name that no longer exists in v6).
- Type checking in CI and locally now uses the same pinned versions, so CI no
  longer fails on diagnostics a local `prek` run reports as clean.

## [1.0.1] - 2026-09-07

### Added

- GitHub Actions workflow that publishes to PyPI when a version tag is pushed.
- `DATA_WORKFLOW.md`, a stage-by-stage description of how the data files are
  generated.

### Changed

- README revised and restructured.
- Package metadata and citation metadata updated.

## [1.0.0] - 2026-08-28

### Added

- Comprehensive type hints for all core calculation functions (Python 3.12+
  syntax)
- 173 unit tests covering enrichment analysis, visualization, and edge cases
- Integration tests validating end-to-end enrichment pipeline
- Great-docs configuration for API documentation generation
- Edge case tests for label cleaning and ChEBI ID extraction
- Support for restricted background enrichment analysis (Homo sapiens broad and
  narrow, Arabidopsis thaliana)
- Multiple testing correction: Bonferroni and Benjamini-Hochberg FDR methods
- Graph pruning strategies: root-children, linear-branch, high-p-value,
  zero-degree
- Visualization utilities: graph construction, node filtering, ID normalization

### Changed

- Fixed return type annotations for functions returning 4-tuples
- Improved website enrichment endpoint to handle classification parameter
  properly
- Enhanced error handling in edge cases
- Refactored test structure for better organization

### Fixed

- Type checking errors (pyright) for all calculation functions
- Linting issues (ruff) in test files
- Return type mismatches in weighted enrichment functions
- Session parameter handling for None values

## [0.1.0] - 2024-08-10

### Added

- Initial project structure
- ChEBI ontology enrichment analysis tool
- Fisher's exact test implementation for enrichment analysis
- Weighted enrichment analysis using Lugannani-Rice saddlepoint approximation
- Graph-based visualization and pruning of enrichment results
- Web interface for enrichment analysis
- Narrow background support for species-specific analysis
- ChEBI ID and label utilities
- Pre-Fisher's calculations for data preparation

### Features

#### Core Calculations

- `calculate_p_value()`: Fisher's exact test for 2x2 contingency tables
- `run_enrichment_analysis()`: Full enrichment pipeline with multiple strategies
- `run_enrichment_analysis_plain_enrich_pruning_strategy()`: Fixed pruning
  strategy
- `calculate_weighted_p_value()`: Weighted variant of Fisher's test
- `run_weighted_enrichment_analysis()`: Full weighted enrichment pipeline
- Multiple testing correction (Bonferroni, Benjamini-Hochberg FDR)

#### Visualization & Pruning

- Graph construction from enrichment results
- Root-children pruning (distance from root)
- Linear-branch pruning (collapse short branches)
- High-p-value pruning (remove weak enrichments)
- Zero-degree pruning (remove isolated nodes)
- Graph-to-JSON export for visualization

#### Data Processing

- ChEBI data loading and normalization
- ID-to-name mapping
- Role classification (structural, functional)
- Leaf and ancestor computation
- Narrow background leaf restriction

### Dependencies

- Python 3.12+
- networkx: Graph algorithms
- rdkit: Chemical structure processing
- requests: HTTP client
- flask: Web framework
- pyhornedowl: OWL ontology parsing

### Quality Assurance

- Pre-commit hooks via prek
- Type checking with pyright
- Code linting with ruff
- Formatting with black and ruff-format
- Dependency auditing with deptry
- Test framework: pytest

--------------------------------------------------------------------------------

[Unreleased]: https://github.com/ontology-tools/chebin/compare/v1.2.0...HEAD
[1.2.0]: https://github.com/ontology-tools/chebin/compare/v1.1.0...v1.2.0
[1.1.0]: https://github.com/ontology-tools/chebin/compare/v1.0.1...v1.1.0
[1.0.1]: https://github.com/ontology-tools/chebin/compare/v1.0.0...v1.0.1
[1.0.0]: https://github.com/ontology-tools/chebin/releases/tag/v1.0.0
[0.1.0]: https://github.com/Adafede/chebin/releases/tag/v0.1.0
