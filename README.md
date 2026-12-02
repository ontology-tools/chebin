# ChEBI-N

ChEBI-N is an updated version of
[BiNChE](https://github.com/pcm32/BiNCheWeb/wiki/BiNChE#graph-pruning-strategies).
It is a tool for ontology-based chemical enrichment analysis and uses the
[ChEBI](https://www.ebi.ac.uk/chebi/) ontology of chemical entities as its
background population.

It is available both as the `chebin` Python package and as a web application at
https://chebin.hastingslab.org/ that needs no local setup.

## Package usage

### Installation

ChEBI-N is published on PyPI as [`chebin`](https://pypi.org/project/chebin/) and
requires Python 3.12 or newer:

```bash
pip install chebin
```

or, with `uv`:

```bash
uv add chebin
```

<details>
<summary>Installing from a local build instead (for development)</summary>

To work against your own checkout rather than the released package, build a wheel
and point another project at it:

```bash
cd chebin
uv build
```

This produces `dist/chebin-<version>-py3-none-any.whl`. Point another project at
it:

- With `uv`, add to your `pyproject.toml`:
  ```toml
  [project]
  dependencies = ["chebin"]

  [tool.uv.sources]
  chebin = { path = "/path/to/chebin/dist/chebin-<version>-py3-none-any.whl" }
  ```
  then run `uv sync`.
- With plain `pip`:
  `pip install /path/to/chebin/dist/chebin-<version>-py3-none-any.whl`.

Whenever the source changes, rebuild the wheel (`uv build`) and re-sync to pick it
up. With `uv`, that's `uv lock --upgrade-package chebin && uv sync` --- the wheel
is pinned in `uv.lock` by exact file hash, so a same-version rebuild isn't picked
up automatically otherwise.

</details>

### Step 1: Generate the data files (required first)

Every function below needs a generated data folder. Build one with:

```python
from chebin import create_all_files

create_all_files(data_folder="data")
```

**This can take up to a few hours** --- it downloads and processes the full
ChEBI ontology, LOTUS/Wikidata compound data, and the Recon3D model. It only
needs to be run once (re-run it later to refresh with newer ChEBI/LOTUS data).

Before running the function, one input has to be supplied by hand:
`hmdb_metabolites.xml` (the 'All Metabolites' export from
[HMDB](https://hmdb.ca/downloads)), placed in `data/` or `data/source_files/`.
Without it, `create_all_files` still runs and prints a warning, but skips the
broad Homo sapiens background (HMDB + LOTUS) and everything that depends on it.

Once it finishes, `data_folder` (`data/` by default) holds everything the
enrichment functions read directly; the `source_files/` and
`intermediate_files/` subfolders it also creates are working files nothing reads
afterwards --- safe to delete (each has its own README explaining what it is).

If you're regenerating an existing data folder rather than building one from
scratch, use `create_all_files_with_backup` instead --- it isn't re-exported at
the top level, so import it directly:

```python
from chebin.preparing_data.create_files import create_all_files_with_backup

create_all_files_with_backup(data_folder="data")
```

This renames the current `data/` to `data_last_used_YYYY.MM.DD` before building
the replacement, and keeps only the 3 most recent backups.

The "any organism" LOTUS backgrounds (`"lotus:Q…"`, below) need every LOTUS
structure mapped to ChEBI once, which takes about 2--3 hours of ChEBI Lookup and
Chebifier requests. That first mapping only runs when you ask for it:

```python
create_all_files(data_folder="data", lotus_mapping=True)
```

Without `lotus_mapping=True`, the LOTUS step is skipped with a message and the
other backgrounds are built as usual. Once the mapping exists
(`data/lotus/structure_to_chebi.tsv`), every later run updates it in a few
minutes, with or without the option (`lotus_all=False` skips that update too).

Note that chebin looks for the data folder at
`<current working directory>/data`, so run your analyses from the folder you
generated it in. If that isn't possible, point chebin at it with
`set_data_dir("/path/to/data")` or the `CHEBIN_DATA_DIR` environment variable.

See the [Datafiles Workflow](#datafiles-workflow) section below for a
step-by-step breakdown of what each stage does and what each file consists of.

### Enrichment analysis functions

Different functions are provided for different combinations of options. For the
simplest usage, skip ahead to the
[example](#step-2-quick-example-run-an-analysis-then-export-the-graph) below.

All functions follow one naming pattern:

```
run_[weighted_][narrow_background_]enrichment_analysis[_plain_enrich_pruning_strategy][_from_smiles]
```

Wherever these functions take a ChEBI ID --- in `studyset_list`, as a
`weights_dict` key, or as a seed elsewhere --- it is recognised however it is
written: `CHEBI:17079`, `chebi:17079`, `ChEBI:17079`, `CHEBI_17079`,
`CHEBI 17079`, `CHEBI ID: 17079`, the bare number `17079` and the full IRI
`http://purl.obolibrary.org/obo/CHEBI_17079` all mean the same entity. Note that
each ID must be its own list element or dict key: `"17079 17080"` is one
(meaningless) entry rather than two entities.

Four independent choices combine to give the full name:

- **`weighted_`** --- plain Fisher's exact test (unweighted) vs. the
  SaddleSum-derived weighted method (see [Calculations](#calculations)).
  Unweighted functions take `studyset_list` (a list of ChEBI IDs); weighted
  functions take `weights_dict` (ChEBI ID -> weight, all weights must be real
  and positive), written as a plain dict:
  ```python
  weights_dict = {"CHEBI:15377": 1.5, "CHEBI:16236": 0.8, "CHEBI:17234": 3.0}
  results, graph = run_weighted_enrichment_analysis(weights_dict)
  ```
  The `_from_smiles` weighted variants take the same shape with structure keys
  instead (a `{SMILES or InChI: weight}` dict), e.g.
  `{"CC(=O)Oc1ccccc1C(=O)O": 1.5, "CHEBI:16236": 0.8}` --- SMILES, InChI and
  ChEBI ID keys can be mixed freely.

- **`narrow_background_`** --- the whole ChEBI ontology as background vs. a
  restricted background (see [Background](#background)). Choose which by passing
  `narrow_background_leaves_json`:

  | Background                                    | `narrow_background_leaves_json` |
  | --------------------------------------------- | ------------------------------- |
  | Homo sapiens broad (LOTUS + HMDB) --- default | `"human"`                       |
  | Homo sapiens narrow (Recon3D)                 | `"endogenous_human"`            |
  | Arabidopsis thaliana                          | `"arabidopsis_thaliana"`        |
  | Any LOTUS taxon, by Wikidata QID              | `"lotus:Q843136"` (Penicillium) |

  A LOTUS taxon covers the natural products LOTUS reports for it and all taxa
  below it; it can be chosen when its background has at least 100 leaves. It
  needs the LOTUS files in `data/lotus/`, which
  `create_all_files(lotus_mapping=True)` builds the first time (2--3 hours, see
  [Step 1](#step-1-generate-the-data-files-required-first) and
  [DATA_WORKFLOW.md](DATA_WORKFLOW.md)). The background is built on first use
  and saved in `data/lotus/backgrounds/`.

  An explicit path to a leaves JSON also still works (e.g. a custom background
  for another taxon) --- the short names above are just a convenience for the
  built-in ones:

  ```python
  results, graph, leaves, parents = run_narrow_background_enrichment_analysis(
      ["CHEBI:15377", "CHEBI:16236"],
      narrow_background_leaves_json="data/my_taxon_leaves.json",
  )
  ```

  The only key read from that file is `"narrow_leaves"`, listing the
  background's leaf classes as ChEBI IRIs. The generated files carry provenance
  keys alongside it (`taxon_label`, `compounds_tsv`, ...), but those are ignored
  here, so a hand-written background only needs:

  ```json
  {
    "narrow_leaves": [
      "http://purl.obolibrary.org/obo/CHEBI_10038",
      "http://purl.obolibrary.org/obo/CHEBI_10043"
    ]
  }
  ```

  To build a background from your own list of metabolites (e.g. everything
  measured in a study, with the study set being what changed), use
  `build_user_background`. It links each ChEBI ID, SMILES or InChI to leaves
  with the same rules as the built-in backgrounds (see [Your own
  background](#your-own-background)) and saves a file to pass as above:

  ```python
  from chebin.calculations.user_background import (
      build_user_background,
      read_background_entries,
  )

  entries = read_background_entries("measured.csv")  # or a list of strings
  background = build_user_background(entries, out_path="my_background.json")
  print(background["counts"])  # entries per status, and the number of leaves
  results, graph, leaves, parents = run_narrow_background_enrichment_analysis(
      study_set,
      narrow_background_leaves_json="my_background.json",
  )
  ```

  `read_background_entries` reads a `.csv`/`.tsv` (a column named `chebi`,
  `smiles` or `inchi`, else the first column) or a text file (entries separated
  as in a study set). The saved file also has `entries`: per entry its ChEBI
  IDs, how they were found, a status (`ok`, `over_cap`, `unresolved`,
  `unknown_id`, `invalid_structure`, `unrecognised`, `lookup_failed`) and its
  leaves.

  With such a background, the unweighted `run_narrow_background_*` functions can
  count your entries instead of leaves: pass `count="entries"` (see [Your own
  background](#your-own-background)). Each element of the study set is then one
  entry, a ChEBI ID or a list of the IDs one structure was linked to (the
  `_from_smiles` versions group them for you):

  ```python
  results, graph, leaves, parents = run_narrow_background_enrichment_analysis(
      ["CHEBI:17234", ["CHEBI:15635", "CHEBI:20506"]],
      narrow_background_leaves_json="my_background.json",
      count="entries",
  )
  print(results["entry_counting"])  # entries in the study set and background
  ```

  `expand_background` (default `True`) controls what happens to study-set
  compounds outside the chosen background: kept and added to the background too
  (so every input still gets tested) if `True`, excluded from the study set
  entirely if `False`. The two extra return values,
  `leaves_to_expand_background`/`parents_to_expand_background`, report which
  leaves/input classes triggered that expansion either way.

- **`_plain_enrich_pruning_strategy`** --- the fixed [Plain Enrichment Pruning
  Strategy](#pruning-strategies) vs. manually choosing which pruners to apply
  and when.

- **`_from_smiles`** --- takes structures instead of ChEBI IDs (a `list[str]` of
  SMILES and/or InChI, or `{SMILES or InChI: weight}` for weighted variants),
  resolved to ChEBI ID(s) the same way described in [Study Set](#study-set),
  plus a `use_parents: bool = False` parameter (fall back to predicted parent
  classes when a structure has no direct ChEBI match if set to `True`). An input
  is read as an InChI when it starts with `InChI=`, and as a SMILES otherwise.
  Returns everything the ChEBI-ID version does, plus one extra dict:
  `{"unresolved_smiles": [...], "ambiguous_matches": [...], "invalid_structures": [...]}`.
  `unresolved_smiles` is the plain list of inputs that resolved to no ChEBI
  class at all. `invalid_structures` is the subset of those that RDKit could not
  read as a molecule in the first place. These are reported but dropped. An
  *ambiguous match* is the opposite problem --- a structure that matched several
  ChEBI classes at once. Only one of them enters the study set (the lowest ChEBI
  ID, so the same input always resolves the same way), and the runners-up are
  reported here rather than silently dropped:

  ```python
  {"smiles": "CCO", "chosen": "CHEBI:16236", "alternatives": ["CHEBI:17246"]}
  ```

  so you can check whether the chosen class was the one you meant. This list is
  usually short, but worth a glance. A mixture of SMILES, InChI and ChEBI IDs
  can be used. Both the `_smiles` suffix and the `"smiles"` key predate InChI
  support and are kept for compatibility; each reports whichever form was
  submitted, so an InChI input is echoed back as the InChI string you passed in,
  not as the SMILES it was converted to.

The table below shows all the different types of enrichment analysis functions.
The "manual" rows take the individual pruner toggles as ordinary arguments ---
see [Shared parameters](#shared-parameters) for the full list, and the
[manual-pruning
example](#step-2-quick-example-run-an-analysis-then-export-the-graph) below for
what a call looks like. Rows whose input is listed as "SMILES" accept InChI in
the same argument, and either may be mixed with ChEBI IDs.

  | Function                                                                                       | Input                                 | Background     | Pruning        | Returns                                                                                           |
  | ---------------------------------------------------------------------------------------------- | ------------------------------------- | -------------- | -------------- | ------------------------------------------------------------------------------------------------- |
  | `run_enrichment_analysis`                                                                      | ChEBI IDs + pruning options           | whole ontology | manual         | `(results, graph)`                                                                                |
  | `run_enrichment_analysis_plain_enrich_pruning_strategy`                                        | ChEBI IDs                             | whole ontology | plain strategy | `(results, graph)`                                                                                |
  | `run_enrichment_analysis_from_smiles`                                                          | SMILES + pruning options              | whole ontology | manual         | `(results, graph, smiles_diagnostics)`                                                            |
  | `run_enrichment_analysis_plain_enrich_pruning_strategy_from_smiles`                            | SMILES                                | whole ontology | plain strategy | `(results, graph, smiles_diagnostics)`                                                            |
  | `run_weighted_enrichment_analysis`                                                             | ChEBI IDs + weights + pruning options | whole ontology | manual         | `(results, graph)`                                                                                |
  | `run_weighted_enrichment_analysis_plain_enrich_pruning_strategy`                               | ChEBI IDs + weights                   | whole ontology | plain strategy | `(results, graph)`                                                                                |
  | `run_weighted_enrichment_analysis_from_smiles`                                                 | SMILES + weights + pruning options    | whole ontology | manual         | `(results, graph, smiles_diagnostics)`                                                            |
  | `run_weighted_enrichment_analysis_plain_enrich_pruning_strategy_from_smiles`                   | SMILES + weights                      | whole ontology | plain strategy | `(results, graph, smiles_diagnostics)`                                                            |
  | `run_narrow_background_enrichment_analysis`                                                    | ChEBI IDs + pruning options           | restricted     | manual         | `(results, graph, leaves_to_expand_background, parents_to_expand_background)`                     |
  | `run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy`                      | ChEBI IDs                             | restricted     | plain strategy | `(results, graph, leaves_to_expand_background, parents_to_expand_background)`                     |
  | `run_narrow_background_enrichment_analysis_from_smiles`                                        | SMILES + pruning options              | restricted     | manual         | `(results, graph, leaves_to_expand_background, parents_to_expand_background, smiles_diagnostics)` |
  | `run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy_from_smiles`          | SMILES                                | restricted     | plain strategy | `(results, graph, leaves_to_expand_background, parents_to_expand_background, smiles_diagnostics)` |
  | `run_weighted_narrow_background_enrichment_analysis`                                           | ChEBI IDs + weights + pruning options | restricted     | manual         | `(results, graph, leaves_to_expand_background, parents_to_expand_background)`                     |
  | `run_weighted_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy`             | ChEBI IDs + weights                   | restricted     | plain strategy | `(results, graph, leaves_to_expand_background, parents_to_expand_background)`                     |
  | `run_weighted_narrow_background_enrichment_analysis_from_smiles`                               | SMILES + weights + pruning options    | restricted     | manual         | `(results, graph, leaves_to_expand_background, parents_to_expand_background, smiles_diagnostics)` |
  | `run_weighted_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy_from_smiles` | SMILES + weights                      | restricted     | plain strategy | `(results, graph, leaves_to_expand_background, parents_to_expand_background, smiles_diagnostics)` |

All are importable directly from `chebin`, e.g.
`from chebin import run_weighted_narrow_background_enrichment_analysis_from_smiles`.

#### Shared parameters

These appear on most or all of the functions above (see the linked sections for
what each option means):

  | Parameter                    | Default                             | Meaning                                                                                                                                                                                             |
  | ---------------------------- | ----------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
  | `bonferroni_correct`         | `False`                             | Apply Bonferroni correction ([Correction Method](#correction-method))                                                                                                                               |
  | `benjamini_hochberg_correct` | `True`                              | Apply Benjamini-Hochberg FDR correction (overrides Bonferroni if both are `True`)                                                                                                                   |
  | `root_children_prune`        | `False`                             | Apply the [Root Children Pruner](#pruning-strategies)                                                                                                                                               |
  | `levels`                     | `2`                                 | Levels pruned by the Root Children Pruner                                                                                                                                                           |
  | `linear_branch_prune`        | `False`                             | Apply the [Linear Branch Collapser Pruner](#pruning-strategies)                                                                                                                                     |
  | `n`                          | `2` (manual) / `0` (plain strategy) | Keep every n-th node along a linear branch ([Linear Branch Collapser Pruner](#pruning-strategies)); `n = 0` removes every intermediate node, so a larger `n` prunes more and `n = 1` prunes nothing |
  | `high_p_value_prune`         | `False`                             | Apply the [High P-Value Branch Pruner](#pruning-strategies)                                                                                                                                         |
  | `p_value_threshold`          | `0.05`                              | Threshold used by the High P-Value Branch Pruner                                                                                                                                                    |
  | `zero_degree_prune`          | `False`                             | Apply the [Zero-degree Pruner](#pruning-strategies)                                                                                                                                                 |
  | `classification`             | `"structural"`                      | Which part of the ontology to run on: `"structural"`, `"functional"`, or `"full"` (see [Background](#background))                                                                                   |
  | `print_results`              | `False`                             | Print a p-value table to stdout                                                                                                                                                                     |
  | `csv_output_path`            | `None`                              | If given, write all tested classes to this CSV path (see [Results](#results))                                                                                                                       |

The `_plain_enrich_pruning_strategy` functions don't take the individual
`*_prune` toggles --- the plain strategy always applies its fixed pruner
sequence --- but still take `levels`, `n`, and `p_value_threshold` to tune it.
Instead of the two correction flags they take `correction_method`:
`"benjamini_hochberg"` (default), `"bonferroni"` or `"none"`.

#### Results

Every `run_*` function returns a `results` dict with:

- `enrichment_results`: the classes shown in the graph (name -> result)
- `all_tested_results`: every tested class, including those hidden by pruning,
  with `shown_in_graph`
- `correction`: the method and the number of tests per hierarchy, e.g.
  `{"method": "benjamini_hochberg", "n_tests": {"structure": 234, "role": 180}}`
- `study_set` and `removed_nodes`
- `input_summary`: how many inputs were submitted, linked and not linked, e.g.
  `{"submitted": 20, "linked": 18, "not_linked": 2}`
- `unlinked_inputs`: each input that could not be linked to a chemical structure
  that can be analysed, with the reason, e.g.
  `{"input": "CHEBI:35222", "name": "inhibitor", "reason": "role", ...}`. The
  reasons are a role ID, an ID not found in ChEBI, an old ID that ChEBI has
  replaced (`replaced_by` gives the current one), an ID with no chemical
  structures under it, a class with more than 50 leaves (`too_general`, with its
  `n_leaves`; see [Study Set](#study-set)), and, for a restricted background
  without expansion, an input outside the background. These inputs used to be
  dropped silently.
- `study_set_inputs`: each linked input with the analysed leaves it was linked
  to, the most leaves first, e.g.
  `{"input": "CHEBI:17234", "name": "glucose", "leaves": ["CHEBI:4167", ...], "n_leaves": 17, "share": 0.94}`.
  `share` is the input's part of all study-set leaves. A class counts as all of
  its leaves in the test, so this shows how much each input weighs. `dominant`
  is true for an input linked to more than one leaf with a `share` of 0.2 or
  more (counting leaves only); a warning is printed and written to the CSV.

The CSV written by `csv_output_path` (and downloaded from the website) contains
every tested class. It starts with lines giving the study set (the number of
inputs and leaves, and the inputs linked to several leaves), the correction
method and the number of tests per hierarchy, which are the same for every class
in a hierarchy:

```text
# Study set: 14 inputs linked to 32 leaves
# Inputs linked to several leaves: glucose (CHEBI:17234) 17
# Warning: one input dominates the study set (20% or more of its leaves): glucose (CHEBI:17234) makes up 17 of 32 study-set leaves (53%)
# Correction method: Benjamini-Hochberg
# Tests in correction: structure 234, role 180
name,chebi_id,hierarchy,p_value,p_value_corrected,shown_in_graph
```

Rows are sorted with structure classes first, then roles, each with the lowest
p-value first. The website download uses the same layout with readable column
titles. Read the file with `pandas.read_csv(path, comment="#")`, or skip the
lines starting with `#`.

### Visualisation

```python
export_graph_html(G, enrichment_results, output_file, include_untested_leaves=False)
```

Writes `G` (the graph returned by any `run_*` function above) as a
self-contained interactive HTML page --- no server or network access needed to
view it. `enrichment_results` is the results dict returned alongside `G`; pass
`None` if you don't have one (the graph still renders, just without p-values or
colouring). `include_untested_leaves` is off by default: study-set leaves are
never tested (so never coloured) and are typically the large majority of nodes,
so including them mostly just slows down rendering --- set it to `True` to keep
them anyway, e.g. for debugging.

### Step 2: Quick example (run an analysis, then export the graph)

```python
from chebin import run_enrichment_analysis_plain_enrich_pruning_strategy, export_graph_html

results, graph = run_enrichment_analysis_plain_enrich_pruning_strategy(
    ["CHEBI:15377", "CHEBI:16236", "CHEBI:17234"],
    print_results=True,             # print a p-value table to stdout
    csv_output_path="results.csv",  # and write it to CSV
)

export_graph_html(graph, results, "enrichment_graph.html")
```

To choose the pruners yourself instead, call the function without
`_plain_enrich_pruning_strategy` and switch them on individually:

```python
from chebin import run_enrichment_analysis, export_graph_html

results, graph = run_enrichment_analysis(
    ["CHEBI:15377", "CHEBI:16236", "CHEBI:17234"],
    high_p_value_prune=True,   # drop branches with no significant node ...
    p_value_threshold=0.05,    #   ... using this threshold
    linear_branch_prune=True,  # collapse unbranched chains ...
    n=2,                       #   ... keeping every 2nd node (n=0 removes all)
    root_children_prune=True,  # drop the most general classes ...
    levels=2,                  #   ... the roots plus 1 level of descendants
    zero_degree_prune=True,    # drop nodes left unconnected by the above
    classification="full",     # structure + role hierarchies
)

export_graph_html(graph, results, "enrichment_graph.html")
```

Every pruner is off by default, so passing none of them runs the enrichment and
returns the graph unpruned. Manually chosen pruners are applied once each, in
contrast to the plain strategy, which loops until no further nodes are removed
(see [Pruning Strategies](#pruning-strategies)).

`results` is a dict with `"study_set"` (input names), `"removed_nodes"` (names
of nodes pruned away), and `"enrichment_results"` (class name -> p-value
details). `graph` is the pruned `networkx` graph, ready to hand to
`export_graph_html`, which writes a self-contained interactive HTML page --- no
server or network access needed to view it.

## The Web Application

The web application is available at https://chebin.hastingslab.org/. It offers
the same analyses as the [package](#package-usage), without any local setup.

### Running The Analysis

To run calculations locally instead, execute `website/app.py` in the repository.
Note that all necessary data files must be generated beforehand for local
execution --- either as described in the [Datafiles
Workflow](#datafiles-workflow) section below, or using the package as described
above.

### Study Set

On the home page, you can enter your study set as ChEBI IDs (one per line),
SMILES or InChI. You can optionally provide weights for each compound (tab- or
space-separated).

Entities can be separated by a new line, a comma, a space or a tab, and these
can be mixed freely (`CHEBI:17079, CHEBI:46816` on one line and `CHEBI:31463` on
the next is three entities). The one exception is InChI, which contains commas
of its own: an InChI has to be separated by a new line, a space or a tab, since
a comma-separated InChI would be read as several entities. When submitting
weights, give each entity its own line: the weight is taken from the second
column, so any further entries on the same line are ignored.

ChEBI IDs are recognised however they are written, so a list copied from another
tool does not have to be reformatted first: `CHEBI:17079`, `chebi:17079`,
`ChEBI:17079`, `CHEBI_17079`, `CHEBI 17079`, `CHEBI ID: 17079`, the bare number
`17079` and the full IRI `http://purl.obolibrary.org/obo/CHEBI_17079` all mean
the same entity. The same applies to the ChEBI IDs passed to the [enrichment
analysis functions](#enrichment-analysis-functions) directly. One caveat for
weights: since a bare number is a valid ID, a whole number in the second column
of a line whose ID is also a bare number is read as a second ID rather than a
weight (`17079 17080` is two entities). Write the weight as a decimal, or prefix
the ID with `CHEBI:`, to submit weights.

An input starting with `InChI=` is read as an InChI and parsed into a molecule
first; every step below then works from that molecule, so SMILES and InChI share
one resolution path and the same input structure resolves identically whichever
form it was written in. A bare InChIKey is not accepted --- it is a hash with no
recoverable structure, so there is nothing to parse or look up a canonical form
for.

If SMILES or InChI are used, each structure is resolved to a ChEBI ID in this
order: (1) an exact string match against the local table of ChEBI leaf classes,
(2) a match via the InChIKey computed from the structure, (3) a direct lookup
through the [Chebifier](https://chebifier.hastingslab.org/) API. If none of
these resolve, its predicted direct parent classes (also from Chebifier) can
optionally be used for enrichment calculations instead. With that option, a
structure without stereochemistry is first tried with the *skeleton match*
(described below), and only goes to the predicted parents if it has none. The
Chebifier API accepts SMILES only, so an InChI is sent as the canonical SMILES
it was parsed into. Where a structure matches several ChEBI entries, only one of
them is included in the analysis (the lowest ChEBI ID); the alternatives are
listed on the results page as ambiguous matches. Note that this applies to a
structure matching several ChEBI terms --- where a structure is instead resolved
to its predicted parent classes, *all* of those parents are included.

When a parent class is included in the study set, it is replaced by all of its
leaf descendants. Each leaf then counts as one observation in the Fisher test,
so one broad class can outweigh the rest of the study set. A class with more
than 50 leaves is therefore left out of the study set, and the results page
lists it with its number of leaves (phosphate, CHEBI:26020, has over 8,000); use
a more specific class or compound if you can. The same limit applies to the
predicted parents of a structure: if together they have more than 50 leaves,
none is used. The backgrounds use a limit of 150 (see
[Background](#background)): a background has many thousands of leaves, so one
entry matters much less there. With your own background and your entries
counted, an entry counts once however many leaves it has, so this limit does not
apply.

Below that limit, a class can still make up much of a small study set: glucose
(CHEBI:17234) has 17 leaves, so with 15 other compounds it is over half of the
study-set leaves. The results page then shows a warning above the graph, and the
Processing Summary lists how many leaves each entry was linked to. The warning
is given for an entry linked to more than one leaf that makes up 20% or more of
the study-set leaves (not when counting your entries).

**Skeleton match (stereoisomers).** A structure written without any
stereochemistry stands for "one of the stereoisomers of this compound". Its
InChIKey then has the middle block `UHFFFAOYSA`, so it only matches a ChEBI
entry that also has no stereochemistry. Example: tetrahydrofolic acid written
without stereo (`MSTNYGQPCMXVAQ-UHFFFAOYSA-N`), while ChEBI has its (6S)-, (6R)-
and unspecified forms with stereo. Instead of using Chebifier's predicted
parents, such a structure is linked to all ChEBI leaves with the same skeleton
(first InChIKey block) and the same protonation state (last block): its
stereoisomers. Isotope-labelled leaves (e.g. with `[13C]` or `[2H]` in their
SMILES) are left out, as they share both blocks but are a different substance.
It is only used for structures without stereochemistry: a structure whose
stereochemistry differs from every ChEBI entry can be a different compound (e.g.
an epimer), so it still goes to the predicted parents. The same rule is used for
the restricted backgrounds, so a compound is linked in the same way in the study
set and in the background.

A *leaf* here is every ChEBI entry with a complete structure of its own (a
SMILES without `*`), even if ChEBI has more specific entries below it. Entries
without a SMILES are classes: for example D-glucose (CHEBI:4167) has one, but
glucose (CHEBI:17234) has none, so glucose is a class with 17 leaves below it.

### Background

Using the whole ChEBI ontology as a background population is the standard
option; alternatively, only the 'Structure' or 'Role' hierarchy can be used as
the target of enrichment:

- **Structure:** Enrichment based on ChEBI structural classification. This
  target is based on classes descending from the root node 'chemical entity',
  filtered to include everything under its children 'chemical substance' and
  'molecular entity' (and not under 'atom' and 'group').
- **Role:** Enrichment based on ChEBI role classification. This is based on
  classes descending from the root node 'role'.
- **Both:** Union of structure and role classifications (note that the structure
  classification is significantly larger).

(In the package these are the `classification` argument: **Structure** is
`"structural"` (the default), **Role** is `"functional"`, and **Both** is
`"full"`.)

A restricted, more specific background can also be used. For each restricted
background, a set of leaf classes is specified using external sources, as
explained below. All the ancestor classes of those leaves in the ChEBI ontology
then form the background population, so only a subset of the ontology is used.

#### Human background - broad (LOTUS and HMDB)

Compounds from HMDB and LOTUS (taxonomy = Homo sapiens) were mapped to ChEBI
leaf classes to serve as a background for enrichment. These are entities that
have been measured from human samples.

Matching to a ChEBI ID was attempted in this order: (1) a ChEBI ID already
present in the source data, (2) an exact SMILES match against the local table of
ChEBI leaf classes (Wikidata only), (3) an InChIKey lookup against the same
local table, (4) the Chebifier API, which performs both a direct lookup and
parent-class classification, keeping all of the direct parent classes it
returns. Where the direct lookup found nothing and the structure has no
stereochemistry, the skeleton match (see [Study Set](#study-set)) replaced the
predicted parents. Where an InChIKey or SMILES belongs to several ChEBI leaves,
the lowest ChEBI ID was used, as for a study set.

Where the steps above left an entity with more than one ChEBI ID --- from any of
them, not just the Chebifier parents --- only the deepest were kept, to avoid
overly broad annotations. "Deepest" here means the longest path to a root of the
ChEBI hierarchy, i.e. this should represent the most specific class. Where a
matched ChEBI ID corresponded to a non-leaf class in the ontology, it was
expanded to its leaf descendants, unless the entity's (deepest) classes together
had more than 150 leaf descendants: then the entity was excluded, to prevent
high-level classes from disproportionately inflating the background. Structures
in a study set that are linked through Chebifier's predicted parents follow the
same rule. The resulting set of leaf classes was used to form the restricted
background for the enrichment analysis.

#### Human background - narrow (Recon3D)

A second, narrower human background was built from
[Recon3D](http://bigg.ucsd.edu/models/Recon3D), a genome-scale reconstruction of
human metabolism, downloaded as JSON from [BiGG Models](http://bigg.ucsd.edu/).
Unlike the Human background above, this one is restricted to metabolites that
participate in modelled human metabolic reactions, so it excludes externally
sourced human-associated compounds (e.g. drugs, diet).

Recon3D represents each metabolite once per cellular compartment it appears in
(e.g. `10fthf_c`, `10fthf_m` for the cytosolic and mitochondrial pools of the
same compound), so compartment-specific entries sharing a base BiGG ID were
first collapsed into a single compound record --- these always carry identical
formula, charge, and database cross-references, confirming they are the same
chemical species. This reduced Recon3D's 5,835 metabolite entries to 2,797
unique compounds.

Each compound's listed ChEBI ID(s) were then resolved to leaf classes as
follows:

1. If any listed ChEBI ID is already a leaf, **all** such leaf candidates were
   kept. BiGG often lists several ChEBI IDs for one compound (e.g. different
   protonation or tautomer states), and these are typically genuinely distinct
   structures rather than duplicates, so none were discarded in favour of a
   single "primary" one.
2. If none of the listed IDs is a leaf, they were expanded to their leaf
   descendants, unless together they had more than 150 leaf descendants: then
   the compound was excluded (the same per-compound cutoff as for the Human
   background, to avoid over-generic classes).
3. For compounds with no ChEBI annotation at all, a ChEBI cross-reference was
   attempted via [UniChem](https://www.ebi.ac.uk/unichem/), first by InChIKey,
   then by HMDB ID (Recon3D stores HMDB IDs in an older 5-digit format, which
   was zero-padded to UniChem's expected 7-digit format before lookup). Any
   ChEBI IDs found this way were resolved to leaves using rules 1--2 above.
4. Most of Recon3D's compounds in BiGG carry no ChEBI ID, InChIKey or HMDB ID
   at all, only their BiGG ID. A compound still without leaves was therefore
   looked up in [MetaNetX](https://www.metanetx.org/)'s cross-reference table
   (`chem_xref.tsv`), by its BiGG ID and by any MetaNetX ID in its annotation;
   the primary ChEBI IDs MetaNetX links to it were resolved with rules 1--2.

Compounds for which none of the above resolved to a leaf were left out of the
background. About a quarter of them are generic entries (an R or X in the
formula); most of the rest are specific structures that neither BiGG nor
MetaNetX links to ChEBI, such as glycan degradation products, small peptides,
drug metabolites and less common acyl-CoAs.

#### Arabidopsis thaliana Background

This background also uses data from LOTUS but with taxonomy = *Arabidopsis
thaliana*. Mapping was done in the same way as for the broad human background.

#### Your own background

A list of metabolites you give yourself, typed or uploaded (`.csv`, `.tsv` or
`.txt`): for example all metabolites measured in a study, so that the study set
(those that changed) is compared with what could have been found. Each entry is
linked to ChEBI in the same way as the compounds of the other restricted
backgrounds:

1. A ChEBI ID is used as it is (an obsolete ID is replaced by its successor).
2. A SMILES or InChI is first looked up in the LOTUS mapping, which already
   covers about 227,000 natural products. Otherwise: an exact InChIKey, then
   SMILES, match to a ChEBI leaf (the lowest ChEBI ID where several share it),
   then ChEBI Lookup, then the skeleton match (stereoisomers, see [Study
   Set](#study-set)), then the parent classes Chebifier predicts.
3. The deepest of the entry's ChEBI IDs are turned into leaves: a leaf is kept,
   a class is replaced by its leaves, and an entry whose classes together have
   more than 150 leaves adds none.

There is no limit on the number of entries. Structures that need Chebifier take
about a second each, so the website builds a long list in the background and
starts the analysis when it is done. The results page lists the entries that add
no leaves (and why), and has a link to download the background: upload that
`.json` file on the start page to use the same background again without
rebuilding it. On the website a background is kept for 24 hours. If study-set
leaves are not in your background, they are added to it when "expand" is ticked
(the default), and the results page warns about it.

**Counting leaves or your entries.** With your own background you can choose
what the Fisher test counts. *Leaves* is the standard, as for every other
background: an entry linked to a class counts with all its leaves, so glucose
(CHEBI:17234, 17 leaves) weighs 17 times as much as ethanol. *Your entries (each
counts once, leaf or class)* counts every entry once, whether it is a leaf or a
class, in the study set and in the background:

- An entry counts under a class only if **all** its leaves are under that class
  (and under a role only if all its leaves have it). Glucose counts under
  glucose, aldohexose and hexose, but not under D-glucose.
- Two entries with the same leaves are the same entry (e.g. `CCO` and
  `CHEBI:16236`). A study-set entry with no background entry with the same
  leaves is added to the background when "expand" is ticked, with a warning, and
  left out otherwise.
- Background entries linked to classes with more than 150 leaves together are
  included: each is one entry, and only counts under the general classes that
  hold all its leaves.
- Only classes and roles with at least one study-set entry are tested.

Counting your entries instead of leaves is only possible if your study set has
no weights; with weights, leaves are counted and the results page says so.

### Correction Method

For multiple hypothesis testing correction, p-value correction methods are
available. The options are Benjamini-Hochberg, Bonferroni, and None.
Benjamini-Hochberg is generally recommended.

**Bonferroni** is the simplest method: the corrected p-value is obtained by
multiplying the original p-value by the number of separate tests performed.

**Benjamini-Hochberg** instead controls the false discovery rate, by exploiting
the fact that p-values are uniformly distributed under the null hypothesis. The
p-values are sorted in ascending order and each is divided by its rank to give a
candidate adjusted value. To guarantee that adjusted p-values remain monotonic
with rank, each value is then replaced by the minimum of itself and all
candidate values computed for the less significant (higher-ranked) p-values.

**When and over what the correction is applied.** Every structure class above a
study-set compound, and every role that at least one study-set compound has, is
tested, and the correction is applied once, before any pruning. Pruning only
decides which classes are shown in the graph, so it never changes a p-value or
the number of tests corrected for. Structure and role classes are two separate
families of hypotheses and are corrected separately: a structure class's
corrected p-value is the same whether or not roles are analysed. The results
record, for every class, its hierarchy, the number of tests in its correction
(`n_tests`) and the method used; the CSV gives the method and the test counts
once, at the top.

### Pruning Strategies

Pruning options are available to make the graph less cluttered. The following
pruners are available:

- **Root Children Pruner:** Removes the roots and their children up to a defined
  level (number of levels being an adaptable parameter). This allows removal of
  more general, and less meaningful, entities in the ontology. For example,
  levels set to 2 will remove the roots and one level of their descendants.

- **Linear Branch Collapser Pruner:** Removes linear branches within the graph;
  only nodes with one parent and one child can be removed. Either a chosen
  number of nodes (n) in the linear branch will be kept, or all intermediate
  nodes in the branch can be removed (set n = 0). E.g., n = 3 will keep every
  third node in the branch.

  Note that this pruner selects nodes by graph topology alone and does not
  consider p-values: an intermediate node is removed because of its position in
  a chain, regardless of how significant it is.

- **High P-Value Branch Pruner:** Removes branches from the graph that only
  contain nodes with a p-value greater than 0.05 (this value can be changed). A
  node with a higher p-value will still be kept if it has at least one
  descendant with a p-value lower than the threshold.

- **Zero-degree Pruner:** Removes nodes that have no connections with other
  nodes; that is, nodes with a total degree of zero.

On the website, the looping strategy below and Benjamini-Hochberg correction are
selected by default, so a study set can be analysed with one click. Both can be
changed under "Advanced options" on the submit page, or later under "Settings"
on the results page. If you manually choose which pruning strategies to apply,
they will be implemented once each. Alternatively, pruning strategies can be
implemented in a looping manner. In this scenario, there is first a pre-loop
phase where pruners are applied once, and then a loop phase where pruners are
applied in a loop until no more changes are made. The looping option is:

- **Plain Enrichment Pruning Strategy:** The pre-loop phase applies the high
  p-value branch pruner (with a threshold of 0.05), the linear branch collapser
  pruner (with n = 0), and the root children pruner (levels = 2). The loop phase
  applies the high p-value branch pruner (with a threshold of 0.05), the branch
  collapser pruner and the zero-degree vertex pruner. The chosen correction
  method (Benjamini-Hochberg by default) is applied once, before pruning; the
  loop uses those fixed corrected p-values and never recomputes them.

### Calculations

Enrichment analysis uses Fisher's exact test for p-value calculations. For
weighted enrichment analysis, however, a SaddleSum method is used. All weights
must be real and positive numbers.

The SaddleSum implementation is largely based on
[SaddleSum-standalone-1.2.2.tar.gz](https://ftp.ncbi.nlm.nih.gov/pub/qmbpmn/SaddleSum/src/SaddleSum-standalone-1.2.2.tar.gz),
from https://ftp.ncbi.nlm.nih.gov/pub/qmbpmn/SaddleSum/src/. The code was
translated from C to Python.

After the calculations have been carried out, the results page opens on the
graph. The **Table** tab next to it gives the raw and corrected p-values of the
shown classes, together with the correction method and the number of tests
corrected for. The CSV download in the Table tab contains all tested classes,
including those hidden by pruning. Below the table, further information is
available --- for example, which nodes were removed by pruning. If not
everything you submitted could be analysed, a warning is shown on the graph,
with a link to the details in the Table tab.

### The Graph

The **Graph** tab shows a graph based on the enrichment analysis. The colouring
of the nodes is based on the significance of the p-values, on a $-\log_{10}(p)$
scale. The corrected p-value is used for the colouring if it is available. Two
colour scales can be chosen in the graph legend:

- **Relative** (default): the darkest colour is the smallest p-value in that
  graph. This makes the most of the colour range within one analysis, but
  colours cannot be compared between graphs.
- **Absolute**: the darkest colour is a fixed p-value cutoff (p ≤ 1e-*x*, where
  *x* is set next to the selector, 4 by default). Makes comparisons easier.

The graph will initially show only the most relevant branches. This means that
all nodes with p-values under or equal to 0.05 will be shown, including all
nodes in the paths from these nodes up to the root. If all nodes have a higher
p-value, the same is done for nodes with p-values lower than 1. If every node
has a p-value of 1 or N/A, all nodes are shown.

There is a slider with a p-value pruner making it possible to more precisely
adapt what significance to show on the graph. Either paths to the root of nodes
of the chosen p-value will be kept (even if their p-value is higher) or nodes
will just be looked at individually. The second option will keep *only* the
nodes with the chosen significance but may give 'island' nodes that are not
connected to anything else. This slider is particularly useful for large
datasets. The range of the slider is relative to the values obtained in that
analysis. It can look like this:

![The p-value pruning slider in the ChEBI-N web interface](https://raw.githubusercontent.com/ontology-tools/chebin/main/figs_for_README/screenshot_pfilter.png)

There are options to choose the layout of the graph, which nodes are shown, and
how to export the graph.

Re-running all calculations with new settings, such as with different pruning
options, can be done by clicking on 'Settings'. The previously used options will
be pre-selected, and the results open on the graph again.

Hovering over a node displays more detailed information about it. Both raw and
corrected p-values are shown, as well as its ChEBI ID. Clicking on the ID, or
double-clicking on the node, will take you to that class' page on the ChEBI
website.

Nodes can be selected by clicking on them. Right-clicking on a node provides the
options as seen in the figure below.

![Right-click menu options available on a graph node](https://raw.githubusercontent.com/ontology-tools/chebin/main/figs_for_README/screenshot_graphnodes.png)

Nodes can be repositioned by clicking and dragging them.

Leaf classes are not shown in the graph, since they do not receive p-values.
Beyond the initial display described above, nodes can also be shown or hidden
manually: options are available to hide all insignificant nodes (p-value >
0.05), to show all nodes, or to show/hide only the currently selected ones.

## Datafiles Workflow

The data files the analysis reads are generated by `create_all_files()`, as
described under [Generate the data
files](#step-1-generate-the-data-files-required-first) above.

For a stage-by-stage breakdown of how each file is produced --- which script
runs when, what it downloads, and what it writes --- see
[DATA_WORKFLOW.md](https://github.com/ontology-tools/chebin/blob/main/DATA_WORKFLOW.md).
