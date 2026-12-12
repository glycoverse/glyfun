# Changelog

## glyfun (development version)

## glyfun 0.3.0

### Breaking changes

- [`detected_universe()`](https://glycoverse.github.io/glyfun/dev/reference/detected_universe.md)
  no longer accepts
  [`glyexp::experiment()`](https://glycoverse.github.io/glyexp/reference/experiment.html)
  objects. Pass a `GlycoproteomicSE` or a glystats result with protein
  annotations. (#9)

### Bug fixes

- [`detected_universe()`](https://glycoverse.github.io/glyfun/dev/reference/detected_universe.md)
  now reads protein annotations from glystats results even when a
  `GlycoproteomicSE` has no `exp_type` metadata. (#9)

## glyfun 0.2.0

### New features

- [`enrich_glyco()`](https://glycoverse.github.io/glyfun/dev/reference/enrich_glyco.md)
  provides a unified entry point for protein-centric and
  glycan-trait-centric ORA and GSEA across GO, KEGG, Reactome,
  WikiPathways, DO, and NCG. (#5)
- Glycan-centric ORA and GSEA functions gain `by` to select the
  glycan-trait grouping column, including through
  `enrich_glyco(scope = "glycan_trait")`; automatic selection preserves
  existing defaults and reports its choice when multiple candidates are
  present. (#3)

### Minor improvements and bug fixes

- ORA and effect-dependent GSEA reject unavailable log2 fold changes
  instead of silently producing empty input; significance-only GSEA
  accepts results without log2 fold changes and diagnoses invalid or
  excluded scores. (#8)
- Protein-centric GSEA functions return `NULL` with a diagnostic message
  instead of failing when an enrichment backend returns no result.

## glyfun 0.1.3

- Documentation and vignettes now use `GlycoproteomicSE` inputs and
  `SummarizedExperiment` accessors for Stage II of glycoverse/glyexp#15.
  (#4)

## glyfun 0.1.2

- The glyfun vignette now runs with both legacy
  [`glyexp::experiment()`](https://glycoverse.github.io/glyexp/reference/experiment.html)
  and current `SummarizedExperiment` containers.

## glyfun 0.1.1

- [`detected_universe()`](https://glycoverse.github.io/glyfun/dev/reference/detected_universe.md)
  now accepts
  [`glyexp::GlycoproteomicSE`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
  objects while retaining support for
  [`glyexp::experiment()`](https://glycoverse.github.io/glyexp/reference/experiment.html)
  objects. (#1)

## glyfun 0.1.0

- First release.
