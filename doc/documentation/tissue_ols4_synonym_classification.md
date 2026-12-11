# Tissue Processing: OLS4 Synonym Classification

## Overview

Updated the tissue-processing workflow to distinguish different types of ontology matches returned by OLS4.

## Match Classification

The processing script now distinguishes:

- Exact label: The input term matches the ontology label.
- Exact synonym: The input term matches an exact synonym.
- Related synonym: The input term appears as a related synonym.
- Narrow synonym: The input term appears as a narrower synonym.
- Broad synonym: The input term appears as a broader synonym.
- Review candidate: A candidate requires further review.

Exact labels and exact synonyms receive higher priority. Related, narrow, and broad synonyms are retained as review candidates rather than automatically treated as exact matches.

## Validation

- Python syntax checked using `python -m py_compile`.
- Benchmark rerun and quantitative impact: Not yet verified.

## Status

Code update documented. A benchmark is still needed before evaluating the effect on mapping results or recording a numbered experiment.
