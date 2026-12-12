# Tissue Processing: OLS4 Synonym Classification

## Overview

The tissue-processing workflow uses OLS4 search results to identify ontology labels and IDs. The selection policy distinguishes exact matches from lower-confidence synonym relationships and preserves ambiguous candidates for human review.

## Match Classification

The processing script distinguishes:

- Exact label: The input term matches the ontology label.
- Exact synonym: The input term matches an exact synonym.
- Related synonym: The input term appears as a related synonym.
- Narrow synonym: The input term appears as a narrower synonym.
- Broad synonym: The input term appears as a broader synonym.
- Review candidate: A candidate requires further review.

Exact labels and exact synonyms are stronger evidence than related, narrow, or broad synonyms. Lower-confidence candidates are retained for review rather than automatically treated as exact matches.

## Selection Policy

The lookup process searches using the original input term and, when available, the standardized scientific term.

1. If the original term returns exact matches, an exact match from the original term is selected.
2. If the original term returns only lower-confidence candidates, the result is left for manual review. A standardized-term exact match does not override this evidence.
3. If the original term returns no candidates, an exact match from the standardized term may be selected.
4. If no suitable candidate is available, the result is left unresolved or marked as an API error when applicable.

Candidates from both searches are deduplicated by ontology ID and ranked for review.

## Experiment Validation: EXP-003

EXP-003 evaluated the revised selection policy against 221 terms with reference ontology IDs in a 224-term tissue benchmark.

- Initial selection agreement: 195/221 = 88.24%.
- Revised selection agreement: 197/221 = 89.14%.
- Improvement: 0.90 percentage points.
- Candidate recall: 221/221 = 100%.

The revised workbook was created by re-querying three disputed terms with the updated lookup logic and retaining the other 221 rows from the initial experiment workbook. It was not a complete 224-term rerun.

See `doc/experiments/EXP-003.md` for the detailed methodology, results, limitations, and decision.

## Historical Workflow Context

The project has reported results from different workflow stages:

- Original workflow OLS4 validation: 156/224 = 69.64%.
- Improved workflow presented at the symposium: 221/224 = 98.66% reference-ID agreement.
- EXP-003 revised selection policy: 197/221 = 89.14% agreement against the reference-mapped subset.

These figures use different evaluation definitions and should not be treated as one before-and-after experiment. The EXP-003 comparison is 88.24% to 89.14%.

## Limitations

Agreement with reference ontology IDs is not independent biological validation. Unresolved terms require human review. The targeted three-term update does not establish the results of a complete rerun across all 224 terms.

## Status

EXP-003 is documented and its targeted revised results are recorded. A complete benchmark rerun and curator review of unresolved terms remain potential follow-up work.
