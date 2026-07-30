# Task 12 plan — evidence synthesis

Status: planned. The existing task 12 script is admixture-based and requires conversion.

## Goal

Combine pairwise relatedness with laboratory proximity, identifier integrity, provenance checks, and notes to prioritize pairs for investigation without equating elevated relatedness with contamination.

## Inputs

- `output/relatedness/ngsremix_relatedness_pairs.csv`
- `output/relatedness/relatedness_master_metadata.csv`
- Relatedness-based results from tasks 03–07
- Integrity-check results from tasks 08–11
- Relevant laboratory notes from extraction metadata

## Method

1. Start with one row per undirected specimen pair.
2. Retain `k0`, `k1`, `k2`, relatedness, kinship, population, era, and sampling context.
3. Add evidence for tissue/extraction adjacency and extraction/library/dilution-plate adjacency.
4. Add index, sequencing-name, decode-file, symlink, and laboratory-note flags.
5. Report missing or unavailable evidence explicitly.
6. Prioritize convergent evidence while maintaining separate interpretations for:
   - plausible biological relatives;
   - possible contamination;
   - possible sample duplication or misassignment;
   - unresolved or insufficient evidence.

## Planned outputs

- `output/TODO-12/relatedness_evidence_by_pair.csv`
- `output/TODO-12/relatedness_evidence_candidates.csv`
- `output/TODO-12/relatedness_evidence_summary.csv`

Any ranking rule must be documented and accompanied by the component evidence so that classifications remain reviewable.
