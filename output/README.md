# Output guide

All files in this directory are generated analysis products. The `TODO-*` names preserve the original task numbering; the friendly names below explain the scientific purpose of each directory. Interpret each output together with its directory README, the corresponding plan, and the cautions in [RESULTS.md](../RESULTS.md).

## Where to start

| Question | Preferred output | Main figure or product |
|---|---|---|
| Are neighboring tissue-subsampling positions unusually related? | [Tissue-subsampling analysis](TODO-03-location-era-stratified/README.md) | [Observed versus permuted relatedness](TODO-03-location-era-stratified/tissue_subsampling_location_era_observed_vs_permuted.png) |
| Are neighboring extraction-order positions unusually related? | [Extraction-order analysis](TODO-04-location-era-stratified/README.md) | [Observed versus permuted relatedness](TODO-04-location-era-stratified/extraction_order_location_era_observed_vs_permuted.png) |
| Is tube-stuffer identity spatially associated with extraction-plate signals? | [Tube-stuffer plate extension](TODO-04-plate-effect/README.md) | [Extraction-plate layout](TODO-04-plate-effect/extraction_plate_tube_stuffer_layout.png) |
| Are neighboring extraction-plate wells unusually related? | [Extraction-plate analysis](TODO-05-location-era-stratified/README.md) | [Observed versus permuted relatedness](TODO-05-location-era-stratified/extraction_plate_location_era_observed_vs_permuted.png) |
| Are neighboring library-plate wells unusually related? | [Library-plate analysis](TODO-06-location-era-stratified/README.md) | [Observed versus permuted relatedness](TODO-06-location-era-stratified/library_plate_location_era_observed_vs_permuted.png) |
| Are neighboring dilution-plate wells unusually related? | [Dilution-plate analysis](TODO-07/README.md) | [Neighbor-pair relatedness](TODO-07/dilution_plate_neighbor_pair_relatedness.png) |
| How do neighboring-well distributions compare across plate stages? | [Neighboring-well histogram comparison](plate-neighbor-relatedness-histograms/README.md) | [Same-location/era histograms](plate-neighbor-relatedness-histograms/same_location_era_plate_neighbor_relatedness_histograms.png) |
| Which individuals accumulate multiple screening signals? | [Preferred evidence synthesis](TODO-12-location-era-integrated/README.md) | Candidate evidence tables |
| Does background relatedness differ between historical and contemporary samples? | [Historical/contemporary analysis](TODO-13/README.md) | [Relatedness by location](TODO-13/historical_contemporary_relatedness_by_location.png) |

## Core relatedness data

| Directory | Contents |
|---|---|
| [`relatedness/`](relatedness/) | Master specimen metadata and named NGSremix pairwise relatedness/kinship estimates. See the [directory README](relatedness/README.md). |

## Preferred analyses and pooled sensitivities

| Task | Friendly name | Preferred output | Pooled sensitivity |
|---|---|---|---|
| 03 | Tissue-subsampling order | [`TODO-03-location-era-stratified/`](TODO-03-location-era-stratified/) | [`TODO-03/`](TODO-03/) |
| 04 | Extraction order | [`TODO-04-location-era-stratified/`](TODO-04-location-era-stratified/) | [`TODO-04/`](TODO-04/) |
| 04/05 extension | Tube-stuffer extraction-plate layout | [`TODO-04-plate-effect/`](TODO-04-plate-effect/) | — |
| 05 | Extraction-plate adjacency | [`TODO-05-location-era-stratified/`](TODO-05-location-era-stratified/) | [`TODO-05/`](TODO-05/) |
| 06 | Library-plate adjacency | [`TODO-06-location-era-stratified/`](TODO-06-location-era-stratified/) | [`TODO-06/`](TODO-06/) |
| 07 | Dilution-plate adjacency | [`TODO-07/`](TODO-07/) | — |
| 12 | Integrated evidence synthesis | [`TODO-12-location-era-integrated/`](TODO-12-location-era-integrated/) | [`TODO-12/`](TODO-12/) |

The integrated task 12 synthesis prioritizes 272 of 278 individuals. This near-universal rate indicates limited screening specificity and is not an estimate of contamination prevalence.

## Integrity checks

| Task | Check | Output guide |
|---|---|---|
| 08 | i5+i7 index-pair integrity | [`TODO-08/README.md`](TODO-08/README.md) |
| 09 | Sequencing-name integrity | [`TODO-09/README.md`](TODO-09/README.md) |
| 10 | Decode-file integrity | [`TODO-10/README.md`](TODO-10/README.md) |
| 11 | GenErode symlink integrity | [`TODO-11/README.md`](TODO-11/README.md) |

## Biological context and supporting displays

| Output | Purpose |
|---|---|
| [`TODO-13/`](TODO-13/) | Historical-versus-contemporary background-relatedness comparison with location, ancestry, and pair-dependence controls. |
| [`plate-neighbor-relatedness-histograms/`](plate-neighbor-relatedness-histograms/) | Descriptive comparison of neighboring-pair relatedness distributions across extraction, library, and dilution plates. |
