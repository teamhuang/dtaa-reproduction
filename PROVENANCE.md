# Source provenance

Inputs originate from the author-supplied manuscript v12 / supplement v11
analysis package reviewed on 2026-12-08. `data/source_manifest.json` records
SHA256 hashes. Original source files in the author's workspace were preserved.
The repository contains archived classifications, literature records and public
dataset-derived audit outputs; it does not contain raw patient-level cohort
files or the complete waveform/transcriptomic matrices.

## Rating-form naming correction

The five released `form_R01.csv` through `form_R05.csv` are byte-identical to
copies bearing the prefix `simulated_review_form` in a separate supplied folder.
On 2026-12-08 the author explicitly clarified that these are human-completed
forms and that the earlier filenames were incorrect. The forms are retained
unchanged under neutral identifiers. The author indicated that original
collection records would be explained; those records were not available during
this computational review. Recruitment, collection dates, independence,
blinding and pre-rating reference freezing are author-reported study-design
facts, not facts established by the statistical outputs.

## Dates and verification

The eleven 2026-issue literature records have 2025 electronic publication dates
in PubMed metadata fetched on 2026-12-08. The compact date extraction is provided
in `data/pubmed_date_check.json`; each PMID links to its authoritative record at
`https://pubmed.ncbi.nlm.nih.gov/<PMID>/`. The era summary preserves issue years.

The files under `verification/` are new calculations from archived inputs.
Historical aggregate outputs under `data/historical/` remain unchanged and are
not newly reproduced empirical experiments. Source SHA256 checks establish file
identity only; they do not establish the scientific validity of an annotation.
