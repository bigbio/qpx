# QPX Data Model

This page is the **conceptual map** of QPX. It defines every core term once, shows
how the views relate through explicit join keys, and traces how a single
measurement flows from a raw file to a protein-group quantity. Read it before the
individual view pages — those give field-by-field detail, this gives the shape of
the whole.

!!! abstract "Why this page exists"
    The relationships between channels, labels, `grouped_runs`, fractions, protein
    groups, features, and samples are easy to misread, and a structural bug once
    slipped through because they were not written down clearly. Everything here is
    verifiable against the YAML schemas in `qpx/core/data/schemas/`.

## Vocabulary

Define these once; the rest of the spec uses them consistently.

| Term | Definition | Lives in |
|------|------------|----------|
| **run** | One MS acquisition — one raw file that was measured on the instrument. One row per run. | `run.parquet` (PK `run_file_name`) |
| **run_file_name** | The raw data file name **without extension** (e.g. `S1_Frontal_1`). The universal join key from the identification/quantification views back to `run`. | `run`, `feature`, `psm`, `mz` |
| **run_accession** | Run identifier. Converters write the run file stem, not the SDRF **assay name**. | `run.run_accession` |
| **sample** | A biological specimen (= SDRF **source name**). One row per sample. | `sample.parquet` (PK `sample_accession`) |
| **source name** | SDRF term for the biological sample; becomes `sample_accession`. | SDRF → `sample` |
| **channel** | A physically distinguishable measurement track within one run. LFQ has one channel; TMT-10plex has ten reporter-ion channels; plexDIA has one per plex label. | concept |
| **label** | The **canonical name of a channel** (`LFQ`, `TMT126`, `ITRAQ114`, …). This is the string that ties a quantity to a sample. For LFQ there is exactly one label, `"LFQ"`. For TMT/iTRAQ/plexDIA each channel is a distinct label mapping to a distinct sample. | `run.samples[].label`, `feature.intensities[].label`, `pg.label` |
| **fraction** | A fractionated portion of one sample. Fractions of one sample share the same (source, biological replicate, technical replicate) and differ **only** in `run.fraction`. Each fraction is a separate run/raw file. | `run.fraction` |
| **grouped_runs** | The **set of raw files aggregated into one quantification unit** — the fractions of one sample+channel context, aggregated together. `list<string>` of `run_file_name`. Single-element for unfractionated or DIA data. | `pg.grouped_runs` |
| **quantification unit** | The thing a protein quantity is measured *over*: one `grouped_runs` set. A protein abundance exists per quantification unit, **not** per single raw file, because a protein quantity only emerges after aggregating its peptides across the sample's fractions. | `pg` (one row per `(pg_accessions, grouped_runs, label)`) |
| **peptidoform** | Peptide sequence + modifications in ProForma notation. The identity thread linking PSM ↔ feature ↔ pepmap. | `psm`, `feature`, `pepmap` |
| **entity ID** | Mandatory opaque primary key for a PSM, Feature, or protein-group row: `psm_id`, `feature_id`, or `pg_id`. It may be supplied by the producer or derived by QPX from the file's footer-declared `identity_composite`. | `psm`, `feature`, `pg` |
| **anchor_protein** | The representative (leading) protein of a protein group. On `feature` it is an annotation used for semantic protein mapping; the Feature-to-PG association is a **computed softlink** (`Dataset.link_feature_pg()`), not a persisted column. On `pg` it is descriptive; full `pg_accessions` membership participates in the default identity composite. | `feature`, `pg` |
| **intensities** | Primary/raw abundance measurements. On **feature** a `list<{label, intensity}>` (one element per channel). On **pg** it is **flattened** to a scalar `label` + `intensity`, one row per label. | `feature.intensities`, `pg.label`/`pg.intensity` |
| **additional_intensities** | Derived values (normalized, LFQ, iBAQ, MaxLFQ) read from upstream output, or added later under their own name with a provenance step ([Derived quantities](intensities.md#derived-quantities)). | `feature`, `pg` |

!!! warning "label is per-channel, grouped_runs is per-quantification-unit — they are orthogonal"
    A quantity is pinned by **both** a `grouped_runs` set (which fractions were
    aggregated) **and** a `label` (which channel/sample). In LFQ the label is
    always `"LFQ"` and sample separation lives entirely in `grouped_runs` (each
    sample is its own fraction-aggregation set); in TMT one `grouped_runs` carries
    *N* labels, one per reporter channel. Never collapse the two.

## The four core views and the measurement flow

A measurement flows from spectrum to protein quantity through four views:

```mermaid
graph LR
    RAW["raw file<br/>(run)"] --> PSM["PSM<br/>identification<br/>per spectrum"]
    PSM --> FEAT["feature<br/>quantified peak<br/>per run"]
    FEAT --> PG["pg<br/>quantity per<br/>quantification unit"]

    style RAW fill:#e1f5fe
    style PSM fill:#e8f5e9
    style FEAT fill:#e8f5e9
    style PG fill:#fff3e0
```

- **run** — one raw file was acquired on the instrument.
- **PSM** — a search engine matched a single MS/MS spectrum (one `scan`) to a
  peptidoform. PK `psm_id`; schema-default identity composite
  `[run_file_name, scan, peptidoform, charge]`. Primarily DDA.
- **feature** — one quantified chromatographic peak: a peptidoform+charge in one
  run, with an intensity per channel. PK `feature_id`; schema-default identity
  composite `[peptidoform, charge, run_file_name, rt]`, which converters may
  override for their producer's Feature entity. Covers DDA **and** DIA.
- **pg** — a protein group quantified over one **quantification unit**
  (`grouped_runs`) for one **label**. PK `pg_id`; schema-default identity
  composite `[pg_accessions, grouped_runs, label]`. There is **one row per
  label** (flattened since QPX 1.1).

!!! note "Granularity shifts at each step"
    PSM is **per spectrum**; feature is **per upstream Feature entity**; pg is
    **per quantification unit per label**. Their primary keys are the mandatory
    opaque ID columns. The footer-declared identity composite records the
    producer properties used when QPX derives an ID.

## Entity-relationship diagram

Keys and foreign keys between the views. `sample_channel` is the associative
element `run.samples[]` — it is the pivot that resolves a `(file, label)` pair to a
`sample_accession`.

```mermaid
erDiagram
    SAMPLE ||--o{ SAMPLE_CHANNEL : "sample_accession (FK)"
    RUN ||--|{ SAMPLE_CHANNEL : "run.samples[]"
    RUN ||--o{ PSM : "run_file_name"
    RUN ||--o{ PRSM : "run_file_name"
    RUN ||--o{ FEATURE : "run_file_name"
    RUN ||--o{ MZ : "run_file_name"
    PG }o--|{ RUN : "grouped_runs[] contains run_file_name"
    PROTEOFORM_COMPOSITION }o--|{ RUN : "grouped_runs[] contains run_file_name"
    PRSM }o--o| PROTEOFORM_COMPOSITION : "proteoform_composition_id (FK)"
    FEATURE }o--o{ PG : "softlink: canonical(pg_accessions)+run+label"
    PEPMAP ||--o{ PSM : "peptidoform"
    PEPMAP ||--o{ FEATURE : "peptidoform"
    PSM }o--o| FEATURE : "psm.feature_id FK (psm_ids = computed inverse)"
    MZ }o--o{ PSM : "run_file_name+scan"

    SAMPLE {
        string sample_accession PK
        string organism
        string organism_part
    }
    RUN {
        string run_file_name PK
        string run_accession
        string fraction
        list samples "sample_channel[]"
    }
    SAMPLE_CHANNEL {
        string sample_accession FK
        string label
        int biological_replicate
        int technical_replicate
    }
    PSM {
        int64 psm_id PK
        int64 feature_id FK
        string peptidoform
        int charge
        string run_file_name
        list scan
    }
    FEATURE {
        int64 feature_id PK
        list psm_ids "optional producer hardlink"
        list pg_ids "optional producer hardlink"
        string peptidoform
        int charge
        string run_file_name
        float rt
        string anchor_protein
        list intensities "list of label+intensity"
    }
    PG {
        int64 pg_id PK
        list pg_accessions
        string anchor_protein
        list grouped_runs
        string label
        float intensity
    }
    PEPMAP {
        string peptidoform PK
        list pg_accessions
        bool is_unique
    }
    MZ {
        string id PK
        string run_file_name
        int scan
    }
```

The join keys, spelled out:

| From | To | Join predicate |
|------|----|----------------|
| `feature` | `pg` | A **computed softlink** (`Dataset.link_feature_pg()`, bigbio/qpx#269), not a persisted column: `canonical(feature.pg_accessions) = canonical(pg.pg_accessions)` (order-independent set) **AND** `feature.run_file_name ∈ pg.grouped_runs` **AND** a label in `feature.intensities` `IS NOT DISTINCT FROM pg.label` (label-aware, so no over-linking to a channel the feature lacks). `pg_id` is read from the matched pg row. No match = identified but not quantified in that channel/fraction. `feature.pg_ids` is an optional producer hardlink (`unnest(feature.pg_ids) = pg.pg_id` when a producer supplies it); qpx converters do not materialize it. Do **not** fall back to `anchor_protein`, which is not unique across groups that share a leading protein (see pg.md → *Protein group semantics*). |
| `feature` / `psm` / `mz` / `pg` | `run` | `run_file_name = run.run_file_name` (for pg: any file in `grouped_runs`). When the run view is present, validation reports a `run_file_name` or `grouped_runs` value that names no run as an error. |
| `(file, label)` | `sample` | unnest `run.samples[]`, match `label`, take `sample_accession`; then `sample.sample_accession` |
| `psm` ↔ `feature` | — | `psm.feature_id` is the **authoritative** (optional) foreign key: `psm.feature_id = feature.feature_id` (null when a producer does not assign one). Its inverse, `feature.psm_ids`, is a **computed softlink** (`Dataset.link_feature_psm()`, bigbio/qpx#267) — the `(feature_id, psm_id)` pairs from `psm` where `feature_id IS NOT NULL`, grouped by `feature_id`; qpx does not materialize it. `feature.psm_ids` is an optional producer hardlink (`psm.psm_id ∈ feature.psm_ids` when a producer supplies it). When explicit references are absent, shared identification fields can be used for semantic matching but are not a guaranteed row-level link. |
| `psm` / `feature` | `pepmap` | shared `peptidoform` |
| `site` / `proteoform` | `pg` | optional producer hardlink `pg_id = pg.pg_id`, checked by strict validation (a proteoform links to the pg row of its label and runs, a site to the null-label row of its runs) |
| `site` / `proteoform` | `psm` | optional producer hardlink `best_psm_id = psm.psm_id`, checked by strict validation when the psm view is present |
| `prsm` | `proteoform_composition` | `prsm.proteoform_composition_id = proteoform_composition.proteoform_composition_id` (top-down): the id is derived from the proteoform's composition and its quantification unit (`grouped_runs`, `label`), so localisation ranges do not break the link and a PrSM links to the row of its own run and label; checked by strict validation when both views are present. Null when the spectrum leaves a terminus undetermined. |
| `prsm` / `proteoform_composition` | `run` | `run_file_name = run.run_file_name` (for a top-down proteoform: any file in `grouped_runs`) |
| `mz` ↔ `psm`/`feature` | — | `run_file_name + scan` |

## Quantification units: fractions → one grouped_runs → one quantity per label

A protein quantity is **not** per raw file. Peptides of one sample are spread
across its fractions, so a protein abundance only exists once those fractions are
aggregated. That aggregated set of raw files is `grouped_runs`, and the pg view
keys on it.

### Label-free, fractionated sample

Three fractions of one sample are three separate runs, aggregated into one
quantification unit that yields one pg row per protein (label `"LFQ"`):

```mermaid
graph TD
    F1["run F1<br/>fraction 1"] --> GR["grouped_runs<br/>[F1, F2, F3]<br/><i>one quantification unit</i>"]
    F2["run F2<br/>fraction 2"] --> GR
    F3["run F3<br/>fraction 3"] --> GR
    GR --> ROW["pg row<br/>anchor_protein=P12345<br/>label=LFQ<br/>intensity=..."]

    style GR fill:#fff3e0
    style ROW fill:#fff3e0
```

- `feature` rows still live in F1, F2, F3 individually (feature is per run).
- Their protein rolls up to **one** `pg` row keyed by `grouped_runs=[F1,F2,F3]`.
- The single member file used to reach `run` for sample resolution can be **any**
  file in `grouped_runs` — they all belong to the same sample+replicate context.

### TMT: one run/grouped_runs, N channel labels, N samples

For an unfractionated TMT run, `grouped_runs` is a single element but the run
carries *N* reporter channels. Each channel is a distinct **label** → a distinct
**sample**, so one protein produces *N* pg rows (one per label):

```mermaid
graph TD
    R["run R (TMT-10plex)<br/>grouped_runs=[R]"] --> L1["label TMT126"]
    R --> L2["label TMT127N"]
    R --> LN["label ... TMT131"]
    L1 --> S1["Sample_01"]
    L2 --> S2["Sample_02"]
    LN --> SN["Sample_10"]
    L1 --> P1["pg row (P12345, [R], TMT126)"]
    L2 --> P2["pg row (P12345, [R], TMT127N)"]
    LN --> PN["pg row (P12345, [R], TMT131)"]

    style R fill:#e1f5fe
```

!!! note "Fractionated TMT combines both"
    Fractionated TMT has `grouped_runs` with several files **and** N labels: one
    pg row per `(pg_accessions, grouped_runs, label)` — the fractions collapse
    into the set, the channels stay as separate rows.

## Label / channel → sample resolution

The canonical channel name (`label`) is what maps a quantity to a biological
sample. Resolution always goes through `run.samples[]`:

```mermaid
graph LR
    Q["quantity<br/>(file, label)<br/>file ∈ grouped_runs<br/>or feature.run_file_name"] --> RS["run.samples[]<br/>where sample_channel.label = label"]
    RS --> SA["sample_accession"]
    SA --> SAMPLE["sample.parquet row<br/>organism, tissue, disease, ..."]

    style RS fill:#f3e5f5
    style SAMPLE fill:#f3e5f5
```

The invariant that keeps this sound:

!!! warning "labels must match across views"
    `run.samples[].label` is the **canonical** channel name. It MUST match
    `feature.intensities[].label` and `pg.label` exactly. A quantity whose `label`
    has no matching `sample_channel` in the run cannot be resolved to a sample.
    This holds for a run with a single sample too: the feature → pg softlink
    matches labels exactly. A feature row lists each label at most once.
    Validation reports a feature or pg label that matches no sample of its runs,
    or several, and a label repeated within a feature row, as errors.

Worked example (flatten the run samples, match the label):

```sql
-- protein abundance per sample, from the flattened pg + run
WITH run_samples AS (
    SELECT run_file_name, s.sample_accession, s.label
    FROM (SELECT run_file_name, UNNEST(samples) AS s FROM 'PXD.run.parquet')
),
unit_samples AS (              -- each quantification unit resolved once
    SELECT DISTINCT u.grouped_runs, rs.sample_accession, rs.label
    FROM (
        SELECT grouped_runs, UNNEST(grouped_runs) AS run_file_name
        FROM (SELECT DISTINCT grouped_runs FROM 'PXD.pg.parquet')
    ) u
    JOIN run_samples rs USING (run_file_name)
)
SELECT pg.anchor_protein   AS protein_accession,
       us.sample_accession,
       pg.label,
       pg.intensity        AS abundance
FROM 'PXD.pg.parquet' pg
JOIN unit_samples us
  ON us.grouped_runs = pg.grouped_runs
 AND us.label = pg.label;      -- flattened: scalar pg.label, no intensities list
```

`DISTINCT` is required because several member runs can be fractions of the same
sample; the quantity is already aggregated across those fractions and must be
returned once per sample and label. Resolving each distinct `grouped_runs` set
once, instead of joining every pg row to every member run and every channel,
keeps the query linear in the number of pg rows. On 1.28 million synthetic
TMT16 pg rows (8 plexes of 3 or 12 fractions), the per-row form ran out of
memory under a 3–4 GB limit, while the query above returned them in about a
second.

## Where each concept lives (cheat sheet)

| Concept | Column(s) | View |
|---------|-----------|------|
| Raw file identity | `run_file_name` | run / feature / psm / prsm / mz |
| Quantification unit | `grouped_runs` (`list<string>`) | pg, proteoform_composition |
| Channel / label | `label` | run.samples[], feature.intensities[], pg, prsm, proteoform_composition |
| Primary intensity | `intensities` (list) / `intensity` (scalar) | feature / pg / prsm / proteoform_composition |
| Derived intensity | `additional_intensities` | feature, pg |
| Sample link | `run.samples[].sample_accession` → `sample.sample_accession` | run → sample |
| Fraction | `run.fraction` | run |
| Peptide identity | `peptidoform` (plus `charge` for PSM and feature) | psm, feature, pepmap |
| Protein representative | `anchor_protein` | feature, pg |
| Row identity | `psm_id` / `feature_id` / `pg_id` | psm / feature / pg |
| Top-down row identity | `prsm_id` / `proteoform_composition_id` | prsm / proteoform_composition |
| Explicit cross-reference | `psm.feature_id` (authoritative, persisted); `feature.psm_ids`, `feature.pg_ids` (optional producer hardlinks) | psm ↔ feature |
| Top-down cross-reference | `prsm.proteoform_composition_id`, resolved within the PrSM's run and label | prsm → proteoform_composition |
| Computed cross-reference | `Dataset.link_feature_psm()`, `Dataset.link_feature_pg()` softlinks | psm ↔ feature, feature → pg |

## Required, nullable and optional columns

The **Required** column of each view's field table says whether a column must be in the file:

- **yes** and **no**: the column must be present. A *no* column may hold nulls; a *yes* column may hold nulls only when its type lists `null`.
- **optional**: the column may be left out of the file. When it is present, its values may be null.

In the YAML schemas, `required: true` marks *yes* and `optional: true` marks *optional*; a field with neither is *no*. `qpxc validate` reports a missing *yes* or *no* column as an error and accepts a file without an *optional* column.

A numeric field may declare `minimum` and/or `maximum`, also on a field of a struct type (the `intensity` of each `intensities` entry). Values outside the range, NaN and infinite values are invalid; null is a missing value and is always in range.

The fields of a struct type follow the same rule: a field that `types.yaml` does not mark `nullable: true` must not be null inside a non-null struct (for example the `cv_value` of a `cv_params` entry).

## Related pages

- [PSM View](psm.md) — spectrum-level identifications.
- [Feature View](feature.md) — quantified peaks per run.
- [Protein Group View](pg.md) — flattened per-quantification-unit quantities.
- [Run Metadata](run.md) — runs, channels, fractions, `samples[]`.
- [Sample Metadata](sample.md) — biological samples.
- [Intensities](intensities.md) — primary vs additional intensity structures.
- [Peptide-Protein Map](pepmap.md) — deduplicated peptidoform → protein mapping.
- [Modification Sites](site.md) — protein modification-site claims with a q-value, the probability that the residue is modified and the evidence fraction of each candidate modification.
- [Fragments](fragment.md) — fragment-level quantities of DIA features.
- [Proteins](protein.md) — name, organism and sequence of each protein the dataset names.
- [Proteoforms](proteoform.md) — canonical, isoform, variant and chain members of protein families.
- [PrSM](prsm.md) — top-down proteoform-spectrum matches.
- [Top-Down Proteoforms](proteoform-composition.md) — intact proteoforms quantified per run and label.
- [API Views](views.md) — on-demand summaries derived by joining these views.
- [Versioning](versioning.md) — the 1.1 flatten + primary-key changelog.
