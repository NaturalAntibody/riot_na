# C domain alignment and numbering: state and hand-over (temporary README)

Branch `multidomain_alignement`, all work committed locally, **nothing pushed**. Last commits (newest first):
`ab1e04d` profile HMMs for C domains, `3f81aa7` default gap penalties, `d8d2e4e` iterative aligner default + EU/Kabat per
domain, `f39c3b5` API/CLI/numbering/tests, `483a0e2` README IMGT note, `3a77b47` aligners + imgt_db.
Full suite: 7554 passed. The other docs are
`c_domain_alignment/PLAN.md` (plan + TODO) and `c_domain_alignment/implementation.md` (§1-§12, details, measurements); this file lives in tracked `docs/`.

## 1. What exists

Goal: V and **every** C domain (CH1, CH2, CH3, CL, ...) are found and aligned separately; output = segments for V and for
each C domain, which also handles CrossMab and other non-standard therapeutic architectures.

| Piece | Where |
|---|---|
| IMGT germline records, unchanged (`human`, `mouse`, `alpaca`; `aa/`, `nt/`) | `riot_na/databases/imgt_db/` (IMGT release 202649-7); README states IMGT licence/citation |
| Deduplicated domain targets (`id species locus label names sequence gapped`; human 115, mouse 86, alpaca 21) | `imgt_db/<species>/c_domains.tsv`, built by `notebooks/data_processing/imgt_c_domains.py` |
| Aligner A, **iterative** (best hit -> mask -> recurse on left/right remainders) = default | `riot_na/alignment/c_domain_aligner.py` `CDomainAligner` |
| Aligner B, **segment prefilter** (diagonal / segment prefiltering) | same file, `CDomainSegmentAligner` |
| Params | `riot_na/alignment/params.py`: `c_domain_aa`, `segment_c_domain_aa` |
| Segments/entries | `riot_na/api/c_domain_entries.py`, `riot_na/api/multidomain_riot_numbering.py` |
| Numbering per domain | `riot_na/schemes/c_domain_numbering.py` (`CDomainNumberer`) |
| Profile HMMs for C domains | `riot_na/schemes/profile/c_domain_model.py`, rows in `imgt_db/c_domain_profile_rows.tsv` |
| Tests | `tests/test_c_domains.py` (66 tests) |

## 2. How to use

### Python
```python
from riot_na import get_or_create_multidomain_riot_aa, CDomainAlignerType   # get_or_create_* are cached; args must be hashable
from riot_na.data.model import Scheme, CScheme

riot = get_or_create_multidomain_riot_aa()                       # iterative aligner, SSW numbering
riot = get_or_create_multidomain_riot_aa(c_domain_aligner=CDomainAlignerType.SEGMENT)   # variant B
riot = get_or_create_multidomain_riot_aa(c_domain_aligner=None)  # legacy: whole C gene on the V alignment
riot = get_or_create_multidomain_riot_aa(scheme_numbering_engine="profile")   # HMM numbering (V and IMGT C domains)
entries = riot.run_on_sequence("name", seq, Scheme.IMGT, c_scheme=CScheme.IMGT)   # or EU / KABAT
for e in entries:                       # sorted by segment_start; V and C partition the query
    e.domain_type                       # "V" or "C"
    e.c_domain                          # "CH1", "CH2", "H-CH2", "CH3-CHS", "C-REGION", ... (C entries)
    e.c_call                            # genes common to the domain targets (names joined by ",")
    e.c_scheme_residue_mapping, e.c_positional_scheme_mapping   # numbering (positions relative to the entry sequence)
```
`c_domain_aligner` is accepted by `create_*`/`get_or_create_multidomain_riot_aa` and `run_on_file_mp` (after the existing
args). `c_genes_organism=Organism.X` forces the species whose domain targets are used (default: species of the V alignment
/ `DEFAULT_SPECIES`).

### CLI
```bash
riot_na -f in.fasta --input-type aa --multiple-domains true --c-scheme imgt                 # iterative (default)
riot_na ... --c-domain-aligner segment        # variant B
riot_na ... --c-domain-aligner none           # legacy whole-gene C alignment
riot_na ... --scheme-numbering-engine profile # HMM numbering
```
`--c-domain-aligner iterative|segment` outside `--multiple-domains` + AA input is an error.

### Parameters of the C domain aligners (`DEFAULT_ALIGNER_PARAMS`)
```python
from riot_na.alignment.params import DEFAULT_ALIGNER_PARAMS as P
p = P.with_param("c_domain_aa.thresholds.min_seq_identity", 0.6)       # iterative: identity filter
p = p.with_param("c_domain_aa.prefiltering.kmer_size", 4)
p = p.with_param("segment_c_domain_aa.prefiltering.min_segment_length", 40)   # variant B
riot = get_or_create_multidomain_riot_aa(params=p)
```
Current values: both copy the `c_aa` thresholds (E-value 4e-12, length 4, identity 0.8, `min_internal_alignment_length` 50;
k-mer 3, distance 3, top_n 5, modulo 2); segment variant: `min_prefiltering_coverage` 30, `min_segment_length` 50.
SSW scoring is the default (gap open 11 / extend 1, no override any more; an earlier gap-extend 5 was removed because it
changed no result on 2256 therapeutics and hurt numbering of divergent domains).
Thresholds are E-values from bit scores: changing scoring means recalibrating them (Gumbel parameters in
`riot_na/data/gumbel_params.json`; ALP cannot compute them for very low gap penalties).

### Profile HMM (C domains) parameters
`C_DOMAIN_PARAMS` in `c_domain_model.py` (a `ProfileParams`, extended with `flank_cost`, `prior_lead`,
`max_insert_extension` in `riot_na/schemes/profile/params.py`):

| Param | Value | Meaning |
|---|---|---|
| `emission_strength` | 4 | weak emissions; the default 40 makes truncated/empty alignments of divergent isotypes cheaper than full ones |
| `transition_strength` | 20 | |
| `prior_dd` | 0.1 | |
| `truncation_cost_per_position` / `truncated_end_cost` | 3 / 20 | cost of starting after position 1 / ending before 95 |
| `flank_cost` | 1.0 | nats per free N-flank residue before the domain (0 = free) |
| `prior_lead` | 0.05 | prior weight of 0..8 IMGT 1.x leading insertions |
| `max_insert_extension` | 0.2 | cap of insertion-extend probability (stops a long hinge being absorbed as insertion) |

Rebuild after changing `c_domains.tsv` or parameters that shape the rows:
`poetry run python -m notebooks.data_processing.c_domain_profiles` (rewrites `c_domain_profile_rows.tsv`; without that file the
model falls back to the 10 reference germline rows only, which is clearly worse for divergent isotypes: C23&C104 0.85).
Models can be evaluated with `viterbi(c_domain_models()[domain], query)` + `residue_mapping_of`; scratch evaluation scripts
used for tuning are not in the repo.

## 3. Behaviour to know

- Segments partition the query. V segment ends with the J alignment when a C domain starts inside it (V and C may overlap by
  ~2 residues at J/C); C segment starts where the preceding V segment/C alignment ends (hinge/linker belongs to the *following*
  domain); leading C domain starts at residue 1; last C domain of a run extends to the next V segment.
- V entries carry no C fields in this mode (`align_c=False`).
- C entry fields: alignment of the domain to its target (`c_*_aa`), `domain_type`, `c_domain`.
- Iterative (A) vs segment (B) agree on 2254/2256 therapeutics; A is more sensitive and has exact ends. B is ~40% faster,
  but clips ends, misses truncated CH2 (andecaliximab), fragments CH3 with a 20-residue insertion, merges duplicated CH2
  (abituzumab); its segment settings are borrowed from V (§11 of implementation.md).
- Numbering SSW way: domain aligned to a human reference domain slice (IGHG1 CH1/H-CH2/CH2/CH3, IGKC, IGLC1; CH3-CHS/CH4/CH4-CHS
  use CH3) and placed with the whole-gene scheme mapping -> works for IMGT, EU, Kabat, **human only**. Equals whole-gene
  numbering for IGHG1-4/IGKC/IGLC1-3 (<= 3 residues differ: IGHG2 hinge-adjacent 1.3-1.5, IGHG4 CH3_125).
- Numbering HMM way: IMGT scheme only; every species/isotype; window = segment, residues before the domain are flank.
  A domain whose conserved cysteines IMGT 23 and 104 are not numbered as such gets **no** numbering.

## 4. Caveats and limitations

1. **Amino acid flow only.** Nucleotide (`imgt_db/*/nt`) C domain alignment is not done (PLAN.md TODO); NT input in
   multidomain mode still uses the old path.
2. **Thresholds not recalibrated.** `c_domain_aa`/`segment_c_domain_aa` copy `c_aa` values. Use `python -m scripts.thresholds`
   (gitignored tooling, candidate parquets may predate current params; recollect).
3. **Targets skipped on purpose:** hinge (except where a domain target contains it, `H-CH2`), CHS, M1/M2 membrane exons. Hinges
   are therefore not aligned/numbered; they appear only inside the following domain's segment. IGHE membrane exon open.
4. **Identical genes share one target** (names list); `c_call` is the names common to the domain targets, joined by `,`
   (the id separator is `|` which prefiltering splits on; hence `GeneAA.names`). Isoform consistency across domains
   (e.g. CH1 says IGHG1, CH3 says IGHG3) is not checked/reported.
5. **Numbering of C domains is human only for SSW/EU/Kabat**; mouse and alpaca have no whole-gene mapping, so only the profile
   engine (IMGT) numbers them. EU/Kabat are not available through the profile engine, and EU/Kabat are defined on human
   sequences only (a mouse/alpaca mapping could only be derived from a human reference, approximately).
   The IMGT numbering of every target (all species) IS available: the `gapped` column, decoded by
   `riot_na/schemes/imgt_gapped.py` (implementation.md §13). It is used as HMM training data and as ground truth.
6. **Divergent isotype ends (SSW):** coverage lower for IGHE CH2 (67/107), IGHD CH3 (69/108), IGHM CH2 (94/112); over 115 human
   targets: numbered 0.95, C23 0.93, C104 0.92. Profile engine: 0.95-0.99.
7. **HMM rows = IMGT gapped numbering of the targets** (CH1 49, CH2 57, CH3 75, CL 19 unique rows). Residue label agreement with
   IMGT: in-sample 0.998 (human) / 0.997 (mouse) / 0.951 (alpaca); leave-one-species-out 0.983 / 0.950 / 0.939 (tested in
   `tests/test_c_domains.py`, > 0.9). Earlier coverage and C23&C104 numbers were misleading (the first self-trained model agreed
   with IMGT for only 0.88-0.93 of residues). Records that are partial or lack a conserved cysteine are not used for training;
   the CHS tail (129+) and hinge residues of IGHA/IGHD H-CH2 are not modelled. Alpaca is the weakest (21 targets).
8. **HMM tuning is empirical** (sweeps over emission strength, truncation costs, pseudocounts on domain targets >= 90 aa).
   `flank_cost` 1.0 and `max_insert_extension` 0.2 were set to fix IGHG3 (62 aa hinge) and leading insertions; other long
   linkers/repeats resembling a domain start may still be mis-absorbed. No insert state after position 1 by design.
9. **HMM windows:** the model needs the window passed by the API (segment). Calling `CDomainNumberer.number` with only the aligned
   part works for the SSW path; for the profile path it is also fine but loses the IMGT 1.x leading insertions if the window is
   cut at the alignment start (local alignments often leave out the first CH1 residues; the API segment includes them).
10. **Not numbered by HMM:** CH4/CH3-CHS/CH4-CHS use the CH3 model, H-CH2 the CH2 model; CH3 positions 129/130 (IMGT, 97 positions
    for CH3) are not modelled (95 positions), so the end of CH3 beyond 128 is not numbered. Domain types of other species with
    other architectures (e.g. alpaca hinge-less CH1, mouse IGHD/IGHE variants) are covered only as far as the targets expand.
11. **Legacy mode** (`c_domain_aligner=None`) still exists and is used by `tests/test_multidomain_alignment.py`,
    `tests/test_c_numbering.py` and `tests/regression/multidomain_baseline.py` (they pass `None` / `--c-domain-aligner none`).
12. Species without C genes get no C call in legacy mode; in domain mode the targets of the species chosen are used.
    `c_genes_organism` other than the V species prints a warning (identity filter 80%).
13. **Therapeutics tests** need `data/therapeutics.csv` (gitignored) and skip without it. Set 1: all 2256 molecules (segments
    partition the query, > 99% gene agreement of the first domain with old c_call, compared on gene prefix); set 2: 8 hand-checked
    non-standard molecules + all non-standard with both aligners. The old baseline is not an oracle.
14. **Speed** of the iterative aligner on long multi-domain sequences and of the Viterbi (numpy, ~110 positions per domain) not
    measured/optimised; packaging of `c_domain_profile_rows.tsv` and `imgt_db` in the wheel (pyproject include) not checked.
15. **Not pushed / not reviewed.** No PR yet; commit history is local; pre-commit hooks pass (isort/black/pylint/flake8/mypy,
    commitizen). Commits need `Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>` per our convention; never `--no-verify`.

## 5. Suggested next steps (PLAN.md TODO order)

1. Recalibrate thresholds for the domain aligners.
2. Nucleotide flow on `imgt_db/*/nt`.
3. Hinge / CHS / M1-M2 targets and isoform consistency; IGHE membrane exon.
4. Held-out validation of the HMM (leave-one-species/gene out), add CH3 positions 129/130, consider EU/Kabat via the HMM.
5. Speed check and packaging of data files; then PR.

## 6. Quick commands

```bash
poetry run pytest tests/test_c_domains.py -p no:icdiff --color=no -q     # ~90 s; 'profile' tests ~1 s: -k profile
poetry run pytest                                                         # full suite (~100 s)
poetry run pre-commit run --all-files
poetry run python -m notebooks.data_processing.imgt_c_domains            # rebuild c_domains.tsv
poetry run python -m notebooks.data_processing.c_domain_profiles         # rebuild HMM rows from the gapped strings (after c_domains.tsv)
python c_domain_alignment/compare_therapeutics.py                         # A vs B on therapeutics (writes .tsv next to it)
```
