# RIOT - Rapid Immunoglobulin Overview Tool

Have some raw antibody sequences? Find matching germlines, perform numbering and get results in a familiar AIRR format!

RIOT supports both nucleotide and amino acid sequences as well as all major schemes: KABAT, CHOTHIA, MARTIN and IMGT.

<details>
  <summary>MOTIVATION</summary>

Antibodies are a cornerstone of the immune system, playing a pivotal role in identifying and neutralizing infections caused by bacteria, viruses, and other pathogens. Understanding their structure, function, can provide insights into both the body's natural defenses and the principles behind many therapeutic interventions, including vaccines and antibody-based drugs. The analysis and annotation of antibody sequences, including the identification of variable, diversity, joining, and constant genes, as well as the delineation of framework regions and complementarity determining regions, are essential for understanding their structure and function. Currently analyzing large volumes of antibody sequences for is routine in antibody discovery, requiring fast and accurate tools. While there are existing tools designed for the annotation and numbering of antibody sequences, they often have limitations such as being restricted to either nucleotide or amino acid sequences, reliance on non-uniform germline databases, or slow execution times. Here we present Rapid Immunoglobulin Overview Tool (RIOT), a novel open source solution for antibody numbering that addresses these shortcomings. RIOT handles nucleotide and amino acid sequence processing, comes with a free germline database, and is computationally efficient. We hope the tool will facilitate rapid annotation of antibody sequencing outputs for the benefit of understanding of antibody biology and discovering novel therapeutics.

</details>

## Table of contents
- [Links](#links)
- [Requirements](#requirements)
- [Quickstart](#quickstart)
- [Installation](#installation)
- [Usage](#usage)
  - [CLI](#cli)
  - [API Nucleotides](#api-nucleotides)
  - [API Amino Acids](#api-amino-acids)
  - [Selecting germlines by name](#selecting-germlines-by-name)
  - [Constant region germlines](#constant-region-germlines)
  - [Alignment thresholds](#alignment-thresholds)
  - [Scheme numbering engine](#scheme-numbering-engine)
  - [Constant region numbering](#constant-region-numbering)
  - [Caching](#caching)
  - [Multiprocessing](#multiprocessing)
- [Multidomains support](#multidomains-support)
  - [Migrating from 5.x](#migrating-from-5x)
- [Germline database](#germline-database)
- [Data format](#data-format)
  - [AirrRearrangementNT fields definitions](#airrrearrangementnt-fields-definitions)
  - [AirrRearrangementAA field definitions](#airrrearrangementaa-field-definitions)
- [Examples](#examples)
- [Development](#development)
- [Citing this work](#citing-this-work)

## Links:
- [PyPI](https://pypi.org/project/riot-na/)
- [Source code](https://github.com/NaturalAntibody/riot_na)
- [Collab example](https://colab.research.google.com/drive/1xKO4udsX5gmnY88eDKWsQaUnHsLuFwVA?usp=sharing)

## Requirements
 - Python ^3.10
 - C compiler (reason: `ssw-aligner`); C++17 compiler and CMake to build `alp` (computes the Gumbel parameters of
   non default alignment settings)

## Quickstart
```
> pip install riot-na

> riot_na -s GGGCGTTTTGGCAC...

{
    "sequence_header": "-",
    "sequence": "GGGCGTTTTGGCAC...",
    "numbering_scheme": "imgt",
    "locus": "igh",
    "stop_codon": False,
    "vj_in_frame": True,
    "v_frameshift": False,
    "j_frameshift": False,
    "productive": True,
    "rev_comp": False,
    "complete_vdj": True,
    "v_call": "IGHV1-69*01",
    "d_call": "IGHD3-3*01",
    "j_call": "IGHJ6*02",
    "c_call": "IGHM",
    "v_frame": 0,
    ...
}
```

## Installation

Riot is distributed in prebuild binary wheels for all major platforms. Just run in your chosen virtualenv:

```
pip install riot-na
```

## Usage
### CLI

```
Usage: riot_na [OPTIONS]

Options:
  -f, --input-file PATH           Path to input FASTA file.
  -s, --sequence TEXT             Input sequence.
  -o, --output-file PATH          Path to output CSV file. If not specified,
                                  stdout is used.
  --scheme [KABAT|CHOTHIA|IMGT|MARTIN]
                                  Which numbering scheme should be used: IMGT,
                                  KABAT, CHOTHIA, MARTIN. Default IMGT
  --scheme-numbering-engine [ssw|profile]
                                  Algorithm placing the aligned sequence on
                                  the numbering scheme: ssw (default; local
                                  Smith-Waterman alignment to the scheme
                                  germline, indels mirror the pairwise
                                  alignment) or profile (glocal alignment of
                                  the whole domain to a profile HMM of the
                                  scheme; better generalisation and structural
                                  fidelity, does not trim the sequence ends).
  --c-scheme [eu|kabat|imgt]      Numbering scheme of the constant region: eu,
                                  kabat, imgt. Only human IGHG1-4, IGKC and
                                  IGLC constant regions are numbered, EU
                                  numbering is not defined for IGLC. Default no
                                  constant region numbering.
  --species [HOMO_SAPIENS|MUS_MUSCULUS|CUSTOM]
                                  Which species germline sequences should be
                                  used. Default is all species.
  --c-genes-species [human|mouse|alpaca|custom]
                                  Align constant regions only to C germlines
                                  of this species, whatever the species of
                                  the variable region. Useful e.g. for
                                  humanization analysis. Default is C
                                  germlines of the species of the variable
                                  region (none for mouse).
  --c-domain-aligner [iterative|segment|none]
                                  How constant regions are aligned with
                                  --multiple-domains (amino acid input):
                                  every C domain (CH1, CH2, CH3, CL, ...) is
                                  aligned separately to the IMGT C domain
                                  database and an entry is returned for every
                                  V and C domain. iterative (default): best
                                  domain, mask, repeat; segment: segment
                                  prefiltering; none: one whole C gene per V
                                  domain. Numbering of human C domains with
                                  --c-scheme.
  --input-type [NT|AA]            What kind of sequences are provided on
                                  input. Default is nucleotide sequences.
  -p, --ncpu INTEGER              Number of parallel processes to use. Default
                                  is number of physical cores.
  -e, --extend_alignment BOOLEAN  Include unaligned beginning and end of the query
                                  sequence in numbering. Works for amino acid
                                  and nucleotide sequences. For nucleotides the
                                  extension is done after translation, on the
                                  amino acid alignment.
  --multiple-domains BOOLEAN      Return all domains of multiple domain
                                  proteins.
  --v-gene TEXT                   Align to this exact V germline, e.g.
                                  IGHV3-7*01, instead of searching the
                                  germline database. Has to be used together
                                  with --j-gene. Amino acid input only.
  --j-gene TEXT                   Align to this exact J germline, e.g.
                                  IGHJ4*02, instead of searching the germline
                                  database. Has to be used together with
                                  --v-gene. Amino acid input only.
  --help                          Show this message and exit.

```

#### Examples:
Run on single sequence and print output to stdout:
```
riot_na -s <sequence>
```
Run on single sequence and save output to csv:
```
riot_na -s <sequence> -o result.csv
```
Run on fasta file:
```
riot_na -f input.fasta -o results.csv
```
Align amino acid sequences to chosen germlines instead of searching the database:
```
riot_na -f input.fasta -o results.csv --input-type AA --v-gene "IGHV3-23*01" --j-gene "IGHJ4*02"
```
Number variable domains in Kabat and IgG constant regions in EU:
```
riot_na -f input.fasta -o results.csv --scheme kabat --c-scheme eu
```
### API Nucleotides

```python
from riot_na import create_riot_nt, Organism, Scheme, RiotNumberingNT, AirrRearrangementEntryNT

riot_nt: RiotNumberingNT = create_riot_nt(allowed_species = (Organism.HOMO_SAPIENS,))
airr_result: AirrRearrangementEntryNT = riot_nt.run_on_sequence(
                    header = "SRR13857054.957936",
                    query_sequence = "GAACCAAACTGACTGTCCTAGGCCAGCCCAAGTCTTCGCCATCAGTCACCCTGTTTCCACCTTCCCCTGAAGAGCTAAAAAAA",
                    scheme = Scheme.KABAT
                )
```

`extend_alignment` includes the unaligned beginning of the query (the N-terminus of the V alignment) and its unaligned
end (the C-terminus of the J alignment) in the numbering. It works for nucleotide sequences too. The nucleotide
alignments are not changed: the extension is done after translation, on the amino acid alignments of the V and J
genes, and it only covers the part of the query that was aligned on the nucleotide level (the query is cut at the end
of the nucleotide J or C alignment before translation). Beware that the extended residues are not truly part of the
alignment.

The alpaca J gene `ighJ-5` has no last `S` in its germline (`...TVS` instead of `...TVSS` of the other J genes). With
`extend_alignment`, an `S` following the J alignment in the query is added as one more residue, so it is numbered as
the last FR4 position (128). This is done for amino acid sequences only, for this gene only and for a single residue.

### API Amino Acids

```python
from riot_na import create_riot_aa, Organism, Scheme, RiotNumberingAA, AirrRearrangementEntryAA

riot_aa: RiotNumberingAA = create_riot_aa(allowed_species = (Organism.HOMO_SAPIENS,))
airr_result: AirrRearrangementEntryAA = riot_aa.run_on_sequence(
                    header = "SRR13385915.5101835",
                    query_sequence = "QVTLKESGPVLVKPTETLTLTCTVSGFSLSNARMGVSWIRQPPGKALEWLAHIFSNDEKSYSTSLKSRLTISKDTSKSQVVLTMTNMDPGDTATYYCARRGGTIFGVVIILVRRPPL",
                    scheme = Scheme.KABAT,
                    extend_alignment = True
                )
```

### Selecting germlines by name

Instead of searching the germline database, amino acid sequences can be aligned and numbered
against chosen V and J germlines, given by their exact names. Prefiltering is skipped then,
but the regular alignment thresholds still apply, so a germline that is a very poor match for
the query may end up with no alignment at all. Both germlines have to be given together, C genes
are not assigned, and this is not supported in multidomain numbering.

```python
from riot_na import create_riot_aa, Organism, Scheme, RiotNumberingAA, AirrRearrangementEntryAA

riot_aa: RiotNumberingAA = create_riot_aa(allowed_species = (Organism.HOMO_SAPIENS,))
airr_result: AirrRearrangementEntryAA = riot_aa.run_on_sequence(
                    header = "my_sequence",
                    query_sequence = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDRGYTYGNFDHWGQGTLVTVSS",
                    scheme = Scheme.IMGT,
                    v_gene = "IGHV3-7*01",
                    j_gene = "IGHJ4*02"
                )
```

Germline names are matched exactly, against the germlines of `allowed_species` the numbering was
created with, and unknown names are rejected. If more species have a germline of the same name,
the human one is used.

### Constant region germlines

By default the constant region is aligned to C germlines of the species detected for the variable region.
Only human and alpaca have C germlines, so for mouse variable regions the constant region is not aligned.
`c_genes_organism` (`--c-genes-species` in CLI) makes RIOT align constant regions to C germlines of the given organism
only, whatever the species of the variable region. It is useful e.g. for humanization analysis:

```python
riot_aa: RiotNumberingAA = create_riot_aa(c_genes_organism = Organism.HOMO_SAPIENS)
```

It is available in all `create_*` and `get_or_create_*` functions and in `run_on_file_mp`.

RIOT prints a warning then: constant regions of another organism are less similar to the germlines, so the minimum
sequence identity of C alignments (80% by default) should probably be lowered, see below. The warning is not printed
once the identity limit is lowered (or removed) for all C aligners.

### Alignment thresholds

Prefiltering settings, Striped Smith-Waterman parameters (gap penalties) and thresholds (E-value, minimum sequence
identity, alignment length) of all gene aligners are kept in the immutable `AlignerParams` dataclass.
`DEFAULT_ALIGNER_PARAMS` holds the established settings. To change any of them, create a modified copy with
`with_param(path, value)` and pass it as the last argument of the `create_*` and `get_or_create_*` functions and of
`run_on_file_mp`:

```python
from riot_na import DEFAULT_ALIGNER_PARAMS, Organism, create_riot_aa

# any setting, addressed by its dotted path; returns a new AlignerParams (calls can be chained)
params = DEFAULT_ALIGNER_PARAMS.with_param("v_aa.prefiltering.kmer_size", 4).with_param(
    "c_aa.thresholds.e_value_threshold", 1e-8
)
riot_aa = create_riot_aa(params=params)

# shortcut: minimum sequence identity of all C alignments (nucleotide and amino acid)
params = DEFAULT_ALIGNER_PARAMS.with_c_min_seq_identity(0.4)
riot_aa = create_riot_aa(c_genes_organism=Organism.HOMO_SAPIENS, params=params)
```

An unknown path raises an `AttributeError` listing the valid fields.

Each gene aligner field (`v_nt`, `d_nt`, `jh_nt`, `jk_nt`, `jl_nt`, `ch_nt`, `ck_nt`, `cl_nt` (nucleotide), `v_aa`,
`j_aa`, `c_aa` (amino acid), `segment_v_nt`, `segment_v_aa` (V aligners finding domains of multiple domain sequences))
has three parts:

- `prefiltering`: k-mer prefiltering that selects the germlines to align to (`kmer_size`, `distance_threshold`, `top_n`,
  `modulo_n`).
- `aligner`: Smith-Waterman parameters (nucleotides: `match_score`, `mismatch_score`, `gap_open_penalty`,
  `gap_extend_penalty`; amino acids: `matrix`, `gap_open_penalty`, `gap_extend_penalty`). Constant regions (`c_aa`) use a
  higher gap extension penalty, so that linkers between domains are not bridged. The Gumbel parameters used for bit
  scores and E-values are computed for each scoring system (precomputed for the defaults, computed and cached for the
  others, which needs the `alp` package).
- `thresholds`: what an alignment must pass: `e_value_threshold`, `alignment_length_threshold`, `min_seq_identity`, and
  for amino acids `max_cdr3_length`, `min_internal_alignment_length`.

The thresholds used to be read from environment variables, these are not used anymore.

### Scheme numbering engine

RIOT numbers a sequence in two steps: the V, J (and C) germlines are found and aligned with Smith-Waterman, then the
query is placed on the positions of the numbering scheme. The second step has two interchangeable engines, selected
with `scheme_numbering_engine` (`SchemeNumberingEngine.SSW` is the default, `SchemeNumberingEngine.PROFILE` or the
strings `"ssw"` / `"profile"`). The engine is accepted by all `create_*` and `get_or_create_*` functions (nucleotide and
amino acid, single and multiple domain), by `run_on_file_mp` and by the CLI. The output format is the same.

```python
from riot_na import SchemeNumberingEngine, create_riot_aa, create_multidomain_riot_nt

riot_aa = create_riot_aa(scheme_numbering_engine=SchemeNumberingEngine.PROFILE)
riot_aa.run_on_sequence("heavy", "EVQLVESGGGLVQPGGSLRLSCAAS...")

riot_nt = create_multidomain_riot_nt(scheme_numbering_engine="profile")
```

```
riot_na -s EVQLVESGGGLVQPGGSLRLSCAAS... --input-type aa --scheme-numbering-engine profile
```

- **`ssw` (default).** The query is aligned to the germline *of the scheme* with a local Smith-Waterman alignment and the
  indels of that pairwise alignment are copied to the scheme positions (CDR indels are re-justified inside the CDRs).
  Choose it when you want the numbering to mirror the pairwise alignment to the gene sequence, for results identical to
  earlier RIOT versions, and for the fastest run. Being a local alignment it trims the query ends that do not match the
  germline: with `extend_alignment=False` such residues stay unnumbered (use `extend_alignment=True` to force them into
  the numbering).
- **`profile`.** The whole domain is aligned with a glocal (semi-global) Viterbi alignment to a profile HMM built from
  the scheme: germline mappings of all alleles define per-position emission and gap probabilities. The numbering is a
  generalisation over the germline alignments and structural alignments the schemes come from, not a copy of one
  pairwise alignment. Choose it when structural fidelity of the numbering matters (e.g. CDR indels placed where the loop
  tip is, consistent positions across different germlines), and when the sequence ends deviate from the germline
  (mutated or unusual first and last residues): the domain is never trimmed at the head or tail, `extend_alignment` has
  no effect. Mind that an end that is not an antibody residue at all (a tag or linker abutting the domain) is numbered
  too, if it falls inside the domain window found by the germline alignment.
With C domains aligned one by one (multidomain AA mode), `profile` also numbers every IMGT C domain with a profile HMM of its
domain type (CH1, CH2, CH3, CL; `riot_na/schemes/profile/c_domain_model.py`). It numbers divergent isotypes (IGHA, IGHD,
IGHE, IGHM) and non-human domains (mouse, alpaca) without relying on a close target. The `ssw` engine numbers IMGT C domains of all
species by aligning them to the IMGT domain targets of the species (the IMGT numbering of every target comes from the IMGT
gapped strings, `scheme_mappings/<species>/imgt/c_domain_scheme_mapping.csv`). EU and Kabat C numbering are defined on human
sequences and stay on the human reference-gene mapping.

Both engines use the V/J/C germline alignments found by SSW (germline calls, species, locus, identity and the constant
region numbering do not depend on the engine); they differ in the scheme positions given to the residues of the
variable domain.

Example, a heavy chain whose first and last residues are mutated, `extend_alignment=False`:

| engine | numbered residues | first - last position |
|---|---|---|
| `ssw` | 109 of 120 | 6 - 122 |
| `profile` | 120 of 120 | 1 - 128 |

How much they differ: on therapeutic antibody sequences the two engines give an identical numbering for about 98-99%
of the domains (IMGT, Kabat; 98% Chothia). On 993 predicted Fv structures, CA atoms of the same IMGT position spread equally for both engines (mean
0.676 Å SSW, 0.675 Å profile); the numberings differ in 19 of the structures, and for the 74 residues labelled
differently the profile engine's label groups the residue with more similar CA atoms in 52 cases and SSW's in 22. The
profile engine is slower: about 10 ms against 3.5 ms per amino acid sequence (including the germline alignment), plus
about 0.1 s once to build the model of each species, locus and scheme.

### Constant region numbering

Constant regions of human IgG heavy chains (IGHG1-4: CH1, hinge, CH2 and CH3) and of kappa (IGKC) and lambda
(IGLC1, IGLC2, IGLC3, IGLC6, IGLC7) light chains can be numbered with `c_scheme`, independently of the variable
domain `scheme`, both for nucleotide and amino acid sequences:

- `CScheme.EU` - EU index (heavy CH1 starts at 118, N297 is the CH2 glycosylation site, kappa CL is 108-214).
  EU numbering is not defined for lambda chains, so they are not numbered,
- `CScheme.KABAT` - Kabat numbering of the constant region (heavy CH1 starts at 114, kappa CL is 108-214, lambda CL
  is 107A-215 with 107A written as `107.1`),
- `CScheme.IMGT` - IMGT unique numbering for C-DOMAIN, positions are prefixed with the domain: `CH1_1.4`, `H_1`
  (hinge exon numbering, IGHG3 hinge exons are `H1_` - `H4_`), `CH2_84.4`, `CH3_125`, `CL_1.4` (kappa and lambda).

```python
from riot_na import create_riot_aa, CScheme, Scheme

riot_aa = create_riot_aa()
airr_result = riot_aa.run_on_sequence(header="my_sequence", query_sequence=igg1_heavy_chain, scheme=Scheme.KABAT, c_scheme=CScheme.EU)
airr_result.c_scheme_residue_mapping  # {"118": "A", "119": "S", ..., "297": "N", ..., "445": "P"}
```

Numbering follows the IMGT correspondence between C numberings
(https://www.imgt.org/IMGTScientificChart/Numbering/Hu_IGHGnber.html,
https://www.imgt.org/IMGTScientificChart/Numbering/Hu_IGKCnber.html and
https://www.imgt.org/IMGTScientificChart/Numbering/Hu_IGLCnber.html). The tables number one gene of each isotype, so
CH domains of IGHG2-4 take IGHG1 positions and IGLC2-7 take IGLC1 positions. IMGT positions with a dot are
insertions: 1.x precede position 1 and are numbered towards it, insertions between 84 and 85 are split into 84.x
and 85.x (the odd one goes to 84), the others follow their position. Lettered Kabat positions (107A, 241A-241SS)
are insertions too and are written like other insertions (107.1, 241.1-241.45). In EU and Kabat, IGHG2 lacks G236
(EU), and IGHG3 hinge residues without EU positions are insertions (218.1-218.2 and 228.1-228.45). In IMGT, the
residues of IGHG2 before CH2 position 1 are numbered 1.5-1.1 (IMGT protein display places the missing one at 1.4).
A query residue inserted relative to the germline takes an unused scheme position next to it if there is one,
otherwise it is numbered as an insertion, e.g. `297.1`. In IMGT, a residue inserted right after position 1 or 85
takes the position and the residues before it become insertions before it (1.x, or 84.x and 85.x split as above).
A lower hinge residue (EU 231-237) missing in the query or an extra one is placed right before G237, where IGHG2
lacks G236, unless the alignment pairs more identical residues, so IgG1 or IgG4 with the IgG2 lower hinge
(E233P/L234V/L235A/ΔG236) is numbered P233, V234, A235, G237. Only the numbering places it there, the reported C
alignment keeps the gap where the aligner placed it. C germlines in the database are membrane-bound forms, so
C-terminal G446 and K447 of secreted chains are not numbered. Scheme mappings are generated with
`python -m notebooks.data_processing.c_scheme_mappings`.

### Caching
We provide cached wrappers for `create_riot_nt()` and `create_riot_aa()` functions - `get_or_create_riot_nt()` | `get_or_create_riot_aa()` (and `get_or_create_multidomain_riot_nt()` | `get_or_create_multidomain_riot_aa()` for multidomain numbering). They can be used exactly the same way as base functions:

```python
from riot_na import get_or_create_riot_aa, Organism, Scheme, RiotNumberingAA, AirrRearrangementEntryAA

riot_aa: RiotNumberingAA = get_or_create_riot_aa(allowed_species = (Organism.HOMO_SAPIENS,))
airr_result: AirrRearrangementEntryAA = riot_aa.run_on_sequence(
                    header = "SRR13385915.5101835",
                    query_sequence = "QVTLKESGPVLVKPTETLTLTCTVSGFSLSNARMGVSWIRQPPGKALEWLAHIFSNDEKSYSTSLKSRLTISKDTSKSQVVLTMTNMDPGDTATYYCARRGGTIFGVVIILVRRPPL",
                    scheme = Scheme.KABAT,
                    extend_alignment = True
                )
```


### Multiprocessing
Riot uses precompiled Rust module for prefiltering. This means the RiotNumberingNT/AA objects are unpickable, so you cannot pass it as a worker's parameter in eg. `mp.Pool()` or use it in Spark's UDF functions. This is achievable by using cached wrappers we provide `get_or_create_riot_nt()` | `get_or_create_riot_aa()`. Below you can find working and not working examples.

The following will not work:

```python
import functools
import multiprocessing as mp
from riot_na import create_riot_aa, AirrRearrangementEntryAA, RiotNumberingAA

seqs = ["EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCARGGSFYYYYMDVWGQGTLVTVSSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCDKTGHHHHHHHHG"] * 10

def worker(riot: RiotNumberingAA, seq: str) -> AirrRearrangementEntryAA:
    airr = riot.run_on_sequence("-", seq)
    return airr

riot = create_riot_aa()

worker_partial = functools.partial(worker, riot)

with mp.Pool() as pool:
    res = pool.map(worker_partial, seqs)

# Output: TypeError: cannot pickle 'builtins.Prefiltering' object
```
The proper way:
```python
import multiprocessing as mp
from riot_na import get_or_create_riot_aa, AirrRearrangementEntryAA

seqs = ["EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCARGGSFYYYYMDVWGQGTLVTVSSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCDKTGHHHHHHHHG"] * 10


def worker(seq: str) -> AirrRearrangementEntryAA:
    riot = get_or_create_riot_aa()
    airr = riot.run_on_sequence("-", seq)
    return airr

with mp.Pool() as pool:
    res = pool.map(worker, seqs)
```

Spark UDF example:

```python
import json
from pyspark.sql import SparkSession
from pyspark.sql.functions import udf
from cachetools import cached
from riot_na import get_or_create_riot_aa, RiotNumberingAA

spark = SparkSession.builder.appName("Riot on Spark").getOrCreate()

seq = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCARGGSFYYYYMDVWGQGTLVTVSSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCDKTGHHHHHHHHG"

df = spark.createDataFrame([{"seq":  seq}]*10)

@udf
def number_sequence(seq: str)-> str:
    riot = get_or_create_riot_aa()
    airr = riot.run_on_sequence("-", seq)
    return json.dumps(airr.__dict__)

df.select(number_sequence("seq")).collect()
```

For a pure Python solution (without the use of `cachetools` package) you can check `riot_na/api/api_mp.py` file.


## Multidomains support
RIOT's multidomains support allows detection and numbering of multiple immunoglobulin domains within a single protein sequence, such as therapeutic antibodies containing both heavy chain (VH) and light chain (VL) domains. When enabled with the --multiple-domains flag (or with multidomain numbering in the API), RIOT returns separate numbering results for each detected domain rather than just the best single match. The system automatically identifies domain boundaries, truncates sequences at the beginning of each V gene segment, and provides additional metadata including the original query sequence and segment start/end positions for each domain. This is particularly useful for analyzing therapeutic constructs like bispecific antibodies, CAR-T constructs, or other multi-domain fusion proteins where each immunoglobulin domain needs independent numbering and analysis.

Each domain is reported with the constant region following it (up to the next domain). Constant regions are searched among C genes of all loci, so they are also assigned (and numbered with `c_scheme`) when they follow a variable domain of another locus, e.g. in VL-CH1 and VH-CL chains of CrossMabs or in scFv-Fc fusions. The constant region is aligned only after the J gene: it is not assigned if the J gene is not found. This applies to single domain mode as well.

Multidomain numbering is created with `create_multidomain_riot_aa` / `create_multidomain_riot_nt` (or the cached
`get_or_create_multidomain_riot_aa` / `get_or_create_multidomain_riot_nt`). Its `run_on_sequence` returns a list of
`SegmentedAirrRearrangementEntryAA` / `SegmentedAirrRearrangementEntryNT`, one per domain (a single entry without
alignments if no domain is found). Constant regions are aligned domain by domain by default, see "C domains aligned one by one" below. Multidomain numbering uses a different, segment based V gene search, so a single
domain sequence may get different results than in single domain numbering.

```python
from riot_na import create_multidomain_riot_aa, Organism, Scheme, MultidomainRiotNumberingAA, SegmentedAirrRearrangementEntryAA

riot_aa: MultidomainRiotNumberingAA = create_multidomain_riot_aa(allowed_species = (Organism.HOMO_SAPIENS,))
domains: list[SegmentedAirrRearrangementEntryAA] = riot_aa.run_on_sequence(
                    header = "scFv",
                    query_sequence = scfv_sequence,
                    scheme = Scheme.IMGT
                )
[(domain.segment_start, domain.segment_end, domain.v_call) for domain in domains]
```

### C domains aligned one by one (amino acids)
In multidomain mode (amino acids) every C domain of the query (CH1, CH2, CH3, CH4, CL, also CH1 after Fc, a CL in place of CH1
in CrossMabs, Fc fusions without a variable domain, duplicated or truncated domains) is aligned separately to a database
of single C domains (`riot_na/databases/imgt_db/<species>/c_domains.tsv`, built from IMGT, see below). This is the
default, `c_domain_aligner` (CLI `--c-domain-aligner`) is `iterative`; `segment` is the alternative and `None` (CLI
`none`) aligns one whole C gene per V domain as RIOT did before, which finds the first C domain only. The result has an
entry for every V domain and every C domain, sorted by position:

- `domain_type` is `V` or `C`; V entries have no C alignment. `segment_start` / `segment_end` partition the query (a V and a
  C segment can overlap by a residue or two where J and C are ambiguous). Residues between C domains (e.g. the hinge)
  belong to the following C domain.
- C entries have `c_domain` (IMGT label: `CH1`, `CH2`, `CH3`, `CH3-CHS`, `CH4-CHS`, `H-CH2`, `C-REGION` for light
  chains), `c_call` and the `c_*` alignment fields of that domain. Genes with an identical domain sequence share a
  target, `c_call` lists all of them separated by `,` (e.g. `IGHG1*01,IGHG1*02,...` for an identical CH1).
  Domains of all species are searched (`allowed_species`, or `c_genes_organism` to force one), so mouse and alpaca
  constant regions are found as well.
- With `c_scheme` (`eu`, `kabat`, `imgt`) human C domains are numbered one by one (IMGT: `CH2_1`, ...). The domain is aligned
  to the matching domain of the reference gene (IGHG1, IGKC, IGLC1) and placed with the whole gene scheme mapping, so
  the result equals the numbering of the whole constant region (the hinge, which is not a domain here, is not numbered;
  a few hinge-adjacent insertions and the last residue of a domain can differ). Domains of other isotypes (IGHM, IGHD,
  IGHE, IGHA) are only 20-40% identical to IGHG1, so a high gap extension penalty would break their alignment into a short
  core (IGHM CH2: 36 of 112 residues numbered, 94 with the default penalties); terminal residues that do not align to the
  reference stay unnumbered. The `scheme_numbering_engine`
  applies to the V domains; C domains are placed by the SSW reference alignment with either engine.

**Why `iterative` is the default.** It finds the best C domain in the query, masks it and repeats on what is left on both
sides, so each domain is aligned over its whole length. On the 2256 therapeutic antibodies and fusions `iterative` and
`segment` agree on the domain list of over 99% of molecules, but `iterative` is more sensitive to truncated domains
(e.g. a CH2 deleted to 75 residues is found, `segment` misses it), aligns domains to their exact ends (`segment` clips one or
two residues at the ends of the segments found by prefiltering, so fewer residues get numbered), and does not depend on
the V-tuned segment prefiltering settings. `segment` is a little faster (0.8 vs 1.3 ms per sequence for the C domain step).

```python
from riot_na import create_multidomain_riot_aa, CScheme, Scheme

riot_aa = create_multidomain_riot_aa()  # c_domain_aligner=CDomainAlignerType.ITERATIVE by default
entries = riot_aa.run_on_sequence("crossmab", query_sequence, Scheme.IMGT, c_scheme=CScheme.IMGT)
[(e.domain_type, e.segment_start, e.segment_end, e.v_call or e.c_domain) for e in entries]
```

Settings of the C domain aligners are `c_domain_aa` and `segment_c_domain_aa` in `AlignerParams`. Their thresholds are the
`c_aa` ones and are not recalibrated for the domain database yet; unlike `c_aa` they use the default gap penalties (the high gap
extension of `c_aa` keeps the alignment of a whole C gene from bridging linkers between domains, which is not needed when domains
are aligned separately: the domains found are identical on all therapeutics and on synthetic linker and insertion cases). The nucleotide flow is not supported (it keeps whole C genes).

### Migrating from 5.x

Single domain and multidomain numbering are separate since 6.0, `return_all_domains` is removed:

| 5.x                                                                                  | 6.x                                                                    |
|--------------------------------------------------------------------------------------|------------------------------------------------------------------------|
| `create_riot_aa(return_all_domains=True)` + `run_on_sequence(..., return_all_domains=True)` | `create_multidomain_riot_aa()` + `run_on_sequence(...)`           |
| `create_riot_nt(return_all_domains=True)` + `run_on_sequence(..., return_all_domains=True)` | `create_multidomain_riot_nt()` + `run_on_sequence(...)`           |
| `get_or_create_riot_aa(return_all_domains=True)` / `get_or_create_riot_nt(return_all_domains=True)` | `get_or_create_multidomain_riot_aa()` / `get_or_create_multidomain_riot_nt()` |
| `create_riot_aa(return_all_domains=True)` + `run_on_sequence(...)` (best domain only)  | `max(create_multidomain_riot_aa().run_on_sequence(...))` (highest V score) |
| `create_vjc_aligner_aa(use_segment_aligner=True)` / `create_vdjc_aligner_nt(use_segment_aligner=True)` | `create_segment_vjc_aligner_aa()` / `create_segment_vdjc_aligner_nt()` |

`run_on_sequence` arguments after `extend_alignment` (`v_gene`, `j_gene`, `c_scheme`) are keyword-only.

## Germline database
RIOT uses OGRDB as a primary source of germline alleles. Database version as of 22.01.2024 was used.
C genes are imported from igblast FTP site fhttps://ftp.ncbi.nih.gov/blast/executables/igblast/release/database/ncbi_human_c_genes.tar

### IMGT database
`riot_na/databases/imgt_db` contains V, J, D and C gene records of human, mouse and alpaca from IMGT®, the international
ImMunoGeneTics information system® (https://www.imgt.org; IMGT/GENE-DB reference sequences, F+ORF+in-frame P alleles,
amino acid and nucleotide, with IMGT gaps). The records are kept exactly as IMGT publishes them; the release is in
`riot_na/databases/imgt_db/RELEASE.txt`. The C domain targets used for per-domain alignment
(`<species>/c_domains.tsv`) are built from these records (identical sequences merged, names kept). Use of this data is
subject to the IMGT terms of use and requires citing IMGT (Lefranc M.-P. et al., Nucleic Acids Res., the IMGT
publications listed at https://www.imgt.org/about/referencesIMGT.php). IMGT is used and credited here to satisfy the
IMGT licence. The IMGT unique numbering and the C-DOMAIN numbering tables (Hu_IGHG, Hu_IGK, Hu_IGL) referenced above
are likewise IMGT's.


## Data format

This section describes the fields of numbering result object AirrRearrangementEntry(AA). It is based on AIRR Rearrangement Schema format extended by 7 columns highlighted in the table (bold) and emptied of the unnecessary ones. There are also some differences in fields’ definitions, so the AIRR format specification should be treated only as a loose reference. Description of the original AIRR format can be found [here](https://docs.airr-community.org/en/stable/datarep/rearrangements.html#fields).


Attributes:


1. All fields in the format are required (always present)
2. All fields are nullable, with the exception of _sequence_header_ and _sequence_

### AirrRearrangementNT fields definitions

| Name                            | Type                                        | Definition                                                                                                                                                                                                                                                                                                                                                                                       |
| :------------------------------ | :------------------------------------------ | :----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| sequence_header                 | string                                      | Fasta header for given input sequence (when numbering a FASTA file) or value of sequence_header parameter (when using RiotNumberingNT API).                                                                                                                                                                                                                                                      |
| sequence                        | string                                      | The segment nucleotide sequence. May be truncated to the beginning of v_gene when --multiple-domains flag is enabled                                                                                                                                                                                                                                                                             |
| sequence_aa                     | string                                      | Translated query sequence.                                                                                                                                                                                                                                                                                                                                                                       |
| numbering_scheme                | enum ["imgt", "kabat", "chothia", "martin"] | Used numbering scheme, default is "imgt".                                                                                                                                                                                                                                                                                                                                                        |
| locus                           | enum ["igh", "igl", "igk"]                  | Gene locus (chain type).                                                                                                                                                                                                                                                                                                                                                                         |
| locus_species                   | enum ["human", "mouse", "alpaca", "custom"] | Species the assigned germline originates from.  |                                                                                                                                                                                                                                                                                                                   |
| stop_codon                      | boolean                                     | True if the aligned sequence contains a stop codon.                                                                                                                                                                                                                                                                                                                                              |
| vj_in_frame                     | boolean                                     | True if the V and J gene alignments are in-frame.  In details: distance between v_alignement reading frame and j_alignment reading frame is divisible by 3.                                                                                                                                                                                                                                      |
| v_frameshift                    | boolean                                     | True if the V gene in the query nucleotide sequence contains a translational frameshift relative to the frame of the V gene reference sequence. In other words: sum of insertions and deletions between consecutive matches in alignment is divisible by 3.                                                                                                                                      |
| j_frameshift                    | boolean                                     | True if the J gene in the query nucleotide sequence contains a translational frameshift relative to the frame of the J gene reference sequence.  In other words: sum of insertions and deletions between consecutive matches in alignment is divisible by 3.                                                                                                                                     |
| productive                      | boolean                                     | True if the V(D)J sequence is predicted to be productive.  In details: stop_codon is False and vj_in_frame is True                                                                                                                                                                                                                                                                               |
| rev_comp                        | boolean                                     | True if the alignment is on the opposite strand (reverse complemented) with respect to the query sequence. If True, indicates the sequence field contains a reverse complemented original query sequence.                                                                                                                                                                                        |
| complete_vdj                    | boolean                                     | True if the sequence alignment spans the entire V(D)J region. Meaning, sequence_alignment includes both the first V gene codon that encodes the mature polypeptide chain (i.e., after the leader sequence) and the last complete codon of the J gene (i.e., before the J-C splice site). This does not require an absence of deletions within the internal FWR and CDR regions of the alignment. |
| v_call                          | string                                      | V gene with allele.                                                                                                                                                                                                                                                                                                                                                                              |
| d_call                          | string                                      | D gene with allele.                                                                                                                                                                                                                                                                                                                                                                              |
| j_call                          | string                                      | J gene with allele.                                                                                                                                                                                                                                                                                                                                                                              |
| c_call                          | string                                      | Constant region gene with allele.                                                                                                                                                                                                                                                                                                                                                                |
| **v_frame**                     | enum [0, 1, 2]                              | V frame offset from v_alignment_start.                                                                                                                                                                                                                                                                                                                                                           |
| **j_frame**                     | enum [0, 1, 2]                              | J frame offset from j_alignment_start.                                                                                                                                                                                                                                                                                                                                                           |
| sequence_alignment              | string                                      | Gapped alignment of query sequence spanning V-J segment aligned to germline, reverse complemented if needed.                                                                                                                                                                                                                                                                                     |
| germline_alignment              | string                                      | Gapped aligned germline sequence spanning the same region as the sequence_alignment field (V(D)J region). Segments between matched germlines are gapped to match query sequence length.                                                                                                                                                                                                          |
| sequence_alignment_aa           | string                                      | Amino acid translation of the sequence_alignment.                                                                                                                                                                                                                                                                                                                                                |
| germline_alignment_aa           | string                                      | Amino acid translation of the germline_alignment.                                                                                                                                                                                                                                                                                                                                                |
| v_alignment_start               | integer                                     | Start position of the V gene alignment in sequence_alignment, the gapped alignment string, so gaps are counted (1-based closed interval).                                                                                                                                                                                                                                                                                                          |
| v_alignment_end                 | integer                                     | End position of the V gene alignment in sequence_alignment (1-based closed interval).                                                                                                                                                                                                                                                                                                            |
| d_alignment_start               | integer                                     | Start position of the D gene alignment in sequence_alignment (1-based closed interval).                                                                                                                                                                                                                                                                                                          |
| d_alignment_end                 | integer                                     | End position of the D gene alignment in sequence_alignment (1-based closed interval).                                                                                                                                                                                                                                                                                                            |
| j_alignment_start               | integer                                     | Start position of the J gene alignment in sequence_alignment (1-based closed interval).                                                                                                                                                                                                                                                                                                          |
| j_alignment_end                 | integer                                     | End position of the J gene alignment in sequence_alignment (1-based closed interval).                                                                                                                                                                                                                                                                                                            |
| v_sequence_alignment            | string                                      | Aligned portion of query sequence assigned to the V gene.                                                                                                                                                                                                                                                                                                                                        |
| v_sequence_alignment_aa         | string                                      | Amino acid translation of the v_sequence_alignment field.                                                                                                                                                                                                                                                                                                                                        |
| v_germline_alignment            | string                                      | Aligned V gene germline sequence.                                                                                                                                                                                                                                                                                                                                                                |
| v_germline_alignment_aa         | string                                      | Aligned amino acid V gene germline sequence.                                                                                                                                                                                                                                                                                                                                                     |
| d_sequence_alignment            | string                                      | Aligned portion of query sequence assigned to the D gene.                                                                                                                                                                                                                                                                                                                                        |
| d_germline_alignment            | string                                      | Aligned D gene germline sequence.                                                                                                                                                                                                                                                                                                                                                                |
| j_sequence_alignment            | string                                      | Aligned portion of query sequence assigned to the J gene.                                                                                                                                                                                                                                                                                                                                        |
| j_sequence_alignment_aa         | string                                      | Amino acid translation of the j_sequence_alignment field.                                                                                                                                                                                                                                                                                                                                        |
| j_germline_alignment            | string                                      | Aligned J gene germline sequence.                                                                                                                                                                                                                                                                                                                                                                |
| j_germline_alignment_aa         | string                                      | Aligned amino acid J gene germline sequence.                                                                                                                                                                                                                                                                                                                                                     |
| c_sequence_alignment_aa         | string                                      | Amino acid translation of the c_sequence_alignment field.                                                                                                                                                                                                                                                                                                                                        |
| c_germline_alignment_aa         | string                                      | Aligned amino acid constant region germline sequence.                                                                                                                                                                                                                                                                                                                                            |
| c_sequence_alignment            | string                                      | Aligned portion of query sequence assigned to the constant region.                                                                                                                                                                                                                                                                                                                               |
| c_germline_alignment            | string                                      | Aligned constant region germline sequence.                                                                                                                                                                                                                                                                                                                                                       |
| fwr1                            | string                                      | Nucleotide sequence of the aligned FWR1 region.                                                                                                                                                                                                                                                                                                                                                  |
| fwr1_aa                         | string                                      | Amino acid translation of the fwr1 field.                                                                                                                                                                                                                                                                                                                                                        |
| cdr1                            | string                                      | Nucleotide sequence of the aligned CDR1 region.                                                                                                                                                                                                                                                                                                                                                  |
| cdr1_aa                         | string                                      | Amino acid translation of the cdr1 field.                                                                                                                                                                                                                                                                                                                                                        |
| fwr2                            | string                                      | Nucleotide sequence of the aligned FWR2 region.                                                                                                                                                                                                                                                                                                                                                  |
| fwr2_aa                         | string                                      | Amino acid translation of the fwr2 field.                                                                                                                                                                                                                                                                                                                                                        |
| cdr2                            | string                                      | Nucleotide sequence of the aligned CDR2 region.                                                                                                                                                                                                                                                                                                                                                  |
| cdr2_aa                         | string                                      | Amino acid translation of the cdr2 field.                                                                                                                                                                                                                                                                                                                                                        |
| fwr3                            | string                                      | Nucleotide sequence of the aligned FWR3 region.                                                                                                                                                                                                                                                                                                                                                  |
| fwr3_aa                         | string                                      | Amino acid translation of the fwr3 field.                                                                                                                                                                                                                                                                                                                                                        |
| cdr3                            | string                                      | Nucleotide sequence of the aligned CDR3 region.                                                                                                                                                                                                                                                                                                                                                  |
| cdr3_aa                         | string                                      | Amino acid translation of the cdr3 field.                                                                                                                                                                                                                                                                                                                                                        |
| fwr4                            | string                                      | Nucleotide sequence of the aligned FWR4 region.                                                                                                                                                                                                                                                                                                                                                  |
| fwr4_aa                         | string                                      | Amino acid translation of the fwr4 field.                                                                                                                                                                                                                                                                                                                                                        |
| junction                        | string                                      | Junction region nucleotide sequence, where the junction is defined as the CDR3 plus the two flanking conserved codons.                                                                                                                                                                                                                                                                           |
| junction_aa                     | string                                      | Amino acid translation of the junction.                                                                                                                                                                                                                                                                                                                                                          |
| junction_length                 | integer                                     | Number of nucleotides in the junction sequence.                                                                                                                                                                                                                                                                                                                                                  |
| junction_aa_length              | integer                                     | Number of amino acids in the junction sequence.                                                                                                                                                                                                                                                                                                                                                  |
| v_score                         | number                                      | Alignment score (Smith-Waterman) for the V gene.                                                                                                                                                                                                                                                                                                                                                 |
| d_score                         | number                                      | Alignment score (Smith-Waterman) for the D gene alignment.                                                                                                                                                                                                                                                                                                                                       |
| j_score                         | number                                      | Alignment score (Smith-Waterman) for the J gene alignment.                                                                                                                                                                                                                                                                                                                                       |
| c_score                         | number                                      | Alignment score (Smith-Waterman) for the C gene alignment.                                                                                                                                                                                                                                                                                                                                       |
| v_cigar                         | string                                      | CIGAR string for the V gene alignment.                                                                                                                                                                                                                                                                                                                                                           |
| d_cigar                         | string                                      | CIGAR string for the D gene alignment.                                                                                                                                                                                                                                                                                                                                                           |
| j_cigar                         | string                                      | CIGAR string for the J gene alignment.                                                                                                                                                                                                                                                                                                                                                           |
| c_cigar                         | string                                      | CIGAR string for the C gene alignment.                                                                                                                                                                                                                                                                                                                                                           |
| v_support                       | string                                      | V gene alignment E-value as a string in scientific notation with two decimal places (e.g. `2.26e-141`).                                                                                                                                                                                                                                                                                          |
| d_support                       | string                                      | D gene alignment E-value as a string in scientific notation with two decimal places (e.g. `2.26e-141`).                                                                                                                                                                                                                                                                                          |
| j_support                       | string                                      | J gene alignment E-value as a string in scientific notation with two decimal places (e.g. `2.26e-141`).                                                                                                                                                                                                                                                                                          |
| c_support                       | string                                      | C gene alignment E-value as a string in scientific notation with two decimal places (e.g. `2.26e-141`).                                                                                                                                                                                                                                                                                          |
| v_identity                      | number                                      | Fractional identity for the V gene alignment.                                                                                                                                                                                                                                                                                                                                                    |
| d_identity                      | number                                      | Fractional identity for the D gene alignment.                                                                                                                                                                                                                                                                                                                                                    |
| j_identity                      | number                                      | Fractional identity for the J gene alignment.                                                                                                                                                                                                                                                                                                                                                    |
| c_identity                      | number                                      | Fractional identity for the C gene alignment.                                                                                                                                                                                                                                                                                                                                                    |
| v_sequence_start                | integer                                     | Start position of the V gene in the query sequence, i.e. in `sequence` (1-based closed interval).                                                                                                                                                                                                                                                                                                                    |
| v_sequence_end                  | integer                                     | End position of the V gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                      |
| d_sequence_start                | integer                                     | Start position of the D gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                    |
| d_sequence_end                  | integer                                     | End position of the D gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                      |
| j_sequence_start                | integer                                     | Start position of the J gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                    |
| j_sequence_end                  | integer                                     | End position of the J gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                      |
| c_sequence_start                | integer                                     | Start position of the C gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                    |
| c_sequence_end                  | integer                                     | End position of the C gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                      |
| v_germline_start                | integer                                     | Alignment start position in the V gene reference sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                             |
| v_germline_end                  | integer                                     | Alignment end position in the V gene reference sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                               |
| d_germline_start                | integer                                     | Alignment start position in the D gene reference sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                             |
| d_germline_end                  | integer                                     | Alignment end position in the D gene reference sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                               |
| j_germline_start                | integer                                     | Alignment start position in the J gene reference sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                             |
| j_germline_end                  | integer                                     | Alignment end position in the J gene reference sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                               |
| c_germline_start                | integer                                     | Alignment start position in the C gene reference sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                             |
| c_germline_end                  | integer                                     | Alignment end position in the C gene reference sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                               |
| fwr1_start                      | integer                                     | FWR1 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                             |
| fwr1_end                        | integer                                     | FWR1 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                               |
| cdr1_start                      | integer                                     | CDR1 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                             |
| cdr1_end                        | integer                                     | CDR1 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                               |
| fwr2_start                      | integer                                     | FWR2 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                             |
| fwr2_end                        | integer                                     | FWR2 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                               |
| cdr2_start                      | integer                                     | CDR2 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                             |
| cdr2_end                        | integer                                     | CDR2 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                               |
| fwr3_start                      | integer                                     | FWR3 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                             |
| fwr3_end                        | integer                                     | FWR3 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                               |
| cdr3_start                      | integer                                     | CDR3 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                             |
| cdr3_end                        | integer                                     | CDR3 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                               |
| fwr4_start                      | integer                                     | FWR4 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                             |
| fwr4_end                        | integer                                     | FWR4 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                                                                                                               |
| **sequence_aa_scheme_cigar**    | string                                      | CIGAR string defining sequence_aa to scheme alignment.                                                                                                                                                                                                                                                                                                                                           |
| **scheme_residue_mapping**      | dict[string, string]                        | Scheme numbering of sequence_alignment_aa - positions not present in this sequence are not included. In the CSV output it is saved as a base64-encoded JSON string.                                                                                                                                                                                                                                                     |
| **positional_scheme_mapping**   | dict[integer, string]                       | Mapping from absolute residue position in sequence_alignment_aa (0-based) to corresponding scheme position. In the CSV output it is saved as a base64-encoded JSON string.                                                                                                                                                                                                                                              |
| **c_numbering_scheme**          | enum ["eu", "kabat", "imgt"]                | Numbering scheme of the constant region. Present only when c_scheme is set and the constant region is numbered (human IGHG1-4, IGKC, IGLC).                                                                                                                                                                                                                                                                   |
| **c_scheme_residue_mapping**    | dict[string, string]                        | Scheme numbering of the constant region - positions not present in this sequence are not included. In the CSV output it is saved as a base64-encoded JSON string.                                                                                                                                                                                                                                                      |
| **c_positional_scheme_mapping** | dict[integer, string]                       | Mapping from absolute residue position (0-based, same key space as positional_scheme_mapping) to corresponding constant region scheme position. In the CSV output it is saved as a base64-encoded JSON string.                                                                                                                                                                                                          |
| **exc**                         | string                                      | Exception (if any) thrown during ANARCI numbering. In the CSV output it is saved as a base64-encoded string.                                                                                                                                                                                                                                                                                                       |
| **additional_validation_flags** | dict[string, boolean]                       | JSON string containing additional validation flags. In the CSV output it is saved as a base64-encoded JSON string.                                                                                                                                                                                                                                                                                                      |
| query_sequence                  | string                                      | The query sequence, reverse complemented if rev_comp is True (domains found on the opposite strand). (Optional: only available with --multiple-domains flag enabled)                                                                                                                                                                                                                                                                                                              |
| segment_start                   | integer                                     | Start position of the segment in query_sequence (1-based closed interval). (Optional: only available with --multiple-domains flag enabled)                                                                                                                                                                                                                                                       |
| segment_end                     | integer                                     | End position of the segment in query_sequence (1-based closed interval).  (Optional: only available with --multiple-domains flag enabled)                                                                                                                                                                                                                                                        |




#### Additional validation flags

Following table describes additional validation flags calculated alongside main fields. Last 5 flags regarding conserved residues apply only then using IMGT schema.

| Field name                                | AIRR fields required for calculation                                                                                     | Description                                                                                                                                                                       |
| :---------------------------------------- | :----------------------------------------------------------------------------------------------------------------------- | :-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| regions_in_aligned_sequence               | all regions (fwr1, cdr1, fwr2 …); sequence_alignment                                                                     | True if all region sequences, concatenated, are present in sequence_alignment.                                                                                                    |
| regions_aa_in_aligned_sequence_aa         | all <region>_aa (fwr1_aa, cdr1_aa, …); sequence_alignment_aa                                                             | True if all region_aa sequences, concatenated, are present in sequence_alignment_aa.                                                                                              |
| translated_regions_in_aligned_sequence_aa | all regions (fwr1, cdr1, fwr2 …); sequence_alignment_aa; v_frame                                                         | True if all region sequences, concatenated and translated using v_frame, are present in sequence_alignment_aa.                                                                    |
| correct_vj_in_frame                       | v_alignment_start; v_frame; j_alignment_start; j_frame                                                                   | True if vj_in_frame is equal to: distance between v_alignement translation frame and j_alignment translation frame is divisible by 3.                                             |
| cdr3_in_junction                          | cdr3; junction; cdr3_aa; junction_aa                                                                                     | True if cdr3 is present in junction and cdr3_aa is present in junction_aa.                                                                                                        |
| locus_as_in_v_gene                        | locus; v_call                                                                                                            | True if locus is consistent with the one specified in V gene (v_call).                                                                                                            |
| v_gene_alignment                          | sequence; v_sequence_start; v_sequence_end; v_sequence_alignment                                                         | True if v_sequence_alignment is equal to substring in sequence from position v_sequence_start to v_sequence_end.                                                                  |
| j_gene_alignment                          | sequence; j_sequence_start; j_sequence_end; j_sequence_alignment                                                         | True if j_sequence_alignment is equal to substring in sequence from position j_sequence_start to j_sequence_end.                                                                  |
| c_gene_alignment                          | sequence; c_sequence_start; c_sequence_end; c_sequence_alignment                                                         | True if c_sequence_alignment is equal to substring in sequence from position c_sequence_start to c_sequence_end.                                                                  |
| no_negative_offsets_inside_v_alignment    | fwr1_start; fwr1_end; cdr1_start; cdr1_end; fwr2_start; fwr2_end; cdr2_start; cdr2_end; fwr3_start; fwr3_end; cdr3_start | True if there is no negative (missing) offset inside V alignment, eg.: fwr1_start == 1; fwr1_end == 35; cdr1_start == -1; cdr1_end == 65.                                         |
| no_negative_offsets_inside_j_alignment    | cdr3_end; fwr4_start; fwr4_end                                                                                           | True if there is no negative (missing) offset inside J alignment, eg.: cdr3_end == 293; fwr4_start == -1; fwr4_end == 326.                                                        |
| consecutive_offsets                       | all <region>_start and <region>_end                                                                                      | True if consecutive region_start and region_end offsets are ascendant, and no region_start is greater than corresponding region_end.                                              |
| no_empty_cdr3                             | cdr3                                                                                                                     | True if cdr3 is present.                                                                                                                                                          |
| primary_sequence_in_sequence_alignment_aa | sequence_alignment_aa; scheme_residue_mapping                                                                            | True if concatenation of scheme_residue_mapping amino acids results in a sequence that is a part of sequence_alignment_aa and amino acids are in correct order.                   |
| no_insertion_next_to_deletion_aa          | sequence_aa_scheme_cigar                                                                                                 | True if there are no insertions next to deletions - indicates correct CIGARs merging process.                                                                                     |
| insertions_in_correct_places              | scheme_residue_mapping; numbering_scheme; locus                                                                          | True if insertions are on schema-allowed positions.                                                                                                                               |
| correct_fwr1_offsets                      | sequence; v_sequence_start; fwr1_start; fwr1_end; fwr1                                                                   | True if fwr1 is equal to substring in sequence cut from position fwr1_start up to fwr1_end. If fwr1_start is -1 (missing), v_sequence_start is used as a starting offset instead. |
| correct_cdr1_offsets                      | sequence; cdr1_start; cdr1_end; cdr1                                                                                     | True if cdr1 is equal to substring in sequence cut from position cdr1_start up to cdr1_end.                                                                                       |
| correct_fwr2_offsets                      | sequence; fwr2_start; fwr2_end; fwr2                                                                                     | True if fwr2 is equal to substring in sequence cut from position fwr2_start up to fwr2_end.                                                                                       |
| correct_cdr2_offsets                      | sequence; cdr2_start; cdr2_end; cdr2                                                                                     | True if cdr2 is equal to substring in sequence cut from position cdr2_start up to cdr2_end.                                                                                       |
| correct_fwr3_offsets                      | sequence; fwr3_start; fwr3_end; fwr3                                                                                     | True if fwr3 is equal to substring in sequence cut from position fwr3_start up to fwr3_end.                                                                                       |
| correct_cdr3_offsets                      | sequence; cdr3_start; cdr3_end; cdr3                                                                                     | True if cdr3 is equal to substring in sequence cut from position cdr3_start up to cdr3_end.                                                                                       |
| correct_fwr4_offsets                      | sequence; j_sequence_end; fwr4_start; fwr4_end; fwr4                                                                     | True if fwr4 is equal to substring in sequence cut from position fwr4_start up to fwr4_end. If fwr4_end is -1 (missing), j_sequence_end is used as an ending offset instead.      |
| no_empty_fwr1_in_v                        | v_sequence_alignment; fwr1                                                                                               | True if fwr1 is present.                                                                                                                                                          |
| no_empty_cdr1_in_v                        | v_sequence_alignment; cdr1                                                                                               | True if cdr1 is present.                                                                                                                                                          |
| no_empty_fwr2_in_v                        | v_sequence_alignment; fwr2                                                                                               | True if fwr2 is present.                                                                                                                                                          |
| no_empty_cdr2_in_v                        | v_sequence_alignment; cdr2                                                                                               | True if cdr2 is present.                                                                                                                                                          |
| no_empty_fwr3_in_v                        | v_sequence_alignment; fwr3                                                                                               | True if fwr3 is present.                                                                                                                                                          |
| no_empty_fwr4_in_j                        | j_sequence_alignment; fwr4                                                                                               | True if fwr4 is present.                                                                                                                                                          |
| conserved_C23_present                     | imgt_residue_mapping                                                                                                     | True if conserved Cysteine on IMGT position 23 is present.                                                                                                                        |
| conserved_W41_present                     | imgt_residue_mapping                                                                                                     | True if conserved Tryptophan on IMGT position 41 is present.                                                                                                                      |
| conserved_C104_present                    | imgt_residue_mapping                                                                                                     | True if conserved Cysteine on IMGT position 104 is present.                                                                                                                       |
| conserved_W118_heavy_present              | imgt_residue_mapping                                                                                                     | True if conserved Tryptophan on IMGT position 118 is present (heavy chain only).                                                                                                  |
| conserved_F118_light_present              | imgt_residue_mapping                                                                                                     | True if conserved Phenylalanine on IMGT position 118 is present (light chain only).                                                                                               |


### AirrRearrangementAA field definitions

Airr data format was developed for nucleotide sequences. For the amino acid pipeline a similar to format was created. Most fields are analogous to nucleotide-based one, with `_aa` suffix in name.

| Name                        | Type                                        | Definition                                                                                                                                                                                                                                                                                            |
| :-------------------------- | :------------------------------------------ | :---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| sequence_header             | string                                      | Fasta header for given input sequence (when numbering a FASTA file) or value of sequence_header parameter (when using RiotNumberingNT API).                                                                                                                                                           |
| sequence_aa                 | string                                      | The query sequence. May be truncated by the detection of v_gene based segment when --multiple-domains flag is enabled.                                                                                                                                                                                |
| numbering_scheme            | enum ["imgt", "kabat", "chothia", "martin"] | Used numbering scheme, default is "imgt".                                                                                                                                                                                                                                                             |
| locus                       | enum ["igh", "igl", "igk"]                  | Gene locus (chain type).                                                                                                                                                                                                                                                                              |
| locus_species               | enum ["human", "mouse", "alpaca", "custom"] | Species the assigned germline originates from.  |
| stop_codon                  | boolean                                     | True if the aligned sequence contains a stop codon.                                                                                                                                                                                                                                                   |
| productive                  | boolean                                     | True if the V(D)J sequence is predicted to be productive. In details: stop_codon is False and V and J genes are detected.                                                                                                                                                                             |
| complete_vdj                | boolean                                     | True if the sequence alignment spans the entire V(D)J region. Meaning, sequence alignment includes both the first V amino acid and the last of the J gene (i.e., before the J-C splice site). This does not require an absence of deletions within the internal FWR and CDR regions of the alignment. |
| v_call                      | string                                      | V gene with allele.                                                                                                                                                                                                                                                                                   |
| j_call                      | string                                      | J gene with allele.                                                                                                                                                                                                                                                                                   |
| c_call                      | string                                      | Constant region gene with allele.                                                                                                                                                                                                                                                                     |
| germline_alignment_aa       | string                                      | Assembled, aligned, full-length inferred germline sequence spanning the same region as the sequence_alignment_aa field (V-J region).                                                                                                                                                                  |
| sequence_alignment_aa       | string                                      | Segment of query sequence spanning V-J aligned to germline.                                                                                                                                                                                                                                           |
| sequence_alignment_aa_extended | string                                   | Slice of sequence_aa from sequence_start_aa_extended to sequence_end_aa_extended. Consistent with scheme_residue_mapping and positional_scheme_mapping key space. Present only when extend_alignment=True.                                                                                            |
| sequence_start_aa_extended  | integer                                     | Start position (1-based) of the extend_alignment-adjusted span in sequence_aa. Present only when extend_alignment=True; includes residues prepended by force_n_terminus_matches that are absent from sequence_alignment_aa.                                                                           |
| sequence_end_aa_extended    | integer                                     | End position of the extend_alignment-adjusted span in sequence_aa. Present only when extend_alignment=True; may extend beyond sequence_alignment_aa when force_c_terminus_matches adds residues at the J end.                                                                                         |
| v_alignment_start_aa        | integer                                     | Start position of the V gene alignment in sequence_alignment_aa, the gapped alignment string, so gaps are counted (1-based closed interval).                                                                                                                                                                                                            |
| v_alignment_end_aa          | integer                                     | End position of the V gene alignment in sequence_alignment_aa (1-based closed interval).                                                                                                                                                                                                              |
| j_alignment_start_aa        | integer                                     | Start position of the J gene alignment in sequence_alignment_aa (1-based closed interval).                                                                                                                                                                                                            |
| j_alignment_end_aa          | integer                                     | End position of the J gene alignment in sequence_alignment_aa (1-based closed interval).                                                                                                                                                                                                              |
| v_sequence_alignment_aa     | string                                      | Aligned portion of query sequence assigned to the V gene.                                                                                                                                                                                                                                             |
| v_germline_alignment_aa     | string                                      | Aligned V gene germline sequence.                                                                                                                                                                                                                                                                     |
| j_sequence_alignment_aa     | string                                      | Aligned portion of query sequence assigned to the J gene.                                                                                                                                                                                                                                             |
| j_germline_alignment_aa     | string                                      | Aligned J gene germline sequence.                                                                                                                                                                                                                                                                     |
| c_sequence_alignment_aa     | string                                      | Aligned portion of query sequence assigned to the constant region.                                                                                                                                                                                                                                    |
| c_germline_alignment_aa     | string                                      | Aligned constant region germline sequence.                                                                                                                                                                                                                                                            |
| fwr1_aa                     | string                                      | Amino acid sequence of the aligned FWR1 region.                                                                                                                                                                                                                                                       |
| cdr1_aa                     | string                                      | Amino acid sequence of the aligned CDR1 region.                                                                                                                                                                                                                                                       |
| fwr2_aa                     | string                                      | Amino acid sequence of the aligned FWR2 region.                                                                                                                                                                                                                                                       |
| cdr2_aa                     | string                                      | Amino acid sequence of the aligned CDR2 region.                                                                                                                                                                                                                                                       |
| fwr3_aa                     | string                                      | Amino acid sequence of the aligned FWR3 region.                                                                                                                                                                                                                                                       |
| cdr3_aa                     | string                                      | Amino acid sequence of the aligned CDR3 region.                                                                                                                                                                                                                                                       |
| fwr4_aa                     | string                                      | Amino acid sequence of the aligned FWR4 region.                                                                                                                                                                                                                                                       |
| junction_aa                 | string                                      | Junction region nucleotide sequence, where the junction is defined as the CDR3 plus the two flanking conserved amino acids.                                                                                                                                                                           |
| junction_aa_length          | integer                                     | Number of amino acids in the junction sequence.                                                                                                                                                                                                                                                       |
| v_score_aa                  | number                                      | Alignment score (Smith-Waterman) for the V gene.                                                                                                                                                                                                                                                      |
| j_score_aa                  | number                                      | Alignment score (Smith-Waterman) for the J gene alignment.                                                                                                                                                                                                                                            |
| c_score_aa                  | number                                      | Alignment score (Smith-Waterman) for the C gene alignment.                                                                                                                                                                                                                                            |
| v_cigar_aa                  | string                                      | CIGAR string for the V gene alignment.                                                                                                                                                                                                                                                                |
| j_cigar_aa                  | string                                      | CIGAR string for the J gene alignment.                                                                                                                                                                                                                                                                |
| c_cigar_aa                  | string                                      | CIGAR string for the C gene alignment.                                                                                                                                                                                                                                                                |
| v_support_aa                | string                                      | V gene alignment E-value as a string in scientific notation with two decimal places (e.g. `2.26e-141`).                                                                                                                                                                                               |
| j_support_aa                | string                                      | J gene alignment E-value as a string in scientific notation with two decimal places (e.g. `2.26e-141`).                                                                                                                                                                                               |
| c_support_aa                | string                                      | C gene alignment E-value as a string in scientific notation with two decimal places (e.g. `2.26e-141`).                                                                                                                                                                                               |
| v_identity_aa               | number                                      | Fractional identity for the V gene alignment.                                                                                                                                                                                                                                                         |
| j_identity_aa               | number                                      | Fractional identity for the J gene alignment.                                                                                                                                                                                                                                                         |
| c_identity_aa               | number                                      | Fractional identity for the C gene alignment.                                                                                                                                                                                                                                                         |
| v_sequence_start_aa         | integer                                     | Start position of the V gene in the query sequence, i.e. in `sequence_aa` (1-based closed interval).                                                                                                                                                                                                                         |
| v_sequence_end_aa           | integer                                     | End position of the V gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                           |
| j_sequence_start_aa         | integer                                     | Start position of the J gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                         |
| j_sequence_end_aa           | integer                                     | End position of the J gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                           |
| c_sequence_start_aa         | integer                                     | Start position of the C gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                         |
| c_sequence_end_aa           | integer                                     | End position of the C gene in the query sequence (1-based closed interval).                                                                                                                                                                                                                           |
| v_germline_start_aa         | integer                                     | Alignment start position in the V gene reference sequence (1-based closed interval).                                                                                                                                                                                                                  |
| v_germline_end_aa           | integer                                     | Alignment end position in the V gene reference sequence (1-based closed interval).                                                                                                                                                                                                                    |
| j_germline_start_aa         | integer                                     | Alignment start position in the J gene reference sequence (1-based closed interval).                                                                                                                                                                                                                  |
| j_germline_end_aa           | integer                                     | Alignment end position in the J gene reference sequence (1-based closed interval).                                                                                                                                                                                                                    |
| c_germline_start_aa         | integer                                     | Alignment start position in the C gene reference sequence (1-based closed interval).                                                                                                                                                                                                                  |
| c_germline_end_aa           | integer                                     | Alignment end position in the C gene reference sequence (1-based closed interval).                                                                                                                                                                                                                    |
| fwr1_start_aa               | integer                                     | FWR1 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                  |
| fwr1_end_aa                 | integer                                     | FWR1 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                    |
| cdr1_start_aa               | integer                                     | CDR1 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                  |
| cdr1_end_aa                 | integer                                     | CDR1 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                    |
| fwr2_start_aa               | integer                                     | FWR2 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                  |
| fwr2_end_aa                 | integer                                     | FWR2 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                    |
| cdr2_start_aa               | integer                                     | CDR2 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                  |
| cdr2_end_aa                 | integer                                     | CDR2 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                    |
| fwr3_start_aa               | integer                                     | FWR3 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                  |
| fwr3_end_aa                 | integer                                     | FWR3 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                    |
| cdr3_start_aa               | integer                                     | CDR3 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                  |
| cdr3_end_aa                 | integer                                     | CDR3 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                    |
| fwr4_start_aa               | integer                                     | FWR4 start position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                  |
| fwr4_end_aa                 | integer                                     | FWR4 end position in the query sequence (1-based closed interval).                                                                                                                                                                                                                                    |
| sequence_aa_scheme_cigar    | string                                      | CIGAR string defining sequence_alignment_aa to scheme alignment.                                                                                                                                                                                                                                      |
| scheme_residue_mapping      | dict[string, string]                        | Scheme numbering of sequence_alignment_aa - positions not present in this sequence are not included. In the CSV output it is saved as a base64-encoded JSON string.                                                                                                                                                          |
| positional_scheme_mapping   | dict[integer, string]                       | Mapping from absolute residue position in sequence_alignment_aa (0-based) to corresponding scheme position. In the CSV output it is saved as a base64-encoded JSON string.                                                                                                                                                   |
| c_numbering_scheme          | enum ["eu", "kabat", "imgt"]                | Numbering scheme of the constant region. Present only when c_scheme is set and the constant region is numbered (human IGHG1-4, IGKC, IGLC).                                                                                                                                                                        |
| c_scheme_residue_mapping    | dict[string, string]                        | Scheme numbering of the constant region - positions not present in this sequence are not included. In the CSV output it is saved as a base64-encoded JSON string.                                                                                                                                                           |
| c_positional_scheme_mapping | dict[integer, string]                       | Mapping from absolute residue position (0-based, same key space as positional_scheme_mapping) to corresponding constant region scheme position. In the CSV output it is saved as a base64-encoded JSON string.                                                                                                               |
| exc                         | string                                      | Exception (if any) thrown during ANARCI numbering. In the CSV output it is saved as a base64-encoded string.                                                                                                                                                                                                            |
| additional_validation_flags | dict[string, boolean]                       | JSON string containing additional validation flags. In the CSV output it is saved as a base64-encoded JSON string.                                                                                                                                                                                                           |
| query_sequence              | string                                      | The query sequence. (Optional: only available with --multiple-domains flag enabled)                                                                                                                                                                                                                   |
| segment_start               | integer                                     | Start position of the segment in query_sequence (1-based closed interval). (Optional: only available with --multiple-domains flag enabled)                                                                                                                                                            |
| segment_end                 | integer                                     | End position of the segment in query_sequence (1-based closed interval).  (Optional: only available with --multiple-domains flag enabled)                                                                                                                                                             |


#### Additional validation flags (AA)
Following table describes additional validation flags calculated alongside main fields. Last 5 flags regarding conserved residues apply only then using IMGT schema.

|                                           | AIRR fields required for calculation                                                                                                                                                       | Description                                                                                                                                                                                               |
| :---------------------------------------- | :----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | :-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| regions_aa_in_aligned_sequence_aa         | all <region>_aa (fwr1_aa_aa, cdr1_aa_aa, …); sequence_alignment_aa                                                                                                                         | True if all region_aa sequences, concatenated, are present in sequence_alignment_aa.                                                                                                                      |
| locus_as_in_v_gene                        | locus; v_call                                                                                                                                                                              | True if locus is consistent with the one specified in V gene (v_call).                                                                                                                                    |
| v_gene_alignment_aa                       | sequence; v_sequence_start_aa; v_sequence_end_aa; v_sequence_alignment_aa                                                                                                                  | True if v_sequence_alignment_aa is equal to substring in sequence from position v_sequence_start_aa to v_sequence_end_aa.                                                                                 |
| j_gene_alignment_aa                       | sequence; j_sequence_start_aa; j_sequence_end_aa; j_sequence_alignment_aa                                                                                                                  | True if j_sequence_alignment_aa is equal to substring in sequence from position j_sequence_start_aa to j_sequence_end_aa.                                                                                 |
| no_negative_offsets_inside_v_alignment_aa | fwr1_aa_start_aa; fwr1_aa_end_aa; cdr1_aa_start_aa; cdr1_aa_end_aa; fwr2_aa_start_aa; fwr2_aa_end_aa; cdr2_aa_start_aa; cdr2_aa_end_aa; fwr3_aa_start_aa; fwr3_aa_end_aa; cdr3_aa_start_aa | True if there is no negative (missing) offset inside V alignment, eg.: fwr1_aa_start_aa == 1; fwr1_aa_end_aa == 26; cdr1_aa_start_aa == -1; cdr1_aa_end_aa == 38.                                         |
| no_negative_offsets_inside_j_alignment_aa | cdr3_aa_end_aa; fwr4_aa_start_aa; fwr4_aa_end_aa                                                                                                                                           | True if there is no negative (missing) offset inside J alignment, eg.: cdr3_aa_end_aa == 117; fwr4_aa_start_aa == -1; fwr4_aa_end_aa == 128.                                                              |
| consecutive_offsets_aa                    | all <region>_start_aa and <region>_end_aa                                                                                                                                                  | True if consecutive region_start_aa and region_end_aa offsets are ascendant, and no region_start_aa is greater than corresponding region_end_aa.                                                          |
| no_empty_cdr3_aa                          | cdr3_aa                                                                                                                                                                                    | True if cdr3_aa is present.                                                                                                                                                                               |
| primary_sequence_in_sequence_alignment_aa | sequence_alignment_aa; scheme_residue_mapping                                                                                                                                              | True if concatenation of scheme_residue_mapping amino acids results in a sequence that is a part of sequence_alignment_aa and amino acids are in correct order.                                           |
| no_insertion_next_to_deletion_aa          | sequence_aa_scheme_cigar                                                                                                                                                                   | True if there are no insertions next to deletions - indicates correct CIGARs merging process.                                                                                                             |
| insertions_in_correct_places              | scheme_residue_mapping; numbering_scheme; locus                                                                                                                                            | True if insertions are on schema-allowed positions.                                                                                                                                                       |
| correct_fwr1_aa_offsets                   | sequence; v_sequence_start_aa; fwr1_aa_start_aa; fwr1_aa_end_aa; fwr1_aa                                                                                                                   | True if fwr1_aa is equal to substring in sequence cut from position fwr1_aa_start_aa up to fwr1_aa_end_aa. If fwr1_aa_start_aa is -1 (missing), v_sequence_start_aa is used as a starting offset instead. |
| correct_cdr1_aa_offsets                   | sequence; cdr1_aa_start_aa; cdr1_aa_end_aa; cdr1_aa                                                                                                                                        | True if cdr1_aa is equal to substring in sequence cut from position cdr1_aa_start_aa up to cdr1_aa_end_aa.                                                                                                |
| correct_fwr2_aa_offsets                   | sequence; fwr2_aa_start_aa; fwr2_aa_end_aa; fwr2_aa                                                                                                                                        | True if fwr2_aa is equal to substring in sequence cut from position fwr2_aa_start_aa up to fwr2_aa_end_aa.                                                                                                |
| correct_cdr2_aa_offsets                   | sequence; cdr2_aa_start_aa; cdr2_aa_end_aa; cdr2_aa                                                                                                                                        | True if cdr2_aa is equal to substring in sequence cut from position cdr2_aa_start_aa up to cdr2_aa_end_aa.                                                                                                |
| correct_fwr3_aa_offsets                   | sequence; fwr3_aa_start_aa; fwr3_aa_end_aa; fwr3_aa                                                                                                                                        | True if fwr3_aa is equal to substring in sequence cut from position fwr3_aa_start_aa up to fwr3_aa_end_aa.                                                                                                |
| correct_cdr3_aa_offsets                   | sequence; cdr3_aa_start_aa; cdr3_aa_end_aa; cdr3_aa                                                                                                                                        | True if cdr3_aa is equal to substring in sequence cut from position cdr3_aa_start_aa up to cdr3_aa_end_aa.                                                                                                |
| correct_fwr4_aa_offsets                   | sequence; j_sequence_end_aa; fwr4_aa_start_aa; fwr4_aa_end_aa; fwr4_aa                                                                                                                     | True if fwr4_aa is equal to substring in sequence cut from position fwr4_aa_start_aa up to fwr4_aa_end_aa. If fwr4_aa_end_aa is -1 (missing), j_sequence_end_aa is used as an ending offset instead.      |
| no_empty_fwr1_aa_in_v                     | v_sequence_alignment_aa; fwr1_aa                                                                                                                                                           | True if fwr1_aa is present.                                                                                                                                                                               |
| no_empty_cdr1_aa_in_v                     | v_sequence_alignment_aa; cdr1_aa                                                                                                                                                           | True if cdr1_aa is present.                                                                                                                                                                               |
| no_empty_fwr2_aa_in_v                     | v_sequence_alignment_aa; fwr2_aa                                                                                                                                                           | True if fwr2_aa is present.                                                                                                                                                                               |
| no_empty_cdr2_aa_in_v                     | v_sequence_alignment_aa; cdr2_aa                                                                                                                                                           | True if cdr2_aa is present.                                                                                                                                                                               |
| no_empty_fwr3_aa_in_v                     | v_sequence_alignment_aa; fwr3_aa                                                                                                                                                           | True if fwr3_aa is present.                                                                                                                                                                               |
| no_empty_fwr4_aa_in_j                     | j_sequence_alignment_aa; fwr4_aa                                                                                                                                                           | True if fwr4_aa is present.                                                                                                                                                                               |
| conserved_C23_present                     | scheme_residue_mapping                                                                                                                                                                     | True if conserved Cysteine on IMGT position 23 is present.                                                                                                                                                |
| conserved_W41_present                     | scheme_residue_mapping                                                                                                                                                                     | True if conserved Tryptophan on IMGT position 41 is present.                                                                                                                                              |
| conserved_C104_present                    | scheme_residue_mapping                                                                                                                                                                     | True if conserved Cysteine on IMGT position 104 is present.                                                                                                                                               |
| conserved_W118_heavy_present              | scheme_residue_mapping                                                                                                                                                                     | True if conserved Tryptophan on IMGT position 118 is present (heavy chain only).                                                                                                                          |
| conserved_F118_light_present              | scheme_residue_mapping                                                                                                                                                                     | True if conserved Phenylalanine on IMGT position 118 is present (light chain only).                                                                                                                       |

## Examples
Sample usage of the software is presented at https://colab.research.google.com/drive/1xKO4udsX5gmnY88eDKWsQaUnHsLuFwVA?usp=sharing.
To give users the ability to use RIOT with a custom database, we provide google colab script which showcases how to build a custom germline database for RIOT. It is available at https://colab.research.google.com/drive/1VCStUKgZ1ggi2Xf5YV7hFWHxxzP29BjK?usp=sharing.


## Development

RIOT uses prefiltering module written in Rust, which requires some extra steps to install from source.

```
# Install Poetry

curl -sSL https://install.python-poetry.org | python3 - --version 1.7.1

# Add `export PATH="/root/.local/bin:$PATH"` to your shell configuration file.****

# Download and run the Rust installation script
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y

# Restart shell to reload PATH

# Verify the installation
!poetry --version
!rustc --version
!cargo --version

git clone https://github.com/NaturalAntibody/riot_na
cd riot_na

poetry install
poetry run maturin develop -r
poetry install
```

## Citing this work
The code and data in this package is based on the following paper <*we release the paper once it clears peer review*>. If you use it, please cite:
```
@misc{riot,
      title={RIOT - Rapid Immunoglobulin Overview Tool - rapid annotation of nucleotide and amino acid immunoglobulin sequences using an open germline database.},
      author={Paweł Dudzic, Bartosz Janusz, Tadeusz Satława, Dawid Chomicz, Tomasz Gawłowski, Rafał Grabowski, Przemysław Jóźwiak, Mateusz Tarkowski, Maciej Mycielski, Sonia Wróbel, Konrad Krawczyk*},

}
```
