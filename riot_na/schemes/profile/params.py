"""Profile building parameters. Defaults are starting points for tuning (docs/implementation_details.md, "Parameters")."""

from dataclasses import dataclass
from typing import Literal

PseudocountMode = Literal["background", "blosum62"]
# CDR segments of Kabat/Chothia/Martin where loop length changes are absorbed: riot's CDR regions of the scheme, or the
# union of the Kabat and Chothia CDR definitions (H1 26-35, H2 50-65, H3 95-102, L1 24-34, L2 50-56, L3 89-97)
SegmentRanges = Literal["riot", "union"]
WeightScaling = Literal["neff", "n"]


@dataclass(frozen=True)
class ProfileParams:  # pylint: disable=too-many-instance-attributes
    # --- emissions: p = (S f + beta g) / (S + beta), f = weighted germline residue frequencies of the column,
    # S = emission_strength x fraction of germline weight with a residue on the column, g = pseudocount distribution:
    # background q ("background", HMMER-like) or sum_b f(b) P(a|b) from BLOSUM62 ("blosum62", PSI-BLAST-like).
    # Counts are not N_eff based: germline N_eff = exp(mean column entropy) is ~2, which made the pseudocounts
    # dominate (docs/implementation_details.md, v4). beta / (S + beta) acts as the mutation admixture of a fully covered column.
    pseudocount_mode: PseudocountMode = "blosum62"
    emission_strength: float = 40.0
    # CDR1/CDR2/CDR3 germline emissions are weaker: CDRs carry most mutations and humanized antibodies graft CDRs
    # emission strength of framework columns whose germlines are (>= 99%) Cys or Trp: the canonical anchors (IMGT C23, W41,
    # C104, W118 and their Kabat/Chothia/Martin counterparts). 0 = off (they use emission_strength)
    anchor_emission_strength: float = 0.0
    segment_emission_strength: float = 20.0
    segment_ranges: SegmentRanges = "union"  # pending user decision (docs/PLAN.md Q1)
    pseudocount_strength: float = 10.0
    # --- sequence weights
    weight_scaling: WeightScaling = "neff"
    # --- framework transitions: germline transition fractions scaled to this count, plus Dirichlet priors
    # (HMMER3-style starting values). Independent of N_eff, so framework indel costs do not depend on germline
    # redundancy (docs/implementation_details.md, v2/v4).
    transition_strength: float = 200.0
    prior_mm: float = 0.7939
    prior_mi: float = 0.0278
    prior_md: float = 0.0135
    # prior_md is multiplied by this where no germline has a deletion on the column (1.0 = off). IMGT germlines only gap
    # a few framework columns (FR1 position 10, FR3 73), so an unseen framework deletion should be much rarer than the prior
    prior_md_unseen_scale: float = 1.0
    # the same for framework columns next to a CDR (the `boundary_width` columns before and after each CDR segment): loop
    # indels belong to the CDR, so an unseen framework deletion there is the HMM's version of riot's CDR smoothing (min
    # with prior_md_unseen_scale; 1.0 = off)
    boundary_md_scale: float = 1.0
    # the same for framework insertions: prior_mi (insert state after a framework column) is multiplied by prior_mi_scale on
    # every framework column, and by boundary_mi_scale (min) on the `boundary_width` columns next to a CDR. IMGT frameworks
    # have no insertion slots in any germline, so an unseen framework insertion should be rarer than the prior (1.0 = off)
    prior_mi_scale: float = 1.0
    boundary_mi_scale: float = 1.0
    # prior_mi is multiplied by this on the first framework column after each CDR segment, so a tandem-repeat-like loop
    # insertion that CDR chains do not take is placed right at the CDR end (x.1) instead of further into the framework
    cdr_exit_mi_scale: float = 1.0
    boundary_width: int = 3
    prior_im: float = 0.1551
    prior_ii: float = 0.1331
    prior_dm: float = 0.9002
    prior_dd: float = 0.5630
    # --- CDR1/CDR2 segments
    # shrinkage of per-length emissions towards emissions pooled over all lengths
    segment_shrinkage: float = 2.0
    # probability mass of segment lengths not seen in germlines (somatic indels), spread uniformly
    segment_novel_length_mass: float = 0.3
    # extra chain lengths above the longest germline loop before the unbounded insert state takes over
    segment_extra_lengths: int = 2
    # unbounded insert state of segments
    segment_insert_extend: float = 0.5
    # True: CDR1/CDR2 are free-length loops like CDR3, without germline information (D27): flat length prior over all
    # chain lengths, flat emissions. The scheme rule still lays out the labels for each length; the framework columns on
    # both sides decide where the loop starts and ends, so loop residues can no longer be traded against framework
    # indels (IMGT-1 FR1 position 26, IMGT-3 four CDR2 residues as FR3 insertions)
    flat_cdr_loops: bool = False
    # --- CDR3 segment
    # CDR3 lengths 0..n+H (H = longest J head in the segment) have explicit chains with a flat prior, longer loops
    # take the unbounded insert branch with this probability
    cdr3_long_mass: float = 0.2
    cdr3_insert_extend: float = 0.9
    # probability that a CDR3 residue at a V tail / J head offset is germline encoded (vs N/D/P additions)
    cdr3_v_trust: float = 0.5
    cdr3_j_trust: float = 0.5
    # --- termini: cost (nats) per scheme position skipped by a truncated start / end
    truncation_cost_per_position: float = 0.3
    # cost (nats) of a truncated end (query ends before the last scheme position), the same wherever it ends. A cost per
    # skipped position would favour later exits and push the last residues of a query ending inside a CDR into the
    # next framework (Q5, docs/implementation_details.md "Termini")
    truncated_end_cost: float = 1.0
    # extra cost of a truncated end in a framework: a query ending inside a CDR (V-only sequences, reads ending in
    # CDR3) is far more common than one ending in the middle of a framework, and a query reaching a framework normally
    # shows several of its residues. Without it, a V tail ending in F/W was read as Phe/Trp118 (Q5)
    truncated_end_framework_cost: float = 3.0
    # --- C domain models: cost (nats) per free N-flank residue before the domain, 0 = free flank (V domains)
    flank_cost: float = 0.0
    # C domain models: highest probability of extending an insertion (1 = learned from rows); a long insertion must cost
    # more than leaving the residues as flank (e.g. the hinge in front of CH2 looks like a domain start)
    max_insert_extension: float = 1.0
    # C domain models: prior weight of every number of IMGT insertions before position 1 (0 ... 8), added to the observed counts
    prior_lead: float = 0.5
    # --- query window around the SSW V/J hit (the domain SSW assigned), padded on both sides; without a J hit the
    # window ends no_j_extension residues after the V germline end
    window_padding: int = 15
    window_no_j_extension: int = 60
    # True: the scheme alignment runs only on the part of the query the assigned germlines span: from where V germline position 1
    # would be to where the J germline would end, or to where the V germline would end when SSW found no J hit; no padding, no
    # extension, so nothing beyond what SSW assigned is numbered. False: the window above (padded; without a J hit V end + 60)
    strict_scheme_alignment: bool = False


DEFAULT_PARAMS = ProfileParams()
