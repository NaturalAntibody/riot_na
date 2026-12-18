"""
Glocal Viterbi over a ProfileModel (docs/implementation_details.md, "Termini", "Decoding").

The model is a DAG apart from the self-loops of insert states, so states are processed in model order with whole
vectors over query rows i = 0..L (residues consumed). For a state s:

    emitting:  V[s, i] = e_s(x_i) + max_p (V[p, i-1] + t_ps)
    silent:    V[s, i] = max_p (V[p, i] + t_ps)
    insert (emits log-odds 0, self-loop c):  V[s, i] = max(a[i], V[s, i-1] + c) = i c + cummax_j (a[j] - j c)

Begin states: B is reachable after any number of free N-flank residues (V[B, i] = 0, or i x c if the state has a
self_loop c: a cost per flank residue); B0 only at i = 0, so a truncated
start never drops query residues. End states: E is followed by free C-flank residues; E0 only at i = L.
"""

from dataclasses import dataclass

import numpy as np

from riot_na.schemes.profile.estimation import AA_INDEX, ALPHABET
from riot_na.schemes.profile.model import EMITTING_KINDS, NEG_INF, ProfileModel


@dataclass
class ViterbiResult:
    score: float
    q_start: int  # first query residue aligned to the profile (0-based)
    q_end: int  # one past the last aligned query residue
    alignment_str: str  # scheme-space ops: M/D/I, N for positions before a truncated start
    path: list[tuple[int, int]]  # (state index, query residue index or -1 for silent states)


def encode(query: str) -> np.ndarray:
    unknown = len(ALPHABET)
    return np.array([AA_INDEX.get(aa, unknown) for aa in query.upper()], dtype=np.int64)


class _Compiled:
    """Per-model arrays reused across queries."""

    def __init__(self, model: ProfileModel):
        self.model = model
        self.emissions = model.emission_matrix()
        self.preds = [
            (
                np.array([p for p, _, _ in state.preds], dtype=np.int64),
                np.array([t for _, t, _ in state.preds], dtype=np.float64),
            )
            for state in model.states
        ]


_COMPILED: dict[int, _Compiled] = {}


def _compiled(model: ProfileModel) -> _Compiled:
    key = id(model)
    if key not in _COMPILED or _COMPILED[key].model is not model:
        _COMPILED[key] = _Compiled(model)
    return _COMPILED[key]


def viterbi(  # pylint: disable=too-many-locals,too-many-branches,too-many-statements
    model: ProfileModel, query: str
) -> ViterbiResult:
    compiled = _compiled(model)
    states = model.states
    x = encode(query)
    length = len(x)
    n_states = len(states)

    scores = np.full((n_states, length + 1), NEG_INF)
    pointers = np.zeros((n_states, length + 1), dtype=np.int32)
    loops = np.zeros((n_states, length + 1), dtype=bool)
    rows = np.arange(length + 1, dtype=np.float64)

    for s, state in enumerate(states):
        pred_index, pred_logp = compiled.preds[s]
        kind = state.kind
        if kind == "B":
            # free N-flank residues, unless the state has a flank cost (log probability per residue, C domain models)
            scores[s] = 0.0 if state.self_loop == NEG_INF else rows * state.self_loop
            continue
        if kind == "B0":
            scores[s, 0] = 0.0
            continue
        if pred_index.size == 0:
            continue

        if kind in EMITTING_KINDS:
            candidates = scores[pred_index, :-1] + pred_logp[:, None]  # predecessors at row i-1
            best = candidates.argmax(axis=0)
            entered = np.full(length + 1, NEG_INF)
            entered[1:] = candidates[best, np.arange(length)]
            pointers[s, 1:] = best
            if kind == "M":
                entered[1:] += compiled.emissions[s, x]
                scores[s] = entered
            else:
                c = state.self_loop
                with np.errstate(invalid="ignore"):
                    value = rows * c + np.maximum.accumulate(entered - rows * c)
                value[np.isnan(value)] = NEG_INF
                scores[s] = value
                loops[s, 1:] = value[:-1] + c > entered[1:]
        else:
            candidates = scores[pred_index] + pred_logp[:, None]  # predecessors at the same row
            best = candidates.argmax(axis=0)
            pointers[s] = best
            scores[s] = candidates[best, np.arange(length + 1)]
            if kind == "E0":
                scores[s, :length] = NEG_INF

    end_scores = scores[model.end]
    end_row = int(end_scores.argmax())
    end_score, end_state = end_scores[end_row], model.end
    if scores[model.end_truncated, length] > end_score:
        end_score, end_state, end_row = scores[model.end_truncated, length], model.end_truncated, length
    if end_score == NEG_INF:
        raise ValueError("no path through the profile")

    # traceback
    path: list[tuple[int, int]] = []
    edge_ops: list[str] = []
    s, i = end_state, end_row
    while states[s].kind not in ("B", "B0"):
        state = states[s]
        if state.kind in EMITTING_KINDS:
            path.append((s, i - 1))
            if loops[s, i]:
                edge_ops.append("")
                i -= 1
                continue
            pred, _, ops = state.preds[pointers[s, i]]
            edge_ops.append(ops)
            s, i = pred, i - 1
        else:
            path.append((s, -1))
            pred, _, ops = state.preds[pointers[s, i]]
            edge_ops.append(ops)
            s = pred
    path.reverse()
    edge_ops.reverse()

    alignment = "".join(ops + states[s].ops for (s, _), ops in zip(path, edge_ops))
    residues = [i for _, i in path if i >= 0]
    q_start = residues[0] if residues else i
    q_end = residues[-1] + 1 if residues else i
    assert residues == list(range(q_start, q_end)), "aligned residues are not contiguous"
    return ViterbiResult(score=float(end_score), q_start=q_start, q_end=q_end, alignment_str=alignment, path=path)
