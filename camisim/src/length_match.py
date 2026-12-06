"""Sample CAMISIM gsa contigs so their length distribution matches the IBD cohort.

Replaces the window() + --target chain in camisim_analysis/src/filter_and_dedup.py.
Nothing is cut: every returned contig is a whole CAMISIM gold-standard contig. That
chain existed to compensate for a pooled gsa that came out too complete (694 near-
complete genomes on the 6 Sep 2026 run); with per-sample gold standards the
simulation produces cohort-like fragments directly and no windowing is needed.

N is not chosen. It is the largest sample for which every bin can be filled at the
IBD proportion, so it is a property of the simulation rather than of an earlier run.

The upper end of the matched range is DISCOVERED per run, not hardcoded. N is stable
as the range widens and then falls off a cliff once the pool runs out of long
contigs (on the published benchmark: 4697 at 50 kb, 474 at 60 kb, impossible at
90 kb). discover_tail() reports the whole curve and picks the last boundary before
the cliff, so a run that does reach the cohort's tail keeps it.
"""

from __future__ import annotations

import collections
import random
from typing import Iterable, NamedTuple

MIN_LEN: int = 5000

# Candidate bin edges: narrow where IBD contigs are dense, wider in the tail, so no
# single sparse bin alone caps N. discover_tail() truncates this ladder.
EDGE_LADDER: tuple[int, ...] = (
    5000, 5500, 6000, 6500, 7000, 8000, 9000, 10000, 11500, 13000,
    15000, 17500, 20000, 25000, 30000, 40000, 50000, 60000, 75000,
    90000, 110000, 140000, 200000,
)

# A boundary is acceptable while N stays at least this fraction of its best value.
# Everything past the cliff fails it by an order of magnitude, so the exact value
# is not delicate.
VIABLE_FRACTION: float = 0.8


class BinRow(NamedTuple):
    lo: int
    hi: int
    ibd_share: float
    pool_have: int
    drawn: int


class TailRow(NamedTuple):
    tail: int
    n: int | None            # None when a bin inside the range is empty
    ibd_covered: float
    binding_lo: int | None
    binding_hi: int | None


class MatchReport(NamedTuple):
    n: int
    tail: int
    rows: tuple[BinRow, ...]
    tail_curve: tuple[TailRow, ...]
    binding_lo: int
    binding_hi: int
    n_above_tail: int
    ibd_above_tail_share: float


def bin_of(length: int, edges: tuple[int, ...]) -> int | None:
    """Index of the bin containing `length`; None if at or above the last edge."""
    for i in range(len(edges) - 1):
        if edges[i] <= length < edges[i + 1]:
            return i
    return None


def _capacity(pool_lengths: Iterable[int], ibd_lengths: Iterable[int],
              edges: tuple[int, ...]) -> tuple[int | None, int | None, float]:
    """Largest N this pool sustains over `edges`, and which bin binds."""
    tail = edges[-1]
    ibd = list(ibd_lengths)
    inside = [v for v in ibd if MIN_LEN <= v < tail]
    if not inside:
        return None, None, 0.0
    hist = collections.Counter(bin_of(v, edges) for v in inside)
    share = {b: n / len(inside) for b, n in hist.items()}
    have = collections.Counter(
        bin_of(v, edges) for v in pool_lengths if MIN_LEN <= v < tail)
    covered = len(inside) / len(ibd)
    if any(have.get(b, 0) == 0 for b in share):
        return None, None, covered
    binding = min(share, key=lambda b: have[b] / share[b])
    return int(min(have[b] / share[b] for b in share)), binding, covered


def discover_tail(pool_lengths: Iterable[int], ibd_lengths: Iterable[int],
                  ladder: tuple[int, ...] = EDGE_LADDER
                  ) -> tuple[int, tuple[TailRow, ...]]:
    """Pick the widest matched range this pool supports, and return the full curve.

    Reported rather than tuned: the curve goes into the run report so the choice is
    visible and a reviewer can see where the simulation stopped reaching.
    """
    lengths = list(pool_lengths)
    curve: list[TailRow] = []
    for k in range(3, len(ladder)):
        edges = ladder[:k + 1]
        n, binding, covered = _capacity(lengths, ibd_lengths, edges)
        curve.append(TailRow(
            tail=edges[-1], n=n, ibd_covered=covered,
            binding_lo=edges[binding] if binding is not None else None,
            binding_hi=edges[binding + 1] if binding is not None else None))
    viable = [r for r in curve if r.n]
    if not viable:
        raise ValueError("no usable matched range; the pool is empty in every bin")
    best = max(r.n for r in viable)
    keep = [r for r in viable if r.n >= VIABLE_FRACTION * best]
    return max(r.tail for r in keep), tuple(curve)


def _pick(candidates: list[str], want: int, rng: random.Random,
          taxon: dict[str, object], source: dict[str, object],
          seen_taxon: set[object], seen_source: set[object]) -> list[str]:
    """Take `want` contigs from one length bin, favouring unseen genera then genomes.

    The bin COUNT is what makes the length match exact; which contigs fill it is
    free. Spending that freedom on coverage keeps all 200 genera and nearly every
    genome at no cost to the length distribution. Plain random choice drops genera,
    and a genus reduced to one contig cannot be scored at all.
    """
    pool = candidates[:]
    # Full permutation first, then a STABLE sort by rank: the permutation survives
    # within each rank, so the draw is uniform random inside every tier. Skipping
    # the shuffle would leave sort() preserving FASTA order, biasing the sample
    # toward whichever genomes CAMISIM wrote first.
    rng.shuffle(pool)
    pool.sort(key=lambda c: 0 if taxon.get(c) not in seen_taxon
              else (1 if source.get(c) not in seen_source else 2))
    picked = pool[:want]
    for c in picked:
        seen_taxon.add(taxon.get(c))
        seen_source.add(source.get(c))
    return picked


def length_matched_sample(pool: dict[str, int], ibd_lengths: Iterable[int], seed: int,
                          taxon: dict[str, object], source: dict[str, object],
                          tail: int | None = None,
                          ladder: tuple[int, ...] = EDGE_LADDER,
                          n_target: int | None = None
                          ) -> tuple[list[str], MatchReport]:
    """Draw from `pool` (contig name -> length) to reproduce the IBD length shape.

    `taxon` and `source` map contig name -> genus and -> source genome; they steer
    the within-bin choice so the sample keeps the ground truth it is scored against.
    `tail` overrides the discovered upper boundary; pass None to discover it.

    `n_target` draws a SMALLER sample than the pool could sustain, at the same shape.
    Its one legitimate use is a COMMON N across runs: AMI and ARI depend on how many
    contigs and clusters a partition covers, so runs of different size are not
    directly comparable. Asking for more than the capacity is an error, never a
    silent shortfall -- the shape could not have been held.

    Sampling is without replacement. Raises ValueError rather than silently
    returning a mismatched sample.
    """
    ibd = list(ibd_lengths)
    chosen_tail, curve = discover_tail(pool.values(), ibd, ladder)
    if tail is not None:
        chosen_tail = tail
    edges = tuple(e for e in ladder if e <= chosen_tail)
    if len(edges) < 3 or edges[-1] != chosen_tail:
        raise ValueError(f"tail {chosen_tail} is not on the edge ladder")

    inside = [v for v in ibd if MIN_LEN <= v < chosen_tail]
    if not inside:
        raise ValueError(f"no IBD contigs in [{MIN_LEN}, {chosen_tail})")
    above_share = sum(1 for v in ibd if v >= chosen_tail) / len(ibd)

    ibd_hist = collections.Counter(bin_of(v, edges) for v in inside)
    share = {b: n / len(inside) for b, n in ibd_hist.items()}

    by_bin: dict[int, list[str]] = collections.defaultdict(list)
    above: list[str] = []
    for name, ln in pool.items():
        if ln < MIN_LEN:
            continue
        if ln >= chosen_tail:
            above.append(name)
            continue
        by_bin[bin_of(ln, edges)].append(name)

    empty = sorted(b for b in share if not by_bin.get(b))
    if empty:
        spans = ", ".join(f"{edges[b]}-{edges[b + 1]}" for b in empty)
        raise ValueError(f"pool has no contigs in bin(s) {spans}; lower the tail")

    capacity = {b: len(by_bin[b]) / share[b] for b in share}
    binding = min(capacity, key=lambda b: capacity[b])
    n = int(capacity[binding])
    if n_target is not None:
        if n_target > n:
            raise ValueError(
                f"n_target={n_target} exceeds capacity {n}; the {edges[binding]}-"
                f"{edges[binding + 1]} bp bin holds only {len(by_bin[binding])} contigs "
                f"against an IBD share of {share[binding]:.4f}. The shape cannot be "
                f"held at that size.")
        n = n_target

    rng = random.Random(seed)
    sampled: list[str] = []
    rows: list[BinRow] = []
    seen_taxon: set[object] = set()
    seen_source: set[object] = set()
    for b in sorted(share):
        want = min(int(round(n * share[b])), len(by_bin[b]))  # rounding can overshoot
        picked = _pick(by_bin[b], want, rng, taxon, source, seen_taxon, seen_source)
        sampled += picked
        rows.append(BinRow(edges[b], edges[b + 1], share[b], len(by_bin[b]), want))

    # Contigs above the matched range enter at the cohort's OWN share above that
    # boundary, like every other bin -- never folded into the top bin, which would
    # inflate it with lengths that do not belong to it. When the boundary lands past
    # the cohort's longest contig that share is 0, so none are taken: the cohort has
    # nothing that long either, and including them would put lengths in the benchmark
    # that the cohort never exhibits.
    want_above = min(int(round(n * above_share)), len(above))
    if want_above:
        sampled += _pick(above, want_above, rng, taxon, source, seen_taxon, seen_source)

    report = MatchReport(
        n=len(sampled), tail=chosen_tail, rows=tuple(rows), tail_curve=curve,
        binding_lo=edges[binding], binding_hi=edges[binding + 1],
        n_above_tail=want_above, ibd_above_tail_share=above_share)
    return sorted(sampled), report
