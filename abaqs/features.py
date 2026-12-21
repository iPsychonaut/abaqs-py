"""Genomic feature representation and track-to-track overlap mapping.

Mirrors:
  org.mycocosm.framework.biology.{FeatureGeneric,FeatureModel,Locus,LocusKey}
  org.mycocosm.abaqs.compare_tracks.{FeaturePair,FeatureTrack,TrackToTrackMapping}

Parity target: upstream v1.1.0 (d10ff7d, 2026-12-18).

Behaviour reproduced from upstream on purpose:
  - A model feature built from an mRNA without CDS gets the CDS span
    ``Integer.MAX_VALUE .. Integer.MIN_VALUE``. It sorts last in its
    scaffold/strand index and stops the walk-back in
    ``_find_best_by_overlap``, so an overlapping pair at the end of that
    index is not detected.
  - Candidate pairs are ranked with the reversed comparator, so the
    lowest-overlap candidate is tried first.

Differences from upstream:
  - ``map_two_tracks_by_position_overlap`` and the per-locus index iterate
    features in ``feature_id`` order (GFF order). Upstream iterates a
    ``HashSet`` of objects with identity hash codes, so its order is not
    defined. The order only matters when two candidate pairs have exactly
    the same overlap, or two features have the same effective start.
    ``shuffle_seed`` replaces the order with a seeded shuffle, to test
    whether a result depends on it.
"""

from __future__ import annotations

import functools
import logging
import random
import time
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional

from abaqs.sequence import (
    GFF3Data, Gff3Record, Gff3Type, JAVA_INT_MAX, JAVA_INT_MIN, Strand,
)

logger = logging.getLogger(__name__)

# Upstream: PeriodicActivity(Duration.ofSeconds(15), ...) in the overlap mapping.
_PROGRESS_INTERVAL_SECONDS = 15.0


# ---------------------------------------------------------------------------
# LocusKey  (scaffold + strand, used as dict key)
# ---------------------------------------------------------------------------

class LocusKey:
    """Immutable key combining scaffold name and strand.

    Mirrors org.mycocosm.framework.biology.LocusKey.
    """

    __slots__ = ('scaffold', 'strand', '_hash')

    def __init__(self, scaffold: str, strand: Strand):
        self.scaffold = scaffold
        self.strand   = strand
        self._hash    = hash((scaffold, strand))

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, LocusKey):
            return NotImplemented
        return self.scaffold == other.scaffold and self.strand == other.strand

    def __hash__(self) -> int:
        return self._hash

    def __repr__(self) -> str:
        return f"LocusKey({self.scaffold!r}, {self.strand})"


# ---------------------------------------------------------------------------
# Feature  (combines FeatureGeneric + FeatureModel in a single class)
# ---------------------------------------------------------------------------

class Feature:
    """A genomic feature built from a GFF3 mRNA record.

    In *generic* mode  effective_start/end = genomic span (mRNA coords).
    In *model*   mode  effective_start/end = CDS span.

    Mirrors FeatureGeneric / FeatureModel.
    """

    def __init__(
        self,
        feature_id:      int,          # internal numeric id (from counter)
        name:            str,          # mRNA.id
        locus_key:       LocusKey,
        genomic_start:   int,
        genomic_end:     int,
        effective_start: int,
        effective_end:   int,
        exon_starts:     List[int],
        exon_ends:       List[int],
    ):
        self.feature_id      = feature_id
        self.name            = name
        self.locus_key       = locus_key
        self.genomic_start   = genomic_start
        self.genomic_end     = genomic_end
        self.effective_start = effective_start
        self.effective_end   = effective_end
        self.exon_starts     = exon_starts
        self.exon_ends       = exon_ends

    # ------------------------------------------------------------------
    # Factory
    # ------------------------------------------------------------------

    @staticmethod
    def from_gff3_mrna_generic(mrna: Gff3Record, feature_id: int) -> 'Feature':
        """Build a feature using exon span as the effective coordinates."""
        exon_segs = mrna.get_segments_by_type(Gff3Type.exon)
        starts = [s for s, _ in exon_segs]
        ends   = [e for _, e in exon_segs]
        lkey   = LocusKey(mrna.seqid, mrna.strand)
        return Feature(
            feature_id      = feature_id,
            name            = mrna.id,
            locus_key       = lkey,
            genomic_start   = mrna.start,
            genomic_end     = mrna.end,
            effective_start = mrna.start,
            effective_end   = mrna.end,
            exon_starts     = starts,
            exon_ends       = ends,
        )

    @staticmethod
    def model_segments(mrna: Gff3Record) -> tuple:
        """``(exon starts, exon ends, CDS start, CDS end, has CDS)`` of an mRNA."""
        exon_segs = mrna.get_segments_by_type(Gff3Type.exon)
        starts = [s for s, _ in exon_segs]
        ends   = [e for _, e in exon_segs]
        cds = mrna.get_all_by_type(Gff3Type.CDS)
        if not cds:
            # Upstream sentinels when the mRNA has no CDS.
            return starts, ends, JAVA_INT_MAX, JAVA_INT_MIN, False
        return (starts, ends, min([r.start for r in cds]), max([r.end for r in cds]), True)

    @staticmethod
    def from_gff3_mrna_model(mrna: Gff3Record, feature_id: int,
                             segments: Optional[tuple] = None,
                             locus_key: Optional[LocusKey] = None) -> 'Feature':
        """Build a feature using CDS span as the effective coordinates.

        ``locus_key``, when given, is the key of the scaffold and strand of
        ``mrna``; it lets a caller share one key among the features of a locus.
        """
        if segments is None:
            segments = Feature.model_segments(mrna)
        starts, ends, cds_start, cds_end, _has_cds = segments
        lkey = locus_key if locus_key is not None else LocusKey(mrna.seqid, mrna.strand)
        return Feature(
            feature_id      = feature_id,
            name            = mrna.id,
            locus_key       = lkey,
            genomic_start   = mrna.start,
            genomic_end     = mrna.end,
            effective_start = cds_start,
            effective_end   = cds_end,
            exon_starts     = starts,
            exon_ends       = ends,
        )

    # ------------------------------------------------------------------
    # Overlap computation
    # ------------------------------------------------------------------

    def compute_overlap(self, other: 'Feature') -> float:
        """Normalized overlap in [0, 1].

        0.0  = no overlap; 1.0 = identical span.
        Only meaningful for same scaffold + strand.
        Mirrors FeatureGeneric.computeOverlap().
        """
        if (self.locus_key.scaffold != other.locus_key.scaffold or
                self.locus_key.strand != other.locus_key.strand):
            return 0.0
        a_from = min(self.effective_start, self.effective_end)
        a_to   = max(self.effective_start, self.effective_end)
        b_from = min(other.effective_start, other.effective_end)
        b_to   = max(other.effective_start, other.effective_end)
        if a_from < b_to and a_to > b_from:
            base    = max(a_to, b_to) - min(a_from, b_from)
            overlap = min(a_to, b_to) - max(a_from, b_from)
            return overlap / base
        return 0.0

    def __repr__(self) -> str:
        return (f"Feature(id={self.feature_id}, name={self.name!r}, "
                f"eff=[{self.effective_start},{self.effective_end}])")


# ---------------------------------------------------------------------------
# FeaturePair
# ---------------------------------------------------------------------------

@dataclass
class FeaturePair:
    """A matched pair (A, B) with their overlap ratio.

    Mirrors org.mycocosm.abaqs.compare_tracks.FeaturePair.
    """
    a: Feature
    b: Feature
    overlap: float

    @staticmethod
    def compare_by_overlap_desc(p1: 'FeaturePair', p2: 'FeaturePair') -> int:
        """Comparator: descending overlap (higher overlap = earlier in sort).

        Double.compare(f2.overlap, f1.overlap)
        """
        if p2.overlap < p1.overlap:
            return -1
        if p2.overlap > p1.overlap:
            return 1
        return 0


# ---------------------------------------------------------------------------
# TrackToTrackMapping
# ---------------------------------------------------------------------------

@dataclass
class TrackToTrackMapping:
    """Result of mapping two feature tracks by positional overlap.

    Mirrors org.mycocosm.abaqs.compare_tracks.TrackToTrackMapping.
    """
    mapped_pairs:    List[FeaturePair]
    side_a_not_mapped: List[Feature]
    side_b_not_mapped: List[Feature]

    def percent_mapped(self) -> float:
        total = (len(self.mapped_pairs)
                 + len(self.side_a_not_mapped)
                 + len(self.side_b_not_mapped))
        return len(self.mapped_pairs) / total if total else 0.0


# ---------------------------------------------------------------------------
# FeatureTrack
# ---------------------------------------------------------------------------

class FeatureTrack:
    """A set of genomic features with a spatial index for overlap queries.

    Mirrors org.mycocosm.abaqs.compare_tracks.FeatureTrack.
    """

    def __init__(self, name: str, model_mode: bool = True):
        self.name       = name
        self.model_mode = model_mode          # True → use CDS coords
        self.features:  List[Feature] = []    # in feature_id order
        self._index:    Dict[LocusKey, List[Feature]] = {}  # sorted by eff_start

    # ------------------------------------------------------------------
    # Factory
    # ------------------------------------------------------------------

    @staticmethod
    def create_from_gff3(gff3: GFF3Data, name: str = 'track',
                         model: bool = True,
                         shuffle_seed: Optional[int] = None,
                         skip_without_cds: bool = False) -> 'FeatureTrack':
        """Build a track from all mRNA records in *gff3*.

        Mirrors FeatureTrack.createTrackFromGff3Data(). ``skip_without_cds``
        is not upstream behaviour: it leaves out mRNAs that have no CDS,
        which upstream adds with an empty CDS span.
        """
        return FeatureTrack.create_from_mrnas(
            gff3.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA),
            name, model, shuffle_seed, skip_without_cds)

    @staticmethod
    def create_from_mrnas(mrnas: List[Gff3Record], name: str = 'track',
                          model: bool = True,
                          shuffle_seed: Optional[int] = None,
                          skip_without_cds: bool = False,
                          segment_cache: Optional[Dict[int, tuple]] = None) -> 'FeatureTrack':
        """Build a track from mRNA records, in the given order.

        ``segment_cache`` maps ``id(mrna)`` to ``Feature.model_segments(mrna)``
        and is filled on demand. It lets a caller that builds several tracks
        from the same records read the exon and CDS segments once.
        """
        track    = FeatureTrack(name, model)
        counter  = 0
        # One LocusKey per scaffold and strand. Strand members are single
        # objects, so id() identifies them.
        locus_keys: Dict[tuple, LocusKey] = {}
        for mrna in mrnas:
            segments = None
            if model:
                if segment_cache is not None:
                    segments = segment_cache.get(id(mrna))
                    if segments is None:
                        segments = segment_cache[id(mrna)] = Feature.model_segments(mrna)
                else:
                    segments = Feature.model_segments(mrna)
                if skip_without_cds and not segments[4]:
                    continue
            elif skip_without_cds and not mrna.get_segments_by_type(Gff3Type.CDS):
                continue
            counter += 1
            if model:
                where = (mrna.seqid, id(mrna.strand))
                lkey = locus_keys.get(where)
                if lkey is None:
                    lkey = locus_keys[where] = LocusKey(mrna.seqid, mrna.strand)
                feat = Feature.from_gff3_mrna_model(mrna, counter, segments, lkey)
            else:
                feat = Feature.from_gff3_mrna_generic(mrna, counter)
            track.features.append(feat)
        if shuffle_seed is not None:
            random.Random(shuffle_seed).shuffle(track.features)
        track._build_index()
        return track

    def _build_index(self) -> None:
        """Create spatial index: LocusKey → features sorted by effective_start.

        Mirrors FeatureTrack.createFeaturesIndex().
        """
        tmp: Dict[LocusKey, List[Feature]] = {}
        for feat in self.features:
            lk = feat.locus_key
            if lk not in tmp:
                tmp[lk] = []
            tmp[lk].append(feat)
        self._index = {lk: sorted(feats, key=lambda f: f.effective_start)
                       for lk, feats in tmp.items()}

    # ------------------------------------------------------------------
    # Track-to-track overlap mapping
    # ------------------------------------------------------------------

    @staticmethod
    def map_two_tracks_by_position_overlap(
        track_a: 'FeatureTrack',
        track_b: 'FeatureTrack',
        best_pair_comparator: Callable[[FeaturePair, FeaturePair], int],
        report_progress: Optional[Callable[[int, int, int], None]] = None,
    ) -> TrackToTrackMapping:
        """Bidirectional greedy overlap mapping with displacement.

        Mirrors FeatureTrack.mapTwoTracksByPositionOverlap().

        ``report_progress`` stands for the logger that upstream passes in
        verbose runs. It is called with the number of processed features,
        the number of features of track A and the number of mapped pairs:
        when more than 15 seconds have passed since the last call, and once
        at the end. The first number includes features that were taken up
        again after a displacement, so it can be higher than the second.

        ``best_pair_comparator(p1, p2)`` should return < 0 when p1 is
        "preferred" over p2 (i.e. should survive a displacement contest).
        For isoform detection the caller passes compareByOverlapDesc so that
        lower-overlap pairs are "preferred" (more conservative detection).
        """
        mapped_pairs:          Dict[int, FeaturePair] = {}  # id(feat_b) → pair
        side_a_list:           List[Feature]           = list(track_a.features)

        total = len(side_a_list)
        processed = 0
        last_report = time.monotonic()

        while side_a_list:
            next_reconsider: List[Feature] = []
            for feat_a in side_a_list:
                pair = track_b._find_best_by_overlap(
                    feat_a, mapped_pairs, next_reconsider, best_pair_comparator
                )
                if pair is not None:
                    mapped_pairs[id(pair.b)] = pair
                if report_progress is not None:
                    processed += 1
                    if time.monotonic() - last_report > _PROGRESS_INTERVAL_SECONDS:
                        report_progress(processed, total, len(mapped_pairs))
                        last_report = time.monotonic()
            side_a_list = next_reconsider
        if report_progress is not None:
            report_progress(processed, total, len(mapped_pairs))

        all_pairs  = list(mapped_pairs.values())
        mapped_a   = {id(p.a) for p in all_pairs}
        mapped_b   = {id(p.b) for p in all_pairs}
        not_a      = [f for f in track_a.features if id(f) not in mapped_a]
        not_b      = [f for f in track_b.features if id(f) not in mapped_b]

        return TrackToTrackMapping(all_pairs, not_a, not_b)

    def _find_best_by_overlap(
        self,
        feat_a: Feature,
        mapped_pairs: Dict[int, FeaturePair],
        reconsider_queue: List[Feature],
        comparator: Callable[[FeaturePair, FeaturePair], int],
    ) -> Optional[FeaturePair]:
        """Find best matching feature in this track for *feat_a*.

        Mirrors FeatureTrack.findBestFeatureByOverlap().
        Uses the same binary-search + walk-back algorithm as the Java code.
        """
        segment = self._index.get(feat_a.locus_key)
        if not segment:
            return None
        n = len(segment)

        # ---- binary search for insertion point of feat_a.effective_end ----
        feature_end = feat_a.effective_end
        left  = 0
        right = n - 1
        mid   = left + (right - left) // 2

        found = False
        while not found:
            if left >= right - 1:
                found = True
                mid   = right
            else:
                mid_start  = segment[mid].effective_start
                down_start = segment[mid - 1].effective_start
                if down_start < feature_end and mid_start >= feature_end:
                    found = True
                elif down_start < feature_end and mid_start < feature_end:
                    left = mid
                    mid  = left + (right - left) // 2
                else:
                    right = mid
                    mid   = left + (right - left) // 2

        # ---- walk backward collecting all overlapping candidates ----
        current  = mid
        possible: List[FeaturePair] = []
        while current >= 0 and segment[current].effective_end > feat_a.effective_start:
            feat_b = segment[current]
            if feat_b is not feat_a:
                overlap = feat_b.compute_overlap(feat_a)
                if overlap > 0.0:
                    possible.append(FeaturePair(feat_a, feat_b, overlap))
            current -= 1

        if not possible:
            return None

        # Sort with REVERSED comparator (mirrors Java's ".sorted((p1,p2)->cmp.compare(p2,p1))")
        possible.sort(key=functools.cmp_to_key(lambda p1, p2: comparator(p2, p1)))

        for m in possible:
            prev = mapped_pairs.get(id(m.b))
            if prev is not None:
                if comparator(prev, m) < 0:
                    # m is "better" than prev → displace prev.a back to reconsider queue
                    del mapped_pairs[id(m.b)]
                    reconsider_queue.append(prev.a)
                    return m
                # else prev is better; try next candidate
            else:
                return m  # B is free → take it

        return None  # all candidates already mapped by better pairs
