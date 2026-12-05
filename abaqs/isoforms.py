"""Grouped, iterative isoform detection using genomic feature overlap."""

from __future__ import annotations

import logging
from typing import Dict, Mapping, Set

from abaqs.features import FeaturePair, FeatureTrack
from abaqs.sequence import GFF3Data, Gff3Type

log = logging.getLogger(__name__)


def _connect(memberships: Dict[str, Set[str]], mrna_ids: Set[str]) -> None:
    """Connect all IDs, merging every existing group that they touch."""
    target = None
    for mrna_id in sorted(mrna_ids):
        group = memberships.get(mrna_id)
        if group is None:
            continue
        if target is None:
            target = group
        elif target is not group:
            target.update(group)
            for member in group:
                memberships[member] = target
    if target is None:
        target = set()
    target.update(mrna_ids)
    for mrna_id in mrna_ids:
        memberships[mrna_id] = target


def _protein_length(mrna_id: str, record: object) -> int:
    protein = record.protein
    if protein is None:
        raise ValueError(f"Scored mRNA {mrna_id!r} has no protein record")
    if protein.sequence is None:
        raise ValueError(f"Scored mRNA {mrna_id!r} has no protein sequence")
    return len(protein.sequence)


def _longest(group: Set[str], gene_records: Mapping[str, object]) -> str:
    # Equal lengths are resolved by mRNA ID, independent of GFF3/dict ordering.
    return min(
        group,
        key=lambda mrna_id: (
            -_protein_length(mrna_id, gene_records[mrna_id]),
            mrna_id,
        ),
    )


def _current_groups(memberships: Dict[str, Set[str]]) -> Set[frozenset]:
    return {frozenset(group) for group in memberships.values()}


def detect_isoforms(
    gff3: GFF3Data,
    gene_records: Dict[str, object],
    isoforms_min_overlap: float,
    verbose: bool = False,
) -> Dict[str, Set[str]]:
    """Return each longest mRNA ID mapped to its other isoform IDs.

    Every scored mRNA of a multi-mRNA gene starts in a separate singleton
    group. Self-overlap mapping then extends and merges those groups until no
    new scored pair has overlap strictly greater than
    ``isoforms_min_overlap``. Current non-longest members are removed before
    every mapping pass. Unmerged singleton groups remain in the result.

    The longest protein is retained. Ties select the lexicographically
    smallest mRNA ID. Empty protein sequences have length zero; a missing
    protein or protein sequence raises ``ValueError`` with the mRNA ID.
    """
    memberships: Dict[str, Set[str]] = {}
    direct_count = 0
    for gene in gff3.get_records_by_predicate(
            lambda record: record.type == Gff3Type.gene):
        mrnas = gene.get_all_by_predicate(
            lambda record: record.type == Gff3Type.mRNA
        )
        if len(mrnas) <= 1:
            continue
        direct_count += 1
        for mrna in mrnas:
            if mrna.id in gene_records:
                memberships.setdefault(mrna.id, {mrna.id})

    if verbose:
        log.info("Found %d GFF3 isoform genes", direct_count)

    current_data = gff3
    overlapped_count = 0
    while True:
        removed_ids: Set[str] = set()
        for group in _current_groups(memberships):
            longest = _longest(group, gene_records)
            removed_ids.update(group - {longest})
        current_data = current_data.clone_without_mrnas(removed_ids)

        track = FeatureTrack.create_from_gff3(
            current_data, name="gff3Data", model=True
        )
        mapping = FeatureTrack.map_two_tracks_by_position_overlap(
            track, track, FeaturePair.compare_by_overlap_desc
        )
        detected = False
        pairs = sorted(
            mapping.mapped_pairs,
            key=lambda pair: (pair.a.name, pair.b.name),
        )
        for pair in pairs:
            if pair.overlap > isoforms_min_overlap:
                id_a, id_b = pair.a.name, pair.b.name
                if id_a not in gene_records or id_b not in gene_records:
                    continue
                _connect(memberships, {id_a, id_b})
                detected = True
                overlapped_count += 1
        if not detected:
            break

    if verbose:
        log.info(
            "Found %d gene pairs overlapped by > %.2f%%",
            overlapped_count,
            isoforms_min_overlap * 100.0,
        )

    result = []
    for group in _current_groups(memberships):
        longest = _longest(group, gene_records)
        result.append((longest, set(group) - {longest}))
    return dict(sorted(result, key=lambda item: item[0]))
