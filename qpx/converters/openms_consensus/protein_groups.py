"""Order-independent lookup of protein groups already inferred by OpenMS."""

from __future__ import annotations

from dataclasses import dataclass, field

from qpx.converters.utils import canonical_accession, safe_float


def canonical_members(group) -> tuple[str, ...]:
    """A group's members by the accession the views write, so they match the evidence proteins; pyOpenMS gives bytes."""
    return tuple(dict.fromkeys(canonical_accession(acc.decode() if isinstance(acc, bytes) else acc) for acc in group))


def is_decoy_accession(acc: str) -> bool:
    """Whether a protein accession carries a decoy prefix, for proteins without OpenMS's ``target_decoy`` meta."""
    return str(acc).upper().startswith(("DECOY", "REV_", "RANDOM_"))


def identification_identifier(identification) -> str:
    """Read the source key from a streamed record or a pyOpenMS identification."""
    identifier = getattr(identification, "identifier", None)
    return identification.getIdentifier() if identifier is None else identifier


@dataclass
class ProteinGroupIndex:
    """Keep full memberships and every accession's possible groups.

    ``groups_of`` holds, for the specificity of a peptide, the memberships of the groups of every input converted
    together, as :func:`~qpx.converters.utils.protein_groups_of` gives them; by default ``by_accession``, those of these groups.
    """

    by_membership: dict[frozenset[str], tuple[str, ...]] = field(default_factory=dict)
    by_accession: dict[str, set[frozenset[str]]] = field(default_factory=dict)
    by_identification: dict[str, ProteinGroupIndex] = field(default_factory=dict)
    groups_of: dict[str, set[frozenset[str]]] = field(default_factory=dict)

    @classmethod
    def from_groups(cls, groups) -> ProteinGroupIndex:
        """Index memberships while preserving each producer-supplied leader."""
        index = cls()
        for group in groups:
            key = frozenset(group)
            if not key:
                continue
            index.by_membership.setdefault(key, tuple(group))
            for accession in key:
                index.by_accession.setdefault(accession, set()).add(key)
        index.groups_of = index.by_accession
        return index

    @classmethod
    def from_legacy(cls, group_map: dict, group_meta) -> tuple[ProteinGroupIndex, dict]:
        """Index a legacy accession -> membership dict and its group -> (q-value, genes) metadata, which may spell
        proteins as the consensusXML or pyOpenMS does.

        Metadata is keyed by the group the index resolves; entries that are one group by their proteins keep the best
        q-value and the genes the last of them names, as the pg view merges the hits of one protein.
        """
        index = cls.from_groups(canonical_members(group) for group in group_map.values())
        merged: dict[tuple[str, ...], tuple] = {}
        for group, (qvalue, genes) in (group_meta or {}).items():
            members = canonical_members(group)
            key = index.by_membership.get(frozenset(members), members)
            best, named = merged.get(key, (None, None))
            merged[key] = (min((q for q in (best, safe_float(qvalue)) if q is not None), default=None), genes or named)
        return index, merged

    def resolve(self, accessions, identifier=None) -> tuple[str, ...] | None:
        """Match the complete group first, else require one linked group.

        Evidence may include proteins excluded by upstream inference, so do not
        require the inferred group to contain every possible sequence match.

        A known identification's groups take precedence over the merged index: a
        run that inferred groups but excluded these proteins stays authoritative.
        A run with no protein inference of its own — an identifier the index does
        not know, or one with no groups — falls back to the merged index, rather
        than nulling the protein attribution of every feature from that run.
        """
        index = self
        if identifier and self.by_identification:
            run_index = self.by_identification.get(identifier)
            if run_index is not None and run_index.by_membership:
                index = run_index
        if not accessions:
            return None
        key = frozenset(accessions)
        if key in index.by_membership:
            return self.by_membership[key]
        candidates = set().union(*(index.by_accession.get(acc, ()) for acc in key))
        if len(candidates) == 1:
            return self.by_membership[next(iter(candidates))]
        return None
