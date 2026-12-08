"""Identifier resolution for the screening workflow."""

from .idmap import resolve_gene


def resolve_targets(identifiers):
    """Resolve protein identifiers in input order, including unresolved results."""
    return [resolve_gene(identifier) for identifier in identifiers]
