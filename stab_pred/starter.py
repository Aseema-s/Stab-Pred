"""Compatibility entry point for the original Track 1 module."""

from .cli import main, rank
from .graphs import BONDS, VALENCE, Edge, bond_graphs, structure
from .ising import ising_score

__all__ = ["BONDS", "VALENCE", "Edge", "bond_graphs", "structure", "ising_score", "rank", "main"]


if __name__ == "__main__":
    main()
