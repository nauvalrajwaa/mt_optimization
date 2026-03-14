"""
GFA Parser Module
=================

Parses GFA (Graphical Fragment Assembly) format files and builds
an internal graph representation suitable for mitochondrial genome
resolution.

GFA format spec:
  S <name> <sequence> LN:i:<len> RC:i:<read_count>
  L <from> <from_orient> <to> <to_orient> <overlap>
"""

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Tuple, Optional, Set

logger = logging.getLogger(__name__)


@dataclass
class Segment:
    """Represents a contig/segment from the GFA file."""
    name: str
    sequence: str
    length: int
    read_count: float
    depth: float  # read_count / length (coverage)

    def __hash__(self):
        return hash(self.name)

    def __eq__(self, other):
        if isinstance(other, Segment):
            return self.name == other.name
        return False

    def __repr__(self):
        return (f"Segment(name={self.name}, len={self.length}, "
                f"depth={self.depth:.1f})")


@dataclass
class Link:
    """Represents a link/edge between two segments in the GFA."""
    from_segment: str
    from_orient: str   # '+' or '-'
    to_segment: str
    to_orient: str     # '+' or '-'
    overlap: str       # e.g., '0M'

    def __repr__(self):
        return (f"Link({self.from_segment}{self.from_orient} -> "
                f"{self.to_segment}{self.to_orient})")

    def reversed(self) -> "Link":
        """Return the reverse complement of this link."""
        flip = {'+': '-', '-': '+'}
        return Link(
            from_segment=self.to_segment,
            from_orient=flip[self.to_orient],
            to_segment=self.from_segment,
            to_orient=flip[self.from_orient],
            overlap=self.overlap,
        )


@dataclass
class AssemblyGraph:
    """
    In-memory representation of a GFA assembly graph.

    The graph is stored as a bidirected graph where each segment has
    two endpoints ('+' end and '-' end), and links connect specific
    endpoints.
    """
    segments: Dict[str, Segment] = field(default_factory=dict)
    links: List[Link] = field(default_factory=list)

    # Adjacency: (segment_name, orient) -> list of (neighbor_name, neighbor_orient)
    adjacency: Dict[Tuple[str, str], List[Tuple[str, str]]] = field(
        default_factory=dict
    )

    @property
    def segment_names(self) -> Set[str]:
        return set(self.segments.keys())

    @property
    def total_length(self) -> int:
        return sum(s.length for s in self.segments.values())

    def degree(self, segment_name: str) -> int:
        """Total degree of a segment (connections from both ends)."""
        plus_deg = len(self.adjacency.get((segment_name, '+'), []))
        minus_deg = len(self.adjacency.get((segment_name, '-'), []))
        return plus_deg + minus_deg

    def neighbors(self, segment_name: str, orient: str) -> List[Tuple[str, str]]:
        """Get neighbors from a specific end of a segment."""
        return self.adjacency.get((segment_name, orient), [])

    def get_sequence(self, segment_name: str, orient: str = '+') -> str:
        """Get sequence in the given orientation."""
        seq = self.segments[segment_name].sequence
        if orient == '+':
            return seq
        else:
            return reverse_complement(seq)

    def subgraph(self, segment_names: Set[str]) -> "AssemblyGraph":
        """Extract subgraph containing only the specified segments."""
        sub = AssemblyGraph()
        for name in segment_names:
            if name in self.segments:
                sub.segments[name] = self.segments[name]

        for link in self.links:
            if (link.from_segment in segment_names and
                    link.to_segment in segment_names):
                sub.links.append(link)

        sub._build_adjacency()
        return sub

    def _build_adjacency(self):
        """Build adjacency lists from links."""
        self.adjacency.clear()
        for link in self.links:
            key_from = (link.from_segment, link.from_orient)
            key_to = (link.to_segment, link.to_orient)

            if key_from not in self.adjacency:
                self.adjacency[key_from] = []
            self.adjacency[key_from].append(
                (link.to_segment, link.to_orient)
            )

            # Add reverse link
            flip = {'+': '-', '-': '+'}
            rev_key = (link.to_segment, flip[link.to_orient])
            rev_val = (link.from_segment, flip[link.from_orient])

            if rev_key not in self.adjacency:
                self.adjacency[rev_key] = []
            self.adjacency[rev_key].append(rev_val)

    def remove_segment(self, name: str):
        """Remove a segment and all its links."""
        self.segments.pop(name, None)
        self.links = [
            l for l in self.links
            if l.from_segment != name and l.to_segment != name
        ]
        self._build_adjacency()

    def remove_segments(self, names: Set[str]):
        """Remove multiple segments and rebuild adjacency."""
        for name in names:
            self.segments.pop(name, None)
        self.links = [
            l for l in self.links
            if l.from_segment not in names and l.to_segment not in names
        ]
        self._build_adjacency()


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    complement = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
    return seq.translate(complement)[::-1]


def parse_gfa(filepath: str) -> AssemblyGraph:
    """
    Parse a GFA file into an AssemblyGraph.

    Parameters
    ----------
    filepath : str
        Path to the GFA file.

    Returns
    -------
    AssemblyGraph
        Parsed graph with segments, links, and adjacency.
    """
    graph = AssemblyGraph()

    with open(filepath, 'r') as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line:
                continue

            parts = line.split('\t')
            record_type = parts[0]

            if record_type == 'S':
                seg = _parse_segment_line(parts, line_num)
                if seg:
                    graph.segments[seg.name] = seg

            elif record_type == 'L':
                link = _parse_link_line(parts, line_num)
                if link:
                    graph.links.append(link)

    graph._build_adjacency()

    logger.info(
        f"Parsed GFA: {len(graph.segments)} segments, "
        f"{len(graph.links)} links, "
        f"total length {graph.total_length:,} bp"
    )

    return graph


def _parse_segment_line(parts: List[str], line_num: int) -> Optional[Segment]:
    """Parse a GFA S (segment) line."""
    if len(parts) < 3:
        logger.warning(f"Line {line_num}: Malformed S line, skipping")
        return None

    name = parts[1]
    sequence = parts[2]

    # Parse optional tags
    length = len(sequence)
    read_count = 0.0
    explicit_depth = None

    for tag in parts[3:]:
        if tag.startswith('LN:i:'):
            length = int(tag[5:])
        elif tag.startswith('RC:i:'):
            try:
                read_count = float(tag[5:])
            except ValueError:
                read_count = 0.0
        elif tag.startswith('dp:i:') or tag.startswith('dp:f:'):
            try:
                explicit_depth = float(tag[5:])
            except ValueError:
                pass
        elif tag.startswith('DP:i:') or tag.startswith('DP:f:'):
            try:
                explicit_depth = float(tag[5:])
            except ValueError:
                pass

    # Prefer explicit depth tag; fall back to read_count / length
    if explicit_depth is not None:
        depth = explicit_depth
    else:
        depth = read_count / length if length > 0 else 0.0

    return Segment(
        name=name,
        sequence=sequence,
        length=length,
        read_count=read_count,
        depth=depth,
    )


def _parse_link_line(parts: List[str], line_num: int) -> Optional[Link]:
    """Parse a GFA L (link) line."""
    if len(parts) < 6:
        logger.warning(f"Line {line_num}: Malformed L line, skipping")
        return None

    return Link(
        from_segment=parts[1],
        from_orient=parts[2],
        to_segment=parts[3],
        to_orient=parts[4],
        overlap=parts[5],
    )


def write_gfa(graph: AssemblyGraph, filepath: str,
              segment_subset: Optional[Set[str]] = None):
    """
    Write an AssemblyGraph (or subset) to GFA format.

    Parameters
    ----------
    graph : AssemblyGraph
        The graph to write.
    filepath : str
        Output file path.
    segment_subset : set, optional
        If provided, only write these segments and their links.
    """
    names = segment_subset or graph.segment_names

    with open(filepath, 'w') as f:
        # Write segments
        for name in sorted(names, key=lambda x: int(x) if x.isdigit() else x):
            seg = graph.segments.get(name)
            if seg is None:
                continue
            f.write(
                f"S\t{seg.name}\t{seg.sequence}\t"
                f"LN:i:{seg.length}\tRC:i:{seg.read_count}\n"
            )

        # Write links
        for link in graph.links:
            if link.from_segment in names and link.to_segment in names:
                f.write(
                    f"L\t{link.from_segment}\t{link.from_orient}\t"
                    f"{link.to_segment}\t{link.to_orient}\t{link.overlap}\n"
                )

    logger.info(f"Wrote GFA to {filepath}")
