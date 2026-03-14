"""
Chromosome Assignment Module
==============================

Assigns contigs from the assembly graph to specific mitochondrial
chromosomes using reference alignment, depth analysis, and graph
connectivity.

Handles the complex case where some contigs are shared between
multiple chromosomes due to recombination, which is common in
plant mitogenomes like Cucumis melo.
"""

import logging
from collections import defaultdict, Counter
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple

from gfa_parser import AssemblyGraph, Segment
from depth_analysis import DepthAnalyzer
from overlap_detection import AlignmentHit, OverlapDetector

logger = logging.getLogger(__name__)


@dataclass
class ChromosomeAssignment:
    """Assignment of a contig to one or more chromosomes."""
    segment_name: str
    chromosomes: List[str]       # e.g., ['chr1', 'chr2']
    confidence: float            # 0.0 - 1.0
    assignment_method: str       # 'blast', 'graph', 'depth', 'shared'
    is_shared: bool = False      # True if shared between chromosomes
    blast_coverage: float = 0.0  # Fraction of contig covered by BLAST

    def __repr__(self):
        chroms = ','.join(self.chromosomes)
        shared = ' [SHARED]' if self.is_shared else ''
        return (
            f"Assignment({self.segment_name} -> {chroms}{shared}, "
            f"conf={self.confidence:.2f}, method={self.assignment_method})"
        )


class ChromosomeAssigner:
    """
    Assigns contigs to chromosomes using a multi-evidence approach:

    1. **BLAST alignment** to reference chromosomes
    2. **Depth-based copy number** estimation
    3. **Graph connectivity** propagation from assigned neighbors
    4. **Shared contig detection** for recombination regions

    The algorithm handles the biological reality that in plant
    mitogenomes, some sequences are identical across chromosomes
    due to active recombination mediated by repeat sequences.

    Parameters
    ----------
    graph : AssemblyGraph
        The assembly graph.
    depth_analyzer : DepthAnalyzer
        Depth analysis results.
    overlap_detector : OverlapDetector
        Alignment and overlap results.
    chromosome_names : list of str
        Names of expected chromosomes (e.g., ['chr1', 'chr2', 'chr3']).
    """

    def __init__(
        self,
        graph: AssemblyGraph,
        depth_analyzer: DepthAnalyzer,
        overlap_detector: OverlapDetector,
        chromosome_names: List[str],
    ):
        self.graph = graph
        self.depth_analyzer = depth_analyzer
        self.overlap_detector = overlap_detector
        self.chromosome_names = chromosome_names

        # Results
        self.assignments: Dict[str, ChromosomeAssignment] = {}

    def assign_all(self) -> Dict[str, ChromosomeAssignment]:
        """
        Run the full chromosome assignment pipeline.

        Returns
        -------
        dict
            segment_name -> ChromosomeAssignment
        """
        # Phase 1: BLAST-based assignment (highest confidence)
        self._assign_by_blast()

        # Phase 2: Identify shared contigs by depth + multi-chrom alignment
        self._assign_shared_contigs()

        # Phase 3: Propagate assignments through graph connectivity
        self._propagate_by_graph()

        # Phase 4: Assign remaining by depth heuristics
        self._assign_remaining()

        assigned = len(self.assignments)
        total = len(self.graph.segments)
        logger.info(
            f"Assigned {assigned}/{total} segments to chromosomes"
        )

        return self.assignments

    def _assign_by_blast(self):
        """
        Phase 1: Assign contigs based on BLAST alignment to references.

        A contig is assigned to the chromosome where it has the
        longest, highest-identity alignment.
        """
        if not self.overlap_detector.ref_alignments:
            logger.warning("No reference alignments available")
            return

        for seg_name, hits in self.overlap_detector.ref_alignments.items():
            if seg_name not in self.graph.segments:
                continue

            seg = self.graph.segments[seg_name]

            # Group hits by chromosome and get best per chromosome
            chrom_best: Dict[str, AlignmentHit] = {}
            chrom_total_len: Dict[str, int] = defaultdict(int)

            for hit in hits:
                chrom = hit.subject_id
                chrom_total_len[chrom] += hit.alignment_length

                if (chrom not in chrom_best or
                        hit.bitscore > chrom_best[chrom].bitscore):
                    chrom_best[chrom] = hit

            if not chrom_best:
                continue

            # Find best chromosome(s)
            best_chrom = max(
                chrom_total_len.keys(),
                key=lambda c: chrom_total_len[c]
            )
            best_total = chrom_total_len[best_chrom]
            blast_coverage = best_total / seg.length

            # Skip if the best alignment covers < 20% of the segment
            # and the alignment is short (< 500bp). This prevents a
            # 679kb contig from being assigned based on a 200bp hit.
            if blast_coverage < 0.20 and best_total < 500:
                logger.debug(
                    f"Skipping {seg_name}: low BLAST coverage "
                    f"({blast_coverage:.1%}, {best_total}bp)"
                )
                continue

            # Check if contig maps significantly to multiple chromosomes.
            # Require meaningful coverage of the segment to avoid pulling
            # in large contigs based on a small partial hit.
            multi_chroms = []
            for chrom, total_len in chrom_total_len.items():
                coverage = total_len / seg.length
                # Require at least 20% query coverage AND alignment >= 500bp
                # to consider a segment as belonging to this chromosome
                if coverage >= 0.20 and total_len >= 500:
                    multi_chroms.append(chrom)

            # If no chromosome has meaningful coverage, only assign if the
            # alignment covers a significant portion of EITHER the segment
            # or the best hit is a substantial absolute length (>= 1000bp).
            # This prevents pulling in 250kb+ contigs from a 500bp match.
            if not multi_chroms:
                if blast_coverage < 0.20 and best_total < 1000:
                    logger.debug(
                        f"Skipping {seg_name}: insufficient BLAST coverage "
                        f"({blast_coverage:.1%}, {best_total}bp aligned "
                        f"out of {seg.length}bp segment)"
                    )
                    continue
                # For segments where alignment is >= 1000bp but coverage is
                # low (<20%), only include if alignment covers >= 5% of the
                # segment. A 7kb hit on a 679kb contig (1%) is too weak.
                if blast_coverage < 0.05:
                    logger.debug(
                        f"Skipping {seg_name}: BLAST coverage too low "
                        f"({blast_coverage:.1%}, {best_total}bp aligned "
                        f"out of {seg.length:,}bp segment)"
                    )
                    continue
                # Low coverage but substantial alignment — assign tentatively
                multi_chroms = [best_chrom]

            logger.debug(
                f"Assigning {seg_name} ({seg.length:,} bp): "
                f"coverage={blast_coverage:.1%}, "
                f"aligned={best_total}bp -> {multi_chroms}"
            )

            if len(multi_chroms) > 1:
                # This is likely a shared contig
                self.assignments[seg_name] = ChromosomeAssignment(
                    segment_name=seg_name,
                    chromosomes=sorted(multi_chroms),
                    confidence=min(blast_coverage, 1.0),
                    assignment_method='blast',
                    is_shared=True,
                    blast_coverage=blast_coverage,
                )
            else:
                self.assignments[seg_name] = ChromosomeAssignment(
                    segment_name=seg_name,
                    chromosomes=[best_chrom],
                    confidence=min(blast_coverage, 1.0),
                    assignment_method='blast',
                    is_shared=False,
                    blast_coverage=blast_coverage,
                )

        blast_assigned = sum(
            1 for a in self.assignments.values()
            if a.assignment_method == 'blast'
        )
        logger.info(f"Phase 1 (BLAST): Assigned {blast_assigned} segments")

    def _assign_shared_contigs(self):
        """
        Phase 2: Identify shared contigs using depth and structural evidence.

        Contigs with elevated depth (copy number > 1) that sit at
        graph junctions are likely shared between chromosomes.
        Combines depth evidence with graph topology.
        """
        shared_by_depth = self.depth_analyzer.identify_shared_contigs()
        shared_count = 0

        for seg_name, candidate_chroms in shared_by_depth.items():
            if seg_name in self.assignments:
                # Already assigned by BLAST - check if depth agrees
                existing = self.assignments[seg_name]
                cn = self.depth_analyzer.depth_classes.get(seg_name, 1)

                if cn > 1 and not existing.is_shared:
                    # Depth says shared but BLAST said single-chrom
                    # Use graph neighbors to determine which chromosomes
                    neighbor_chroms = self._get_neighbor_chromosomes(seg_name)
                    if len(neighbor_chroms) > 1:
                        existing.chromosomes = sorted(neighbor_chroms)
                        existing.is_shared = True
                        existing.assignment_method = 'blast+depth'
                        shared_count += 1
                continue

            # Not yet assigned - try to assign via neighbors
            neighbor_chroms = self._get_neighbor_chromosomes(seg_name)
            cn = self.depth_analyzer.depth_classes.get(seg_name, 1)

            if neighbor_chroms and cn > 1:
                self.assignments[seg_name] = ChromosomeAssignment(
                    segment_name=seg_name,
                    chromosomes=sorted(neighbor_chroms),
                    confidence=0.6,
                    assignment_method='depth+graph',
                    is_shared=len(neighbor_chroms) > 1,
                )
                shared_count += 1

        logger.info(
            f"Phase 2 (Shared): Identified {shared_count} shared contigs"
        )

    def _propagate_by_graph(self, max_iterations: int = 10):
        """
        Phase 3: Propagate chromosome assignments through the graph.

        If a contig's neighbors are all assigned to the same chromosome,
        assign it to that chromosome too. Repeat iteratively.
        """
        assigned_count = 0

        for iteration in range(max_iterations):
            new_assignments = 0

            for seg_name in self.graph.segments:
                if seg_name in self.assignments:
                    continue

                neighbor_chroms = self._get_neighbor_chromosomes(seg_name)
                if not neighbor_chroms:
                    continue

                cn = self.depth_analyzer.depth_classes.get(seg_name, 1)

                if len(neighbor_chroms) == 1 and cn <= 1:
                    # All neighbors point to same chromosome, single copy
                    self.assignments[seg_name] = ChromosomeAssignment(
                        segment_name=seg_name,
                        chromosomes=list(neighbor_chroms),
                        confidence=0.5,
                        assignment_method='graph',
                        is_shared=False,
                    )
                    new_assignments += 1
                elif len(neighbor_chroms) >= 1 and cn > 1:
                    # Shared contig
                    self.assignments[seg_name] = ChromosomeAssignment(
                        segment_name=seg_name,
                        chromosomes=sorted(neighbor_chroms),
                        confidence=0.4,
                        assignment_method='graph',
                        is_shared=True,
                    )
                    new_assignments += 1

            assigned_count += new_assignments
            if new_assignments == 0:
                break

        logger.info(
            f"Phase 3 (Graph): Propagated {assigned_count} assignments "
            f"in {iteration + 1} iterations"
        )

    def _assign_remaining(self):
        """
        Phase 4: Assign remaining unassigned contigs using depth
        heuristics and majority vote from distant neighbors.
        """
        remaining = 0

        for seg_name in self.graph.segments:
            if seg_name in self.assignments:
                continue

            # Try BFS to find assigned neighbors
            chrom_votes = self._bfs_chromosome_votes(seg_name, max_depth=5)

            if chrom_votes:
                best_chrom = max(chrom_votes, key=chrom_votes.get)
                cn = self.depth_analyzer.depth_classes.get(seg_name, 1)

                self.assignments[seg_name] = ChromosomeAssignment(
                    segment_name=seg_name,
                    chromosomes=[best_chrom],
                    confidence=0.2,
                    assignment_method='bfs',
                    is_shared=cn > 1,
                )
                remaining += 1

        logger.info(f"Phase 4 (Remaining): Assigned {remaining} segments")

    def _get_neighbor_chromosomes(self, seg_name: str) -> Set[str]:
        """
        Get the set of chromosomes assigned to neighbors of a segment.
        """
        chroms = set()

        for orient in ['+', '-']:
            for neighbor, _ in self.graph.neighbors(seg_name, orient):
                if neighbor in self.assignments:
                    for c in self.assignments[neighbor].chromosomes:
                        chroms.add(c)

        return chroms

    def _bfs_chromosome_votes(
        self, start: str, max_depth: int = 5
    ) -> Dict[str, float]:
        """
        BFS from start segment, collecting chromosome votes from
        assigned neighbors weighted by distance.
        """
        votes: Dict[str, float] = defaultdict(float)
        visited = {start}
        queue = [(start, 0)]

        while queue:
            current, depth = queue.pop(0)
            if depth > max_depth:
                continue

            if current in self.assignments and current != start:
                weight = 1.0 / (depth + 1)
                for chrom in self.assignments[current].chromosomes:
                    votes[chrom] += weight
                continue

            for orient in ['+', '-']:
                for neighbor, _ in self.graph.neighbors(current, orient):
                    if neighbor not in visited:
                        visited.add(neighbor)
                        queue.append((neighbor, depth + 1))

        return dict(votes)

    def get_chromosome_segments(self) -> Dict[str, Set[str]]:
        """
        Get the set of segments assigned to each chromosome.

        Returns
        -------
        dict
            chromosome_name -> set of segment names
        """
        result: Dict[str, Set[str]] = defaultdict(set)

        for seg_name, assignment in self.assignments.items():
            for chrom in assignment.chromosomes:
                result[chrom].add(seg_name)

        return dict(result)

    def get_shared_segments(self) -> Set[str]:
        """Get segments shared between multiple chromosomes."""
        return {
            name for name, a in self.assignments.items()
            if a.is_shared
        }

    def summary(self) -> str:
        """Return a human-readable summary of assignments."""
        lines = ["=== Chromosome Assignment Summary ==="]

        chrom_segs = self.get_chromosome_segments()
        for chrom in sorted(chrom_segs.keys()):
            segs = chrom_segs[chrom]
            total_len = sum(
                self.graph.segments[s].length
                for s in segs if s in self.graph.segments
            )
            shared = sum(
                1 for s in segs
                if s in self.assignments and self.assignments[s].is_shared
            )
            lines.append(
                f"  {chrom}: {len(segs)} segments, "
                f"{total_len:,} bp, {shared} shared"
            )

        shared_segs = self.get_shared_segments()
        lines.append(f"\n  Total shared contigs: {len(shared_segs)}")

        unassigned = len(self.graph.segments) - len(self.assignments)
        lines.append(f"  Unassigned: {unassigned}")

        # Method breakdown
        method_counts = Counter(
            a.assignment_method for a in self.assignments.values()
        )
        lines.append("\n  Assignment methods:")
        for method, count in sorted(method_counts.items()):
            lines.append(f"    {method}: {count}")

        return '\n'.join(lines)
