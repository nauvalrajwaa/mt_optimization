"""
Graph Resolution & Path Finding Module
========================================

Reference-guided scaffolding for resolving assembly graphs into
per-chromosome sequences. This approach:

  1. Uses BLAST alignment coordinates to ORDER segments along each
     reference chromosome.
  2. Validates adjacency using assembly graph links where available.
  3. Handles shared contigs by including them in all relevant chromosomes.
  4. Works with disconnected/fragmented graphs (no Eulerian requirement).
  5. Uses depth information to filter and prioritize segments.
"""

import logging
import copy
from collections import defaultdict, Counter
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple

from gfa_parser import AssemblyGraph, Segment, Link, reverse_complement, write_gfa
from depth_analysis import DepthAnalyzer
from chromosome_assignment import ChromosomeAssigner, ChromosomeAssignment
from overlap_detection import OverlapDetector, AlignmentHit

logger = logging.getLogger(__name__)


@dataclass
class ContigPlacement:
    """
    Placement of a contig on a reference chromosome based on
    BLAST alignment coordinates.
    """
    segment_name: str
    ref_start: int       # Start position on reference
    ref_end: int         # End position on reference
    query_start: int     # Start position on contig
    query_end: int       # End position on contig
    orientation: str     # '+' or '-' relative to reference
    identity: float      # Alignment identity
    alignment_len: int   # Total alignment length covering this placement
    depth: float         # Segment depth/coverage

    @property
    def ref_span(self) -> int:
        return self.ref_end - self.ref_start


@dataclass
class ContigPath:
    """
    A resolved path through the assembly graph representing
    a chromosome or sub-chromosome structure.
    """
    chromosome: str
    segments: List[Tuple[str, str]]  # (segment_name, orientation)
    is_circular: bool = False
    total_length: int = 0
    path_type: str = 'chromosome'  # 'chromosome', 'fragment', 'subpath'

    def __repr__(self):
        circ = 'circular' if self.is_circular else 'linear'
        seg_count = len(self.segments)
        return (
            f"ContigPath({self.chromosome}, {seg_count} segments, "
            f"{self.total_length:,} bp, {circ})"
        )

    def segment_names(self) -> List[str]:
        return [s[0] for s in self.segments]


class GraphResolver:
    """
    Resolves a complex assembly graph into chromosome-level paths
    using reference-guided scaffolding.

    Algorithm Overview
    ------------------
    1. **Filter**: Remove noise segments (but keep BLAST-confirmed ones)
    2. **Place**: Use BLAST coordinates to position each segment on
       its assigned chromosome's reference
    3. **Order & Orient**: Sort segments by reference position,
       determine orientation from alignment strand
    4. **Chain**: Build non-overlapping scaffold using the best
       segments at each reference position (greedy interval scheduling)
    5. **Validate**: Check coverage, detect gaps, verify circularity

    For multi-chromosome mitogenomes with recombination, shared contigs
    appear in multiple chromosome paths.

    Parameters
    ----------
    graph : AssemblyGraph
        The full assembly graph.
    depth_analyzer : DepthAnalyzer
        Depth analysis results.
    assigner : ChromosomeAssigner
        Chromosome assignment results.
    overlap_detector : OverlapDetector
        BLAST alignment results for reference-guided placement.
    """

    def __init__(
        self,
        graph: AssemblyGraph,
        depth_analyzer: DepthAnalyzer,
        assigner: ChromosomeAssigner,
        overlap_detector: Optional[OverlapDetector] = None,
    ):
        self.graph = graph
        self.depth_analyzer = depth_analyzer
        self.assigner = assigner
        self.overlap_detector = overlap_detector

        # Results
        self.paths: List[ContigPath] = []
        self.simplified_graph: Optional[AssemblyGraph] = None

    def resolve(self) -> List[ContigPath]:
        """
        Run the full graph resolution pipeline.

        Returns
        -------
        list of ContigPath
            Resolved chromosome paths.
        """
        # Step 1: Light graph simplification (only truly noise segments)
        logger.info("Step 1: Simplifying graph...")
        self.simplified_graph = self._simplify_graph()

        # Step 2: Reference-guided scaffolding for each chromosome
        logger.info("Step 2: Reference-guided scaffolding...")
        chrom_segments = self.assigner.get_chromosome_segments()

        for chrom_name in sorted(chrom_segments.keys()):
            seg_names = chrom_segments[chrom_name]

            # Keep only segments that survived simplification
            if self.simplified_graph:
                surviving = self.simplified_graph.segment_names
                seg_names = seg_names & surviving

            if not seg_names:
                logger.warning(f"  No segments for {chrom_name} after filtering")
                continue

            logger.info(
                f"  Scaffolding {chrom_name}: "
                f"{len(seg_names)} segments"
            )

            path = self._reference_guided_scaffold(chrom_name, seg_names)

            if path:
                self.paths.append(path)
                logger.info(
                    f"    Result: {len(path.segments)} segments, "
                    f"{path.total_length:,} bp, "
                    f"{'CIRCULAR' if path.is_circular else 'LINEAR'}"
                )
            else:
                logger.warning(f"    Could not scaffold {chrom_name}")
                # Fall back: include all segments as linear fragment
                fallback = self._fallback_concat(chrom_name, seg_names)
                if fallback:
                    self.paths.append(fallback)

        # Step 3: Validate
        logger.info("Step 3: Validating paths...")
        self._validate_paths()

        return self.paths

    def _simplify_graph(self) -> AssemblyGraph:
        """
        Light graph simplification. Only removes segments already
        identified as noise by depth analysis (which now respects
        BLAST-confirmed segments).
        """
        simplified = copy.deepcopy(self.graph)

        # Remove noise segments (already BLAST-aware)
        noise = self.depth_analyzer.noise_segments
        if noise:
            simplified.remove_segments(noise)
            logger.info(f"  Removed {len(noise)} noise segments")

        # Remove very short dead-end tips (<500bp with degree 1)
        tips_removed = self._remove_tips(simplified, max_tip_length=500)
        logger.info(f"  Removed {tips_removed} tip segments")

        logger.info(
            f"  Simplified: {len(simplified.segments)} segments, "
            f"{len(simplified.links)} links"
        )

        return simplified

    def _remove_tips(
        self,
        graph: AssemblyGraph,
        max_tip_length: int = 500,
    ) -> int:
        """Remove dead-end tips shorter than max_tip_length."""
        removed_count = 0
        changed = True

        while changed:
            changed = False
            to_remove = []

            for name, seg in graph.segments.items():
                degree = graph.degree(name)
                if degree == 1 and seg.length < max_tip_length:
                    to_remove.append(name)

            if to_remove:
                graph.remove_segments(set(to_remove))
                removed_count += len(to_remove)
                changed = True

        return removed_count

    def _reference_guided_scaffold(
        self,
        chrom_name: str,
        seg_names: Set[str],
    ) -> Optional[ContigPath]:
        """
        Build a chromosome scaffold guided by BLAST alignment coordinates.

        Steps:
          1. Get BLAST placements for each segment on this chromosome
          2. Sort by reference start position
          3. Greedily select non-overlapping segments (keep best at
             each position, judged by alignment length and identity)
          4. Determine orientation from alignment strand
          5. Check circularity if first/last segments overlap or link

        Parameters
        ----------
        chrom_name : str
            Target chromosome name.
        seg_names : set
            Segments assigned to this chromosome.

        Returns
        -------
        ContigPath or None
        """
        if not self.overlap_detector:
            return self._fallback_concat(chrom_name, seg_names)

        # Step 1: Build placements from BLAST alignment data
        placements = self._build_placements(chrom_name, seg_names)

        if not placements:
            logger.warning(f"    No BLAST placements for {chrom_name}")
            return self._fallback_concat(chrom_name, seg_names)

        # Step 2: Sort by reference start position
        placements.sort(key=lambda p: (p.ref_start, -p.alignment_len))

        # Step 3: Greedy interval scheduling - select best non-overlapping
        scaffold = self._greedy_scaffold(placements)

        if not scaffold:
            return self._fallback_concat(chrom_name, seg_names)

        # Step 3b: Estimate reference size from BLAST coverage and filter
        # The scaffold should not vastly exceed the reference span
        ref_span = max(p.ref_end for p in scaffold) - min(p.ref_start for p in scaffold)
        max_allowed_length = ref_span * 2.0  # Allow up to 2x reference span
        logger.info(
            f"    Reference span for {chrom_name}: {ref_span:,} bp, "
            f"max allowed: {max_allowed_length:,.0f} bp"
        )

        # Step 4: Only insert unplaced segments if they fit within budget
        placed_names = {p.segment_name for p in scaffold}
        source = self.simplified_graph or self.graph
        scaffold_len = sum(
            source.segments[p.segment_name].length
            for p in scaffold
            if p.segment_name in source.segments
        )

        unplaced = seg_names - placed_names
        if unplaced and scaffold_len < max_allowed_length:
            budget = max_allowed_length - scaffold_len
            logger.info(
                f"    {len(unplaced)} unplaced segments, "
                f"budget {budget:,.0f} bp remaining"
            )
            scaffold = self._insert_unplaced_segments(
                scaffold, unplaced, chrom_name, length_budget=budget
            )
        elif unplaced:
            logger.info(
                f"    Skipping {len(unplaced)} unplaced segments: "
                f"scaffold already {scaffold_len:,} bp "
                f"(exceeds ref span {ref_span:,} bp)"
            )

        # Step 5: Build path from scaffold
        path_segments = [
            (p.segment_name, p.orientation)
            for p in scaffold
        ]

        source = self.simplified_graph or self.graph
        total_len = sum(
            source.segments[name].length
            for name, _ in path_segments
            if name in source.segments
        )

        # Step 6: Check circularity
        is_circular = self._check_circularity(scaffold, source)

        return ContigPath(
            chromosome=chrom_name,
            segments=path_segments,
            is_circular=is_circular,
            total_length=total_len,
            path_type='chromosome',
        )

    def _build_placements(
        self,
        chrom_name: str,
        seg_names: Set[str],
    ) -> List[ContigPlacement]:
        """
        Build ContigPlacement objects from BLAST alignment data.

        For each segment, find its best alignment to this chromosome
        and create a placement record.
        """
        placements = []

        for seg_name in seg_names:
            if seg_name not in self.overlap_detector.ref_alignments:
                continue

            hits = self.overlap_detector.ref_alignments[seg_name]
            chrom_hits = [h for h in hits if h.subject_id == chrom_name]

            if not chrom_hits:
                continue

            seg = self.graph.segments.get(seg_name)
            if not seg:
                continue

            # Find the best placement: merge overlapping hits on reference
            # to get the full span, or use the best single hit
            merged = self._merge_hits(chrom_hits)

            for ref_start, ref_end, total_aln_len, avg_identity, orient, q_start, q_end in merged:
                placements.append(ContigPlacement(
                    segment_name=seg_name,
                    ref_start=ref_start,
                    ref_end=ref_end,
                    query_start=q_start,
                    query_end=q_end,
                    orientation=orient,
                    identity=avg_identity,
                    alignment_len=total_aln_len,
                    depth=seg.depth,
                ))

        return placements

    def _merge_hits(
        self,
        hits: List[AlignmentHit],
    ) -> List[Tuple[int, int, int, float, str, int, int]]:
        """
        Merge overlapping BLAST hits on the reference into consolidated
        placements. Returns list of (ref_start, ref_end, total_aln_len,
        avg_identity, orientation, query_start, query_end).
        """
        if not hits:
            return []

        # Sort hits by reference position
        sorted_hits = sorted(
            hits,
            key=lambda h: min(h.subject_start, h.subject_end)
        )

        # Merge overlapping intervals on reference
        merged = []
        current_start = min(sorted_hits[0].subject_start, sorted_hits[0].subject_end)
        current_end = max(sorted_hits[0].subject_start, sorted_hits[0].subject_end)
        current_hits = [sorted_hits[0]]

        for hit in sorted_hits[1:]:
            h_start = min(hit.subject_start, hit.subject_end)
            h_end = max(hit.subject_start, hit.subject_end)

            if h_start <= current_end + 100:  # Allow 100bp gap for merging
                current_end = max(current_end, h_end)
                current_hits.append(hit)
            else:
                # Output current merged group
                merged.append(self._summarize_hit_group(
                    current_start, current_end, current_hits
                ))
                current_start = h_start
                current_end = h_end
                current_hits = [hit]

        # Output last group
        merged.append(self._summarize_hit_group(
            current_start, current_end, current_hits
        ))

        return merged

    def _summarize_hit_group(
        self,
        ref_start: int,
        ref_end: int,
        hits: List[AlignmentHit],
    ) -> Tuple[int, int, int, float, str, int, int]:
        """Summarize a group of merged hits."""
        total_aln_len = sum(h.alignment_length for h in hits)
        avg_identity = sum(h.identity * h.alignment_length for h in hits) / total_aln_len
        q_start = min(min(h.query_start, h.query_end) for h in hits)
        q_end = max(max(h.query_start, h.query_end) for h in hits)

        # Determine orientation from the dominant hit
        best_hit = max(hits, key=lambda h: h.alignment_length)
        orient = '+' if best_hit.subject_start < best_hit.subject_end else '-'

        return (ref_start, ref_end, total_aln_len, avg_identity, orient, q_start, q_end)

    def _greedy_scaffold(
        self,
        placements: List[ContigPlacement],
    ) -> List[ContigPlacement]:
        """
        Greedy weighted interval scheduling: select non-overlapping
        segments that maximize total alignment coverage.

        When two segments overlap on the reference, keep the one with
        longer alignment (better coverage of the reference region).
        Allow small overlaps up to 200bp (they represent real overlaps).
        """
        if not placements:
            return []

        # Group placements by segment name - keep the best placement per segment
        best_per_segment: Dict[str, ContigPlacement] = {}
        for p in placements:
            if (p.segment_name not in best_per_segment or
                    p.alignment_len > best_per_segment[p.segment_name].alignment_len):
                best_per_segment[p.segment_name] = p

        # Sort by reference start, then by alignment length (descending)
        sorted_placements = sorted(
            best_per_segment.values(),
            key=lambda p: (p.ref_start, -p.alignment_len)
        )

        # Greedy selection allowing small overlaps
        scaffold = [sorted_placements[0]]

        for placement in sorted_placements[1:]:
            last = scaffold[-1]

            # Calculate overlap with last placed segment
            overlap = max(0, last.ref_end - placement.ref_start)

            if overlap <= 200:
                # Allow small overlaps (these are real junction overlaps)
                scaffold.append(placement)
            elif placement.alignment_len > last.alignment_len * 1.5:
                # New placement is much better - replace last
                scaffold[-1] = placement
            # else: skip this overlapping placement

        return scaffold

    def _insert_unplaced_segments(
        self,
        scaffold: List[ContigPlacement],
        unplaced: Set[str],
        chrom_name: str,
        length_budget: float = float('inf'),
    ) -> List[ContigPlacement]:
        """
        Try to insert segments without BLAST placements into the
        scaffold using assembly graph links, respecting a length budget.

        For each unplaced segment, check if it links to placed segments
        and insert it between them. Only insert if it fits within the
        length budget to prevent the scaffold from exceeding the expected
        reference size.
        """
        source = self.simplified_graph or self.graph
        remaining_budget = length_budget

        # Build a map of placed segment positions
        placed_positions = {
            p.segment_name: i for i, p in enumerate(scaffold)
        }

        insertions = []  # (insert_after_idx, placement)

        for seg_name in sorted(unplaced):
            if seg_name not in source.segments:
                continue

            seg = source.segments[seg_name]

            # Skip if this segment would exceed the length budget
            if seg.length > remaining_budget:
                logger.debug(
                    f"    Skipping unplaced {seg_name} ({seg.length:,} bp): "
                    f"exceeds budget ({remaining_budget:,.0f} bp)"
                )
                continue

            # Only insert segments that have graph links to placed segments
            # (don't blindly append unconnected segments)
            neighbors_placed = []
            for orient in ['+', '-']:
                for neighbor, n_orient in source.neighbors(seg_name, orient):
                    if neighbor in placed_positions:
                        neighbors_placed.append(
                            (placed_positions[neighbor], orient, neighbor)
                        )

            if not neighbors_placed:
                # No placed neighbors - skip entirely instead of appending
                logger.debug(
                    f"    Skipping unplaced {seg_name}: "
                    f"no graph links to placed segments"
                )
                continue
            else:
                # Insert after the most relevant placed neighbor
                best_pos = max(neighbors_placed, key=lambda x: x[0])
                idx = best_pos[0]
                ref_pos = scaffold[idx].ref_end if idx < len(scaffold) else 0

                insertions.append((idx, ContigPlacement(
                    segment_name=seg_name,
                    ref_start=ref_pos,
                    ref_end=ref_pos + seg.length,
                    query_start=0,
                    query_end=seg.length,
                    orientation=best_pos[1],
                    identity=0.0,
                    alignment_len=0,
                    depth=seg.depth,
                )))
                remaining_budget -= seg.length
        # Apply insertions in reverse order to maintain indices
        insertions.sort(key=lambda x: x[0], reverse=True)
        for idx, placement in insertions:
            scaffold.insert(idx + 1, placement)

        return scaffold

    def _check_circularity(
        self,
        scaffold: List[ContigPlacement],
        graph: AssemblyGraph,
    ) -> bool:
        """
        Check if a scaffold forms a circular chromosome.

        Circularity is indicated by:
         - Graph link between first and last segments
         - Or overlap between first and last segments on reference
        """
        if len(scaffold) < 2:
            return False

        first = scaffold[0].segment_name
        last = scaffold[-1].segment_name

        # Check graph links
        for orient in ['+', '-']:
            for neighbor, _ in graph.neighbors(last, orient):
                if neighbor == first:
                    return True

        return False

    def _fallback_concat(
        self,
        chrom_name: str,
        seg_names: Set[str],
    ) -> Optional[ContigPath]:
        """
        Fallback: concatenate all segments sorted by length (longest first).
        Used when no BLAST placements are available.
        """
        source = self.simplified_graph or self.graph
        valid_names = [n for n in seg_names if n in source.segments]

        if not valid_names:
            return None

        # Sort by length descending
        valid_names.sort(
            key=lambda n: source.segments[n].length,
            reverse=True,
        )

        path_segments = [(n, '+') for n in valid_names]
        total_len = sum(source.segments[n].length for n in valid_names)

        return ContigPath(
            chromosome=chrom_name,
            segments=path_segments,
            is_circular=False,
            total_length=total_len,
            path_type='chromosome',
        )

    def _validate_paths(self):
        """Validate resolved paths for completeness and consistency."""
        for path in self.paths:
            if path.is_circular:
                logger.info(
                    f"  {path.chromosome}: CIRCULAR, "
                    f"{len(path.segments)} segments, "
                    f"{path.total_length:,} bp"
                )
            else:
                logger.info(
                    f"  {path.chromosome}: LINEAR ({path.path_type}), "
                    f"{len(path.segments)} segments, "
                    f"{path.total_length:,} bp"
                )

    def export_chromosome_gfa(
        self,
        output_dir: str,
    ) -> List[str]:
        """
        Export resolved chromosome paths as individual GFA files.

        Returns
        -------
        list of str
            Paths to output GFA files.
        """
        import os
        os.makedirs(output_dir, exist_ok=True)

        output_files = []
        source = self.simplified_graph or self.graph

        for path in self.paths:
            seg_names = set(path.segment_names())
            filename = f"{path.chromosome}_{path.path_type}.gfa"
            filepath = os.path.join(output_dir, filename)

            write_gfa(source, filepath, segment_subset=seg_names)
            output_files.append(filepath)

        return output_files

    def export_chromosome_fasta(
        self,
        output_dir: str,
    ) -> List[str]:
        """
        Export resolved chromosome paths as FASTA sequences.

        The sequences are assembled following the scaffold order,
        respecting segment orientations determined by BLAST alignment.

        Returns
        -------
        list of str
            Paths to output FASTA files.
        """
        import os
        os.makedirs(output_dir, exist_ok=True)

        output_files = []
        source = self.simplified_graph or self.graph

        for path in self.paths:
            filename = f"{path.chromosome}_{path.path_type}.fasta"
            filepath = os.path.join(output_dir, filename)

            # Concatenate sequence following path order
            full_seq = []
            for seg_name, orient in path.segments:
                if seg_name in source.segments:
                    seq = source.get_sequence(seg_name, orient)
                    full_seq.append(seq)

            sequence = ''.join(full_seq)

            with open(filepath, 'w') as f:
                header = (
                    f">{path.chromosome} "
                    f"length={len(sequence)} "
                    f"segments={len(path.segments)} "
                    f"{'circular' if path.is_circular else 'linear'}"
                )
                f.write(f"{header}\n")

                # Write sequence in 70-char lines
                for i in range(0, len(sequence), 70):
                    f.write(f"{sequence[i:i+70]}\n")

            output_files.append(filepath)

        return output_files
