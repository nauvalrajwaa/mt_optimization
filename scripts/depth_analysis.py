"""
Depth & Coverage Analysis Module
=================================

Analyzes read depth/coverage across assembly graph segments to:
  1. Establish baseline (median) depth for single-copy mitochondrial contigs
  2. Estimate copy number of each contig
  3. Identify repeat contigs (present in multiple chromosomes)
  4. Filter noise / contamination based on depth outliers
"""

import logging
import statistics
from collections import Counter
from typing import Dict, List, Optional, Set, Tuple

from .gfa_parser import AssemblyGraph, Segment

logger = logging.getLogger(__name__)


class DepthAnalyzer:
    """
    Analyzes contig depths to classify segments by copy number
    and identify shared (multi-chromosome) contigs.

    The key insight for plant mitogenomes:
     - Single-copy contigs appear once → baseline depth ~1x
     - Contigs shared between 2 chromosomes → ~2x depth
     - Repeat contigs within a chromosome → Nx depth
     - Recombination junction contigs → variable depth

    Parameters
    ----------
    graph : AssemblyGraph
        The assembly graph to analyze.
    ref_chromosome_count : int
        Expected number of chromosomes (default 3 for Cucumis melo).
    depth_tolerance : float
        Tolerance factor for depth classification (default 0.4 = ±40%).
    """

    def __init__(
        self,
        graph: AssemblyGraph,
        ref_chromosome_count: int = 3,
        depth_tolerance: float = 0.4,
    ):
        self.graph = graph
        self.ref_chromosome_count = ref_chromosome_count
        self.depth_tolerance = depth_tolerance

        # Results
        self.median_depth: float = 0.0
        self.depth_classes: Dict[str, int] = {}  # segment -> copy number
        self.noise_segments: Set[str] = set()

    def compute_median_depth(
        self, candidate_names: Optional[Set[str]] = None
    ) -> float:
        """
        Compute the median depth across candidate (mitochondrial) segments.

        If candidate_names is None, uses all segments. Prefers using
        segments identified by BLAST against reference genes.

        Parameters
        ----------
        candidate_names : set, optional
            Names of segments confirmed as mitochondrial.

        Returns
        -------
        float
            Median depth value.
        """
        if candidate_names:
            depths = [
                self.graph.segments[n].depth
                for n in candidate_names
                if n in self.graph.segments and self.graph.segments[n].depth > 0
            ]
        else:
            depths = [
                s.depth for s in self.graph.segments.values()
                if s.depth > 0
            ]

        if not depths:
            logger.warning("No valid depths found; defaulting median to 1.0")
            self.median_depth = 1.0
            return 1.0

        self.median_depth = statistics.median(depths)
        logger.info(f"Median depth: {self.median_depth:.1f}")
        return self.median_depth

    def classify_copy_numbers(self) -> Dict[str, int]:
        """
        Classify each segment's estimated copy number based on its
        depth relative to the median.

        Copy number = round(depth / median_depth)

        Returns
        -------
        dict
            Mapping of segment name -> estimated copy number.
        """
        if self.median_depth <= 0:
            raise ValueError("Must compute median depth first")

        for name, seg in self.graph.segments.items():
            if seg.depth <= 0:
                self.depth_classes[name] = 0
                continue

            ratio = seg.depth / self.median_depth
            copy_num = max(1, round(ratio))

            # Validate: check if ratio is close enough to an integer
            nearest_int = round(ratio)
            if abs(ratio - nearest_int) > self.depth_tolerance:
                # Ambiguous copy number
                logger.debug(
                    f"Segment {name}: depth ratio {ratio:.2f} is ambiguous "
                    f"(nearest int={nearest_int})"
                )

            self.depth_classes[name] = copy_num

        # Summary statistics
        cn_counts = Counter(self.depth_classes.values())
        logger.info(
            "Copy number distribution: " +
            ", ".join(f"CN={cn}: {count}" for cn, count in sorted(cn_counts.items()))
        )

        return self.depth_classes

    def identify_noise(
        self,
        min_depth_ratio: float = 0.15,
        max_depth_ratio: float = 10.0,
        min_length: int = 200,
        blast_confirmed: Optional[Set[str]] = None,
    ) -> Set[str]:
        """
        Identify segments that are likely noise or contamination.

        Criteria:
          - Depth far below or above expected range
          - Very short segments with no significant connections
          - Dead-end segments with outlier depth
          - BUT: segments with BLAST hits to references are KEPT

        Parameters
        ----------
        min_depth_ratio : float
            Minimum depth/median ratio to keep (default 0.15).
        max_depth_ratio : float
            Maximum depth/median ratio to keep (default 10.0).
        min_length : int
            Minimum segment length to retain (default 200).
        blast_confirmed : set, optional
            Segment names confirmed as mitochondrial by BLAST alignment.
            These are protected from noise filtering.

        Returns
        -------
        set
            Names of segments classified as noise.
        """
        if self.median_depth <= 0:
            raise ValueError("Must compute median depth first")

        if blast_confirmed is None:
            blast_confirmed = set()

        self.noise_segments.clear()

        for name, seg in self.graph.segments.items():
            # NEVER remove segments confirmed by BLAST alignment
            if name in blast_confirmed:
                continue

            ratio = seg.depth / self.median_depth if self.median_depth > 0 else 0

            # Depth outlier check
            if ratio < min_depth_ratio or ratio > max_depth_ratio:
                self.noise_segments.add(name)
                logger.debug(
                    f"Noise (depth): {name} ratio={ratio:.2f}"
                )
                continue

            # Length check (short + dead-end)
            if seg.length < min_length:
                degree = self.graph.degree(name)
                if degree <= 1:
                    self.noise_segments.add(name)
                    logger.debug(
                        f"Noise (short dead-end): {name} len={seg.length}"
                    )

        logger.info(
            f"Identified {len(self.noise_segments)} noise segments "
            f"out of {len(self.graph.segments)} "
            f"({len(blast_confirmed)} protected by BLAST)"
        )
        return self.noise_segments

    def identify_shared_contigs(self) -> Dict[str, List[int]]:
        """
        Identify contigs likely shared between multiple chromosomes
        based on elevated depth (copy number > 1).

        In plant mitogenomes, recombination creates shared regions
        that appear at junctions between chromosome-specific sequences.
        These shared contigs have approximately 2x, 3x, etc. depth
        relative to single-copy contigs.

        Returns
        -------
        dict
            segment_name -> list of chromosome indices it may belong to
            (preliminary; refined by reference alignment).
        """
        shared = {}
        for name, cn in self.depth_classes.items():
            if cn > 1 and name not in self.noise_segments:
                # A contig with CN=2 could be shared between 2 chromosomes
                # CN=3 could be in all 3, etc.
                # Actual chromosome assignment is refined later by alignment
                shared[name] = list(range(min(cn, self.ref_chromosome_count)))

        logger.info(
            f"Identified {len(shared)} potentially shared contigs "
            f"(copy number > 1)"
        )
        return shared

    def prune_dead_ends(self) -> Set[str]:
        """
        Iteratively remove dead-end segments (degree 1) that have
        outlier depth (not consistent with the graph median).

        This is gentler than removing all dead-ends, as some may be
        legitimate chromosome termini.

        Returns
        -------
        set
            Names of segments removed.
        """
        removed = set()
        changed = True

        while changed:
            changed = False
            for name in list(self.graph.segments.keys()):
                if name in removed:
                    continue

                degree = self.graph.degree(name)
                if degree > 1:
                    continue

                seg = self.graph.segments[name]
                ratio = seg.depth / self.median_depth if self.median_depth > 0 else 0

                # Remove dead-ends that are depth outliers
                if ratio < 0.3 or ratio > 5.0:
                    removed.add(name)
                    self.graph.remove_segment(name)
                    changed = True

        logger.info(f"Pruned {len(removed)} dead-end segments")
        return removed

    def get_depth_stats(self) -> Dict:
        """Return summary statistics about depth distribution."""
        depths = [s.depth for s in self.graph.segments.values() if s.depth > 0]
        if not depths:
            return {}

        return {
            "count": len(depths),
            "median": statistics.median(depths),
            "mean": statistics.mean(depths),
            "stdev": statistics.stdev(depths) if len(depths) > 1 else 0,
            "min": min(depths),
            "max": max(depths),
            "q25": sorted(depths)[len(depths) // 4],
            "q75": sorted(depths)[3 * len(depths) // 4],
        }
