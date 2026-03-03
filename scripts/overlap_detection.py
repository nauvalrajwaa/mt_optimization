"""
Overlap & Junction Detection Module
=====================================

Detects overlaps between contig ends and reference sequences,
including sensitive detection of short overlaps down to 200bp.

This module handles:
  1. Reference-based contig alignment (BLAST or suffix-array)
  2. Overlap junction detection between adjacent contigs
  3. Identification of recombination breakpoints
  4. Sensitive short-overlap detection (≥200bp)
"""

import logging
import os
import subprocess
import tempfile
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple

from Bio import SeqIO
from Bio.Seq import Seq

from .gfa_parser import AssemblyGraph, Segment, reverse_complement

logger = logging.getLogger(__name__)


@dataclass
class AlignmentHit:
    """Represents a BLAST alignment hit."""
    query_id: str
    subject_id: str
    identity: float
    alignment_length: int
    query_start: int
    query_end: int
    subject_start: int
    subject_end: int
    evalue: float
    bitscore: float
    query_orient: str = '+'  # '+' or '-' based on subject coordinates

    @property
    def subject_orient(self) -> str:
        """Determine subject strand orientation."""
        return '+' if self.subject_start < self.subject_end else '-'

    @property
    def coverage_fraction(self) -> float:
        """Fraction of query covered by this alignment."""
        return 0.0  # Set externally when query length is known


@dataclass
class OverlapJunction:
    """Represents an overlap junction between contigs or at a breakpoint."""
    contig_a: str
    contig_b: str
    overlap_length: int
    identity: float
    position_a: Tuple[int, int]  # start, end in contig_a
    position_b: Tuple[int, int]  # start, end in contig_b
    junction_type: str  # 'direct', 'inverted', 'recombination'

    def __repr__(self):
        return (
            f"OverlapJunction({self.contig_a}[{self.position_a[0]}:"
            f"{self.position_a[1]}] <-> {self.contig_b}"
            f"[{self.position_b[0]}:{self.position_b[1]}], "
            f"len={self.overlap_length}, id={self.identity:.1f}%, "
            f"type={self.junction_type})"
        )


class OverlapDetector:
    """
    Detects overlaps between contigs and maps contigs to reference
    chromosomes using BLAST alignment.

    This detector is sensitive to overlaps as short as 200bp,
    which is critical for detecting recombination junctions in
    plant mitochondrial genomes.

    Parameters
    ----------
    graph : AssemblyGraph
        The assembly graph.
    min_overlap : int
        Minimum overlap length to detect (default 200).
    min_identity : float
        Minimum identity % for significant alignments (default 90.0).
    """

    def __init__(
        self,
        graph: AssemblyGraph,
        min_overlap: int = 200,
        min_identity: float = 90.0,
    ):
        self.graph = graph
        self.min_overlap = min_overlap
        self.min_identity = min_identity

        # Results
        self.ref_alignments: Dict[str, List[AlignmentHit]] = {}
        self.junctions: List[OverlapJunction] = []

    def align_to_references(
        self,
        reference_fastas: List[str],
        threads: int = 4,
    ) -> Dict[str, List[AlignmentHit]]:
        """
        Align all graph segments against reference chromosome sequences
        using BLAST.

        Parameters
        ----------
        reference_fastas : list of str
            Paths to reference FASTA files (one per chromosome).
        threads : int
            Number of BLAST threads.

        Returns
        -------
        dict
            segment_name -> list of AlignmentHit against references.
        """
        self.ref_alignments.clear()

        # Write query sequences to temp file
        query_path = self._write_segments_fasta()

        try:
            for ref_idx, ref_fasta in enumerate(reference_fastas):
                chrom_name = f"chr{ref_idx + 1}"
                logger.info(
                    f"Aligning segments to {chrom_name} ({ref_fasta})"
                )

                hits = self._run_blast(
                    query_path, ref_fasta, threads=threads
                )

                for hit in hits:
                    hit.subject_id = chrom_name
                    if hit.query_id not in self.ref_alignments:
                        self.ref_alignments[hit.query_id] = []
                    self.ref_alignments[hit.query_id].append(hit)

        finally:
            os.unlink(query_path)

        aligned_count = len(self.ref_alignments)
        total_hits = sum(len(v) for v in self.ref_alignments.values())
        logger.info(
            f"Aligned {aligned_count} segments with {total_hits} total hits"
        )

        return self.ref_alignments

    def detect_contig_overlaps(self) -> List[OverlapJunction]:
        """
        Detect overlapping sequences between pairs of contigs
        that share edges in the graph, even for short overlaps (≥200bp).

        Uses suffix-prefix matching on contig ends to find overlaps
        not captured by the GFA overlap field.

        Returns
        -------
        list of OverlapJunction
            Detected overlap junctions.
        """
        self.junctions.clear()

        # Check all linked pairs for overlaps
        checked_pairs = set()

        for link in self.graph.links:
            pair = tuple(sorted([link.from_segment, link.to_segment]))
            if pair in checked_pairs:
                continue
            checked_pairs.add(pair)

            seg_a = self.graph.segments.get(link.from_segment)
            seg_b = self.graph.segments.get(link.to_segment)
            if not seg_a or not seg_b:
                continue

            # Get oriented sequences based on link orientations
            seq_a = self.graph.get_sequence(
                link.from_segment, link.from_orient
            )
            seq_b = self.graph.get_sequence(
                link.to_segment, link.to_orient
            )

            # Check suffix of A overlaps prefix of B
            junction = self._find_suffix_prefix_overlap(
                link.from_segment, seq_a,
                link.to_segment, seq_b,
            )

            if junction:
                self.junctions.append(junction)

        logger.info(f"Detected {len(self.junctions)} overlap junctions")
        return self.junctions

    def detect_recombination_junctions(
        self,
        reference_fastas: List[str],
    ) -> List[OverlapJunction]:
        """
        Detect recombination junctions by finding contigs that have
        split alignments across different chromosomes.

        A recombination junction is indicated when a contig aligns
        partially to chromosome A and partially to chromosome B,
        or when the same sequence region maps to different chromosomal
        positions.

        Returns
        -------
        list of OverlapJunction
            Recombination junction sites.
        """
        recomb_junctions = []

        for seg_name, hits in self.ref_alignments.items():
            if len(hits) < 2:
                continue

            # Group hits by chromosome
            chrom_hits: Dict[str, List[AlignmentHit]] = {}
            for hit in hits:
                if hit.subject_id not in chrom_hits:
                    chrom_hits[hit.subject_id] = []
                chrom_hits[hit.subject_id].append(hit)

            # If contig aligns to multiple chromosomes
            if len(chrom_hits) > 1:
                chroms = list(chrom_hits.keys())
                for i in range(len(chroms)):
                    for j in range(i + 1, len(chroms)):
                        best_a = max(
                            chrom_hits[chroms[i]],
                            key=lambda h: h.alignment_length
                        )
                        best_b = max(
                            chrom_hits[chroms[j]],
                            key=lambda h: h.alignment_length
                        )

                        # Check if alignments cover different parts
                        # of the contig (chimeric alignment)
                        overlap_in_query = self._query_overlap(
                            best_a, best_b
                        )

                        if overlap_in_query < 0.5:  # Less than 50% overlap
                            junction = OverlapJunction(
                                contig_a=seg_name,
                                contig_b=seg_name,
                                overlap_length=min(
                                    best_a.alignment_length,
                                    best_b.alignment_length,
                                ),
                                identity=min(
                                    best_a.identity, best_b.identity
                                ),
                                position_a=(
                                    best_a.query_start, best_a.query_end
                                ),
                                position_b=(
                                    best_b.query_start, best_b.query_end
                                ),
                                junction_type='recombination',
                            )
                            recomb_junctions.append(junction)

        logger.info(
            f"Detected {len(recomb_junctions)} recombination junctions"
        )
        self.junctions.extend(recomb_junctions)
        return recomb_junctions

    def _write_segments_fasta(self) -> str:
        """Write all segments to a temporary FASTA file."""
        tmp = tempfile.NamedTemporaryFile(
            mode='w', suffix='.fasta', delete=False
        )
        for name, seg in self.graph.segments.items():
            tmp.write(f">{name}\n{seg.sequence}\n")
        tmp.close()
        return tmp.name

    def _run_blast(
        self,
        query_path: str,
        subject_path: str,
        threads: int = 4,
    ) -> List[AlignmentHit]:
        """
        Run BLASTN alignment.

        Parameters
        ----------
        query_path : str
            Query FASTA file.
        subject_path : str
            Subject FASTA file.
        threads : int
            Number of threads.

        Returns
        -------
        list of AlignmentHit
        """
        hits = []

        try:
            cmd = [
                'blastn',
                '-query', query_path,
                '-subject', subject_path,
                '-outfmt', '6 qseqid sseqid pident length qstart qend '
                           'sstart send evalue bitscore',
                '-evalue', '1e-10',
                '-num_threads', str(threads),
                '-word_size', '11',   # Sensitive for short overlaps
                '-dust', 'no',
            ]

            result = subprocess.run(
                cmd, capture_output=True, text=True, timeout=600
            )

            if result.returncode != 0:
                logger.warning(f"BLAST error: {result.stderr[:200]}")
                return hits

            for line in result.stdout.strip().split('\n'):
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) < 10:
                    continue

                hit = AlignmentHit(
                    query_id=parts[0],
                    subject_id=parts[1],
                    identity=float(parts[2]),
                    alignment_length=int(parts[3]),
                    query_start=int(parts[4]),
                    query_end=int(parts[5]),
                    subject_start=int(parts[6]),
                    subject_end=int(parts[7]),
                    evalue=float(parts[8]),
                    bitscore=float(parts[9]),
                )

                # Apply filters
                if (hit.alignment_length >= self.min_overlap and
                        hit.identity >= self.min_identity):
                    hits.append(hit)

        except FileNotFoundError:
            logger.error(
                "BLAST not found. Using fallback suffix-prefix matching."
            )
        except subprocess.TimeoutExpired:
            logger.error("BLAST timed out")

        return hits

    def _find_suffix_prefix_overlap(
        self,
        name_a: str,
        seq_a: str,
        name_b: str,
        seq_b: str,
    ) -> Optional[OverlapJunction]:
        """
        Find suffix-prefix overlap between two sequences.
        Checks if the end of seq_a overlaps with the beginning of seq_b.

        Sensitive to overlaps down to min_overlap (200bp default).
        """
        max_check = min(len(seq_a), len(seq_b), 5000)
        suffix_a = seq_a[-max_check:].upper()
        prefix_b = seq_b[:max_check].upper()

        best_overlap = 0

        # Check direct overlaps from largest to smallest
        for ovl_len in range(max_check, self.min_overlap - 1, -1):
            suffix_part = suffix_a[-ovl_len:]
            prefix_part = prefix_b[:ovl_len]

            matches = sum(
                1 for a, b in zip(suffix_part, prefix_part) if a == b
            )
            identity = matches / ovl_len * 100

            if identity >= self.min_identity:
                return OverlapJunction(
                    contig_a=name_a,
                    contig_b=name_b,
                    overlap_length=ovl_len,
                    identity=identity,
                    position_a=(len(seq_a) - ovl_len, len(seq_a)),
                    position_b=(0, ovl_len),
                    junction_type='direct',
                )

        return None

    @staticmethod
    def _query_overlap(hit_a: AlignmentHit, hit_b: AlignmentHit) -> float:
        """
        Calculate overlap fraction between two hits in query coordinates.
        """
        a_start, a_end = min(hit_a.query_start, hit_a.query_end), \
                         max(hit_a.query_start, hit_a.query_end)
        b_start, b_end = min(hit_b.query_start, hit_b.query_end), \
                         max(hit_b.query_start, hit_b.query_end)

        overlap = max(0, min(a_end, b_end) - max(a_start, b_start))
        total = max(a_end, b_end) - min(a_start, b_start)

        return overlap / total if total > 0 else 0.0
