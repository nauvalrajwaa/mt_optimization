#!/usr/bin/env python3
"""
MT-Opt: Mitochondrial Genome Graph Resolution Pipeline
========================================================

Main entry point for resolving PMAT assembly graphs into
multi-chromosome mitochondrial genome sequences.

Usage
-----
    python solve.py --gfa PMAT_mt_raw.gfa \
                    --ref c1.fasta c2.fasta c3.fasta \
                    --output results/ \
                    [--threads 4] [--min-overlap 200]

Input
-----
  - GFA file from PMAT assembler (mitochondrial reads)
  - Reference FASTA files (one per expected chromosome)

Output
------
  - Per-chromosome GFA files
  - Per-chromosome FASTA sequences
  - Assembly report with statistics
"""

import argparse
import json
import logging
import os
import sys
import time
from typing import List

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from graph_solver.gfa_parser import parse_gfa, write_gfa
from graph_solver.depth_analysis import DepthAnalyzer
from graph_solver.overlap_detection import OverlapDetector
from graph_solver.chromosome_assignment import ChromosomeAssigner
from graph_solver.graph_resolver import GraphResolver


def setup_logging(output_dir: str, verbose: bool = False):
    """Configure logging to both file and console."""
    os.makedirs(output_dir, exist_ok=True)

    log_level = logging.DEBUG if verbose else logging.INFO

    # Console handler
    console = logging.StreamHandler()
    console.setLevel(log_level)
    console.setFormatter(
        logging.Formatter('%(asctime)s [%(levelname)s] %(message)s',
                          datefmt='%H:%M:%S')
    )

    # File handler
    log_file = os.path.join(output_dir, 'graph_solver.log')
    file_handler = logging.FileHandler(log_file, mode='w')
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(
        logging.Formatter('%(asctime)s [%(levelname)s] %(name)s: %(message)s')
    )

    root_logger = logging.getLogger()
    root_logger.setLevel(logging.DEBUG)
    root_logger.addHandler(console)
    root_logger.addHandler(file_handler)

    return logging.getLogger(__name__)


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description='MT-Opt: Mitochondrial Genome Graph Resolution',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )

    parser.add_argument(
        '--gfa', required=True,
        help='Input GFA file from PMAT assembler',
    )
    parser.add_argument(
        '--ref', nargs='+', required=True,
        help='Reference chromosome FASTA files (one per chromosome)',
    )
    parser.add_argument(
        '--output', '-o', default='results',
        help='Output directory (default: results)',
    )
    parser.add_argument(
        '--threads', '-t', type=int, default=4,
        help='Number of threads for BLAST (default: 4)',
    )
    parser.add_argument(
        '--min-overlap', type=int, default=200,
        help='Minimum overlap length for junction detection (default: 200)',
    )
    parser.add_argument(
        '--min-identity', type=float, default=90.0,
        help='Minimum alignment identity %% (default: 90.0)',
    )
    parser.add_argument(
        '--depth-tolerance', type=float, default=0.4,
        help='Depth tolerance for copy number classification (default: 0.4)',
    )
    parser.add_argument(
        '--verbose', '-v', action='store_true',
        help='Enable verbose (debug) logging',
    )

    return parser.parse_args()


def generate_report(
    graph,
    depth_analyzer,
    overlap_detector,
    assigner,
    resolver,
    output_dir: str,
    elapsed: float,
):
    """Generate a comprehensive assembly report."""
    report_path = os.path.join(output_dir, 'assembly_report.txt')

    with open(report_path, 'w') as f:
        f.write("=" * 70 + "\n")
        f.write("MT-Opt: Mitochondrial Genome Graph Resolution Report\n")
        f.write("=" * 70 + "\n\n")

        # Input statistics
        f.write("INPUT STATISTICS\n")
        f.write("-" * 40 + "\n")
        f.write(f"  Total segments:      {len(graph.segments)}\n")
        f.write(f"  Total links:         {len(graph.links)}\n")
        f.write(f"  Total length:        {graph.total_length:,} bp\n\n")

        # Depth analysis
        f.write("DEPTH ANALYSIS\n")
        f.write("-" * 40 + "\n")
        stats = depth_analyzer.get_depth_stats()
        for key, val in stats.items():
            if isinstance(val, float):
                f.write(f"  {key:18s}: {val:.2f}\n")
            else:
                f.write(f"  {key:18s}: {val}\n")

        f.write(f"\n  Noise segments:      {len(depth_analyzer.noise_segments)}\n")
        f.write(f"  Median depth:        {depth_analyzer.median_depth:.1f}\n\n")

        # Copy number distribution
        f.write("COPY NUMBER DISTRIBUTION\n")
        f.write("-" * 40 + "\n")
        from collections import Counter
        cn_counts = Counter(depth_analyzer.depth_classes.values())
        for cn in sorted(cn_counts.keys()):
            f.write(f"  CN={cn}: {cn_counts[cn]} segments\n")
        f.write("\n")

        # Chromosome assignment
        f.write("CHROMOSOME ASSIGNMENTS\n")
        f.write("-" * 40 + "\n")
        f.write(assigner.summary() + "\n\n")

        # Overlap detection
        f.write("OVERLAP & JUNCTION DETECTION\n")
        f.write("-" * 40 + "\n")
        f.write(f"  Total alignments:    "
                f"{sum(len(v) for v in overlap_detector.ref_alignments.values())}\n")
        f.write(f"  Aligned segments:    "
                f"{len(overlap_detector.ref_alignments)}\n")
        f.write(f"  Junctions detected:  "
                f"{len(overlap_detector.junctions)}\n\n")

        # Resolved paths
        f.write("RESOLVED PATHS\n")
        f.write("-" * 40 + "\n")
        for path in resolver.paths:
            status = 'CIRCULAR' if path.is_circular else 'LINEAR'
            f.write(
                f"  {path.chromosome} ({path.path_type}):\n"
                f"    Status:    {status}\n"
                f"    Segments:  {len(path.segments)}\n"
                f"    Length:    {path.total_length:,} bp\n"
            )

            # List segments
            f.write("    Path:      ")
            seg_strs = [
                f"{name}({orient})"
                for name, orient in path.segments[:20]
            ]
            f.write(" -> ".join(seg_strs))
            if len(path.segments) > 20:
                f.write(f" ... ({len(path.segments) - 20} more)")
            f.write("\n\n")

        # Shared contigs detail
        shared = assigner.get_shared_segments()
        if shared:
            f.write("SHARED CONTIGS (Recombination Regions)\n")
            f.write("-" * 40 + "\n")
            for name in sorted(shared):
                assignment = assigner.assignments.get(name)
                seg = graph.segments.get(name)
                if assignment and seg:
                    chroms = ', '.join(assignment.chromosomes)
                    f.write(
                        f"  {name}: {seg.length:,} bp, "
                        f"depth={seg.depth:.1f}, "
                        f"chromosomes=[{chroms}]\n"
                    )
            f.write("\n")

        # Performance
        f.write("PERFORMANCE\n")
        f.write("-" * 40 + "\n")
        f.write(f"  Total time:          {elapsed:.1f} seconds\n")

        f.write("\n" + "=" * 70 + "\n")

    return report_path


def save_json_stats(
    graph,
    depth_analyzer,
    assigner,
    resolver,
    output_dir: str,
):
    """Save machine-readable statistics as JSON."""
    stats = {
        "input": {
            "segments": len(graph.segments),
            "links": len(graph.links),
            "total_length": graph.total_length,
        },
        "depth": depth_analyzer.get_depth_stats(),
        "chromosomes": {},
        "paths": [],
    }

    chrom_segs = assigner.get_chromosome_segments()
    for chrom, segs in chrom_segs.items():
        total_len = sum(
            graph.segments[s].length
            for s in segs if s in graph.segments
        )
        stats["chromosomes"][chrom] = {
            "segments": len(segs),
            "total_length": total_len,
            "shared_count": sum(
                1 for s in segs
                if s in assigner.assignments and
                   assigner.assignments[s].is_shared
            ),
        }

    for path in resolver.paths:
        stats["paths"].append({
            "chromosome": path.chromosome,
            "type": path.path_type,
            "is_circular": path.is_circular,
            "segments": len(path.segments),
            "total_length": path.total_length,
        })

    json_path = os.path.join(output_dir, 'stats.json')
    with open(json_path, 'w') as f:
        json.dump(stats, f, indent=2)

    return json_path


def main():
    """Main pipeline execution."""
    args = parse_args()

    # Setup
    logger = setup_logging(args.output, args.verbose)
    logger.info("=" * 60)
    logger.info("MT-Opt: Mitochondrial Genome Graph Resolution")
    logger.info("=" * 60)

    start_time = time.time()

    # Validate inputs
    if not os.path.exists(args.gfa):
        logger.error(f"GFA file not found: {args.gfa}")
        sys.exit(1)

    for ref in args.ref:
        if not os.path.exists(ref):
            logger.error(f"Reference file not found: {ref}")
            sys.exit(1)

    chromosome_names = [f"chr{i+1}" for i in range(len(args.ref))]
    logger.info(f"Input GFA: {args.gfa}")
    logger.info(f"References: {args.ref}")
    logger.info(f"Chromosomes: {chromosome_names}")

    # ─── Phase 1: Parse GFA ───────────────────────────────────
    logger.info("\n>>> PHASE 1: Parsing GFA assembly graph")
    graph = parse_gfa(args.gfa)

    # ─── Phase 2: Reference Alignment (needed before depth filtering) ──
    logger.info("\n>>> PHASE 2: Reference alignment & overlap detection")
    overlap_detector = OverlapDetector(
        graph,
        min_overlap=args.min_overlap,
        min_identity=args.min_identity,
    )

    overlap_detector.align_to_references(
        args.ref,
        threads=args.threads,
    )

    # Detect overlaps between adjacent contigs
    overlap_detector.detect_contig_overlaps()

    # Detect recombination junctions
    overlap_detector.detect_recombination_junctions(args.ref)

    # Get BLAST-confirmed segment names (protected from noise filtering)
    blast_confirmed = set(overlap_detector.ref_alignments.keys())
    logger.info(f"  {len(blast_confirmed)} segments confirmed by BLAST alignment")

    # ─── Phase 3: Depth Analysis (BLAST-aware) ────────────────
    logger.info("\n>>> PHASE 3: Depth & coverage analysis")
    depth_analyzer = DepthAnalyzer(
        graph,
        ref_chromosome_count=len(args.ref),
        depth_tolerance=args.depth_tolerance,
    )
    depth_analyzer.compute_median_depth()
    depth_analyzer.classify_copy_numbers()
    depth_analyzer.identify_noise(blast_confirmed=blast_confirmed)

    logger.info(f"  Depth stats: {depth_analyzer.get_depth_stats()}")

    # ─── Phase 4: Chromosome Assignment ───────────────────────
    logger.info("\n>>> PHASE 4: Chromosome assignment")
    assigner = ChromosomeAssigner(
        graph,
        depth_analyzer,
        overlap_detector,
        chromosome_names,
    )
    assigner.assign_all()
    logger.info(assigner.summary())

    # ─── Phase 5: Graph Resolution ────────────────────────────
    logger.info("\n>>> PHASE 5: Graph resolution & path finding")
    resolver = GraphResolver(
        graph,
        depth_analyzer,
        assigner,
        overlap_detector=overlap_detector,
    )
    paths = resolver.resolve()

    # ─── Phase 6: Export Results ──────────────────────────────
    logger.info("\n>>> PHASE 6: Exporting results")

    # Export GFA files per chromosome
    gfa_dir = os.path.join(args.output, 'chromosome_gfa')
    gfa_files = resolver.export_chromosome_gfa(gfa_dir)
    for f in gfa_files:
        logger.info(f"  GFA: {f}")

    # Export FASTA files per chromosome
    fasta_dir = os.path.join(args.output, 'chromosome_fasta')
    fasta_files = resolver.export_chromosome_fasta(fasta_dir)
    for f in fasta_files:
        logger.info(f"  FASTA: {f}")

    # Generate reports
    elapsed = time.time() - start_time
    report = generate_report(
        graph, depth_analyzer, overlap_detector,
        assigner, resolver, args.output, elapsed,
    )
    logger.info(f"  Report: {report}")

    json_stats = save_json_stats(
        graph, depth_analyzer, assigner, resolver, args.output,
    )
    logger.info(f"  Stats: {json_stats}")

    # ─── Summary ──────────────────────────────────────────────
    logger.info("\n" + "=" * 60)
    logger.info("RESOLUTION SUMMARY")
    logger.info("=" * 60)

    for path in paths:
        status = "✓ CIRCULAR" if path.is_circular else "○ LINEAR"
        logger.info(
            f"  {path.chromosome} ({path.path_type}): "
            f"{status}, {len(path.segments)} segments, "
            f"{path.total_length:,} bp"
        )

    shared = assigner.get_shared_segments()
    logger.info(f"\n  Shared contigs: {len(shared)}")
    logger.info(f"  Total time: {elapsed:.1f}s")
    logger.info("=" * 60)

    return 0


if __name__ == '__main__':
    sys.exit(main())
