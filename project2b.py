#!/usr/bin/env python3
"""
Project 2b: genome assembly from reads.

Pipeline:
  1. Build a k-mer spectrum from the single-end reads, dropping rare k-mers
     (sequencing errors) below a coverage threshold.
  2. Build the de Bruijn graph on (k-1)-mers and collapse non-branching chains
     into unitigs (contigs).
  3. Stitch unitigs into one ordered sequence, using paired-read links to choose
     among branches at repeats; fall back to highest-coverage edge otherwise.
  4. Map each single-end read back to the assembly (k-mer seed + verification,
     both strands) to obtain its position.
  5. Sort the read headers by mapped position and write predictions.csv.

Submission: predictions.csv at the root of predictions.zip (no nesting).
Only single-end read headers from project2b_reads.fasta appear in the output.
Paired reads are used only to resolve repeats, never written to the answer.
"""

import sys
import argparse
from collections import defaultdict, Counter

# ---- Tunable parameters -----------------------------------------------------
K = 20                  # k-mer length for assembly graph (< read length ~50)
MAP_K = 12              # smaller k for mapping reads back (recovers noisy reads)
MIN_KMER_COV = 4        # drop k-mers seen fewer than this many times (errors)
SEED_STEP = 4           # spacing between seeds when mapping reads back
MIN_UNITIG_LEN = K      # ignore unitigs shorter than this when stitching
# -----------------------------------------------------------------------------

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def parse_fasta(path):
    """Yield (header_without_'>', sequence). Headers kept verbatim."""
    header = None
    chunks = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line[0] == ">":
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


# ---- Step 1: spectrum -------------------------------------------------------
def build_spectrum(reads, k, min_cov):
    """Count k-mers across reads, return dict kmer -> coverage for solid kmers."""
    counts = Counter()
    for seq in reads:
        n = len(seq)
        for i in range(n - k + 1):
            counts[seq[i:i + k]] += 1
    return {kmer: c for kmer, c in counts.items() if c >= min_cov}


# ---- Step 2: de Bruijn graph + unitigs --------------------------------------
def build_debruijn(spectrum, k):
    """
    Nodes are (k-1)-mers. One directed edge per solid k-mer.
    Returns adjacency (node -> list of (next_node, coverage)) plus in/out degree.
    """
    adj = defaultdict(list)
    indeg = Counter()
    outdeg = Counter()
    for kmer, cov in spectrum.items():
        u, v = kmer[:-1], kmer[1:]
        adj[u].append((v, cov))
        outdeg[u] += 1
        indeg[v] += 1
    return adj, indeg, outdeg


def collapse_unitigs(adj, indeg, outdeg):
    """
    Collapse maximal non-branching paths into unitigs.
    A node is 'internal' to a unitig when indeg==1 and outdeg==1.
    Returns list of unitig sequences and the edge multiplicity along each.
    """
    nodes = set(adj.keys()) | {v for lst in adj.values() for v, _ in lst}

    def is_one_in_one_out(n):
        return indeg.get(n, 0) == 1 and outdeg.get(n, 0) == 1

    visited_edges = set()
    unitigs = []

    def extend(start):
        seq = start
        cur = start
        cov_sum = 0
        cov_n = 0
        while True:
            nxts = adj.get(cur, [])
            if len(nxts) != 1:
                break
            nxt, cov = nxts[0]
            if (cur, nxt) in visited_edges:
                break
            # stop if the next node is a branch entry (more than one way in)
            visited_edges.add((cur, nxt))
            seq += nxt[-1]
            cov_sum += cov
            cov_n += 1
            cur = nxt
            if not is_one_in_one_out(cur):
                break
        avg = cov_sum / cov_n if cov_n else 0
        return seq, avg

    # Start unitigs at every node that is not 1-in-1-out (true starts/branches),
    # then mop up any purely cyclic components.
    starts = [n for n in nodes if not is_one_in_one_out(n)]
    for s in starts:
        for nxt, _ in adj.get(s, []):
            if (s, nxt) in visited_edges:
                continue
            seq, avg = extend(s)
            if len(seq) >= MIN_UNITIG_LEN:
                unitigs.append((seq, avg))

    # Remaining unvisited edges belong to cycles with no branch node.
    for u in adj:
        for v, _ in adj[u]:
            if (u, v) not in visited_edges:
                seq, avg = extend(u)
                if len(seq) >= MIN_UNITIG_LEN:
                    unitigs.append((seq, avg))
    return unitigs


# ---- Step 3: stitch unitigs into one sequence -------------------------------
def assemble(unitigs, k, reads, paired):
    """
    Greedily chain unitigs by (k-1)-mer overlap. When a unitig's suffix matches
    multiple unitig prefixes (a repeat branch), use paired-read support to pick
    the continuation; otherwise pick the highest-coverage candidate.
    Returns a single assembled sequence (longest contig path).
    """
    if not unitigs:
        return ""

    seqs = [u for u, _ in unitigs]
    covs = [c for _, c in unitigs]
    overlap = k - 1

    # Index unitigs by their starting (k-1)-mer for quick successor lookup.
    by_prefix = defaultdict(list)
    for idx, s in enumerate(seqs):
        by_prefix[s[:overlap]].append(idx)

    # Paired support: map a (k-1)-mer to the set of read-pair ids whose mates
    # contain it. Used to test whether two unitigs are linked by the same pair.
    kmer_to_pairs = defaultdict(set)
    if paired:
        for pid, (m1, m2) in paired.items():
            for mate in (m1, m2):
                for i in range(len(mate) - overlap + 1):
                    kmer_to_pairs[mate[i:i + overlap]].add(pid)

    def paired_support(src_seq, dst_seq):
        """Count read pairs bridging src tail and dst head."""
        if not paired:
            return 0
        tail = src_seq[-overlap:]
        head = dst_seq[overlap:overlap * 2] if len(dst_seq) >= overlap * 2 else dst_seq[:overlap]
        a = kmer_to_pairs.get(tail, set())
        b = kmer_to_pairs.get(head, set())
        return len(a & b)

    used = [False] * len(seqs)
    # Begin from the longest unitig to anchor the assembly.
    start = max(range(len(seqs)), key=lambda i: len(seqs[i]))
    path = [start]
    used[start] = True

    # Extend forward.
    cur = start
    while True:
        suffix = seqs[cur][-overlap:]
        cands = [i for i in by_prefix.get(suffix, []) if not used[i]]
        if not cands:
            break
        if len(cands) == 1:
            nxt = cands[0]
        else:
            # repeat branch: prefer paired support, then coverage
            scored = sorted(
                cands,
                key=lambda i: (paired_support(seqs[cur], seqs[i]), covs[i]),
                reverse=True,
            )
            nxt = scored[0]
        used[nxt] = True
        path.append(nxt)
        cur = nxt

    # Spell the assembled sequence from the chosen unitig path.
    assembled = seqs[path[0]]
    for i in path[1:]:
        assembled += seqs[i][overlap:]

    # If unused unitigs remain, append the longest leftover so reads there still
    # map somewhere reasonable (keeps ordering stable rather than dropping reads).
    leftovers = sorted((i for i in range(len(seqs)) if not used[i]),
                       key=lambda i: len(seqs[i]), reverse=True)
    for i in leftovers:
        assembled += seqs[i]
    return assembled


# ---- Step 4: map reads back to the assembly ---------------------------------
def build_position_index(reference, k):
    idx = defaultdict(list)
    for i in range(len(reference) - k + 1):
        idx[reference[i:i + k]].append(i)
    return idx


def map_read(seq, ref, ref_index, k):
    """
    Return (position, mismatches) for the read's best placement along the
    assembled sequence, or None if unmappable. Tries both strands. Position is
    the offset into the assembled path, so sorting by it yields traversal order.
    """
    best = None  # (mismatches, position)
    for strand_seq in (seq, revcomp(seq)):
        n = len(strand_seq)
        votes = Counter()
        for off in range(0, n - k + 1, SEED_STEP):
            kmer = strand_seq[off:off + k]
            for pos in ref_index.get(kmer, ()):
                start = pos - off
                if 0 <= start <= len(ref) - 1:
                    votes[start] += 1
        if not votes:
            continue
        # take a few top-voted candidate starts, verify by mismatch count
        for start, _ in votes.most_common(3):
            window = ref[start:start + n]
            mm = sum(1 for a, b in zip(strand_seq, window) if a != b)
            mm += abs(len(window) - n)  # penalize truncated window at ends
            if best is None or mm < best[0]:
                best = (mm, start)
    return (best[1], best[0]) if best is not None else None


# ---- Driver -----------------------------------------------------------------
def run(reads_path, paired_path, output_path, k, min_cov):
    se = list(parse_fasta(reads_path))
    se_seqs = [s for _, s in se]
    sys.stderr.write(f"single-end reads: {len(se)}\n")

    paired = {}
    if paired_path:
        mates = defaultdict(dict)
        for hdr, seq in parse_fasta(paired_path):
            if hdr.endswith("/1"):
                mates[hdr[:-2]]["1"] = seq
            elif hdr.endswith("/2"):
                mates[hdr[:-2]]["2"] = seq
        for pid, d in mates.items():
            if "1" in d and "2" in d:
                paired[pid] = (d["1"], d["2"])
        sys.stderr.write(f"read pairs: {len(paired)}\n")

    spectrum = build_spectrum(se_seqs, k, min_cov)
    sys.stderr.write(f"solid {k}-mers: {len(spectrum)}\n")

    adj, indeg, outdeg = build_debruijn(spectrum, k)
    unitigs = collapse_unitigs(adj, indeg, outdeg)
    sys.stderr.write(f"unitigs: {len(unitigs)}\n")

    assembled = assemble(unitigs, k, se_seqs, paired)
    sys.stderr.write(f"assembled length: {len(assembled)}\n")

    ref_index = build_position_index(assembled, MAP_K)

    placed = []      # (position, mismatches, header)
    unmapped = []    # header
    for hdr, seq in se:
        res = map_read(seq, assembled, ref_index, MAP_K)
        if res is None:
            unmapped.append(hdr)
        else:
            pos, mm = res
            placed.append((pos, mm, hdr))
    sys.stderr.write(f"mapped: {len(placed)}, unmapped: {len(unmapped)}\n")

    # Order by path position; break ties by alignment quality then header so the
    # ordering is deterministic and reproducible.
    placed.sort(key=lambda x: (x[0], x[1], x[2]))
    ordered = [h for _, _, h in placed] + sorted(unmapped)

    with open(output_path, "w") as out:
        for hdr in ordered:
            out.write(f">{hdr}\n")
    sys.stderr.write(f"wrote {len(ordered)} headers to {output_path}\n")


def main():
    ap = argparse.ArgumentParser(description="Project 2b genome assembler")
    ap.add_argument("--reads", required=True,
                    help="single-end reads (project2b_reads.fasta)")
    ap.add_argument("--paired", default=None,
                    help="optional paired reads (project2b_paired_reads.fasta)")
    ap.add_argument("--output", default="predictions.csv")
    ap.add_argument("--k", type=int, default=K)
    ap.add_argument("--min-cov", type=int, default=MIN_KMER_COV)
    args = ap.parse_args()
    run(args.reads, args.paired, args.output, args.k, args.min_cov)


if __name__ == "__main__":
    main()
