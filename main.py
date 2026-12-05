from __future__ import annotations

from collections import Counter, defaultdict
from itertools import product
from math import log, exp
from typing import List

from fastapi import FastAPI, HTTPException
from fastapi.responses import HTMLResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
app = FastAPI(title="Genome Reconstruction Studio", version="1.0.0")
app.mount("/static", StaticFiles(directory=BASE_DIR / "static"), namegit init="static")

SAMPLE_READS = ["ATGCG", "TGCGT", "GCGTA", "CGTAC", "GTACG", "TACGA", "ACGAT", "CGATG", "GATGC", "ATGCC"]

class AnalyzeRequest(BaseModel):
    reads: List[str] = Field(min_length=2, max_length=40)
    k: int = Field(default=3, ge=2, le=7)
    error_probability: float = Field(default=0.01, ge=0.0001, le=0.25)
    max_candidates: int = Field(default=200, ge=2, le=1000)


def clean_reads(reads: List[str]) -> list[str]:
    cleaned = []
    for i, raw in enumerate(reads):
        read = raw.strip().upper()
        if not read:
            continue
        invalid = set(read) - set("ACGT")
        if invalid:
            raise ValueError(f"Read {i + 1} contains invalid DNA characters: {', '.join(sorted(invalid))}")
        cleaned.append(read)
    if len(cleaned) < 2:
        raise ValueError("Enter at least two non-empty DNA reads.")
    return cleaned


def build_graph(reads: list[str], k: int):
    counts = Counter()
    for read in reads:
        if len(read) < k:
            continue
        for i in range(len(read) - k + 1):
            counts[read[i:i+k]] += 1
    if not counts:
        raise ValueError(f"No {k}-mers can be formed. Every read must be at least {k} bases long.")

    edges = []
    nodes = set()
    outgoing = defaultdict(list)
    incoming = defaultdict(int)
    for mer, count in sorted(counts.items()):
        src, dst = mer[:-1], mer[1:]
        nodes.update((src, dst))
        edge = {"id": mer, "source": src, "target": dst, "label": mer, "count": count}
        edges.append(edge)
        # Keep each repeated k-mer as a separate traversal copy.
        for copy in range(count):
            outgoing[src].append((mer, dst, copy))
            incoming[dst] += 1
    for node in outgoing:
        outgoing[node].sort(key=lambda x: (x[0], x[2]))
    return sorted(nodes), edges, counts, outgoing, incoming


def enumerate_paths(counts: Counter, outgoing, incoming, limit: int):
    total_edges = sum(counts.values())
    starts = sorted({n for n in set(outgoing) | set(incoming) if len(outgoing[n]) - incoming[n] == 1})
    ends = sorted({n for n in set(outgoing) | set(incoming) if incoming[n] - len(outgoing[n]) == 1})
    bad = [n for n in set(outgoing) | set(incoming) if abs(len(outgoing[n]) - incoming[n]) > 1]
    if bad or not (len(starts) == len(ends) == 1 or (not starts and not ends)):
        return [], {"possible": False, "reason": "The graph does not have an Eulerian path: node in/out degrees are unbalanced.", "start_nodes": starts, "end_nodes": ends}

    start_nodes = starts if starts else sorted(n for n in outgoing if outgoing[n])
    results = set()
    explored = 0

    def dfs(node: str, used: Counter, sequence: str):
        nonlocal explored
        if len(results) >= limit or explored > 250000:
            return
        if sum(used.values()) == total_edges:
            results.add(sequence)
            explored += 1
            return
        # Identical copies of an edge are equivalent for sequence generation.
        seen_here = set()
        for mer, nxt, copy in outgoing.get(node, []):
            if used[mer] >= counts[mer] or mer in seen_here:
                continue
            seen_here.add(mer)
            used[mer] += 1
            dfs(nxt, used, sequence + mer[-1])
            used[mer] -= 1
            if len(results) >= limit:
                return

    for start in start_nodes:
        dfs(start, Counter(), start)
        if len(results) >= limit:
            break
    paths = sorted(results)
    info = {"possible": bool(paths), "reason": None if paths else "No complete Eulerian traversal uses every observed k-mer edge.", "start_nodes": start_nodes, "end_nodes": ends, "truncated": len(paths) >= limit, "explored": explored}
    return paths, info


def read_probability(read: str, genome: str, error: float) -> float:
    """Average likelihood over all possible read start positions (uniform start prior)."""
    if len(read) > len(genome):
        return 1e-300
    per_base_match = 1.0 - error
    per_base_mismatch = error / 3.0
    probs = []
    for start in range(len(genome) - len(read) + 1):
        segment = genome[start:start + len(read)]
        p = 1.0
        for observed, true in zip(read, segment):
            p *= per_base_match if observed == true else per_base_mismatch
        probs.append(p)
    return max(sum(probs) / len(probs), 1e-300)


def analyze(req: AnalyzeRequest):
    reads = clean_reads(req.reads)
    nodes, edges, counts, outgoing, incoming = build_graph(reads, req.k)
    paths, path_info = enumerate_paths(counts, outgoing, incoming, req.max_candidates)

    candidates = []
    if paths:
        log_likelihoods = []
        for genome in paths:
            ll = sum(log(read_probability(read, genome, req.error_probability)) for read in reads)
            log_likelihoods.append(ll)
        # Uniform prior over complete Eulerian reconstructions.
        max_ll = max(log_likelihoods)
        weights = [exp(ll - max_ll) for ll in log_likelihoods]
        normalizer = sum(weights)
        for i, (genome, ll, weight) in enumerate(zip(paths, log_likelihoods, weights)):
            candidates.append({
                "id": i + 1,
                "sequence": genome,
                "length": len(genome),
                "prior": 1.0 / len(paths),
                "log_likelihood": ll,
                "likelihood_relative": weight,
                "posterior": weight / normalizer,
                "posterior_percent": 100.0 * weight / normalizer,
            })
        candidates.sort(key=lambda c: c["posterior"], reverse=True)
        for rank, candidate in enumerate(candidates, 1):
            candidate["rank"] = rank
        best = candidates[0]
    else:
        best = None

    # Per-read best-fit mismatch diagnostic for each candidate.
    for candidate in candidates:
        diagnostics = []
        for read in reads:
            best_mismatch = min(sum(a != b for a, b in zip(read, candidate["sequence"][i:i+len(read)]))
                                for i in range(max(1, len(candidate["sequence"]) - len(read) + 1)))
            diagnostics.append({"read": read, "minimum_mismatches": best_mismatch, "has_possible_error": best_mismatch > 0})
        candidate["read_diagnostics"] = diagnostics

    return {
        "reads": reads,
        "k": req.k,
        "error_probability": req.error_probability,
        "nodes": [{"id": n, "label": n, "in_degree": incoming[n], "out_degree": len(outgoing[n])} for n in nodes],
        "edges": edges,
        "total_kmer_observations": sum(counts.values()),
        "distinct_kmers": len(counts),
        "candidate_count": len(candidates),
        "candidates": candidates,
        "best_candidate": best,
        "path_info": path_info,
        "model": {
            "prior": "Uniform prior over all enumerated complete Eulerian paths.",
            "likelihood": "For each read, average over all possible start positions. A matching base has probability 1-e; a mismatch has probability e/3. Read probabilities are multiplied assuming conditional independence.",
            "posterior": "P(G|R) = P(R|G)P(G) / sum_G P(R|G)P(G). Computed in log space for numerical stability.",
        }
    }


@app.get("/", response_class=HTMLResponse)
def home():
    return (BASE_DIR / "static" / "index.html").read_text(encoding="utf-8")

@app.get("/api/sample")
def sample():
    return {"reads": SAMPLE_READS, "k": 3, "error_probability": 0.01}

@app.post("/api/analyze")
def api_analyze(req: AnalyzeRequest):
    try:
        return analyze(req)
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
