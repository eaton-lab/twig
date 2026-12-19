"""Score directed protein hits and construct a sparse native MCL matrix."""

import gzip
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from loguru import logger
from scipy import sparse
from scipy.optimize import OptimizeWarning, curve_fit

from twig.seqlab.orthogroup_cds import _sha256
from twig.utils.exceptions import TwigError


def _length_fit(length_product, scores):
    """Fit the upper envelope within equal-count length bins (OrthoFinder 3.2)."""
    order = np.argsort(length_product, kind="stable")
    x, y = length_product[order], scores[order]
    if len(x) >= 100:
        size = 1000 if len(x) > 5000 else 200 if len(x) > 1000 else 20
        end = len(x) // size * size
        bins = y[:end].reshape(-1, size)
        mask = (bins >= np.percentile(bins, 95, axis=1)[:, None]).ravel()
        x, y = x[:end][mask], y[:end][mask]
    if len(x) < 2:
        return None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", OptimizeWarning)
        params, _ = curve_fit(lambda v, a, b: a * np.log10(v) + b, x, np.log10(y))
    return params


def _read_block(path, pin, shape, same):
    if _sha256(path) != pin:
        raise TwigError(f"{path}: DIAMOND hit checksum mismatch")
    with gzip.open(path, "rb") as stream:
        if not stream.peek(1):
            return sparse.csr_matrix(shape)
        hits = np.loadtxt(stream, dtype=float, ndmin=2, comments=None)
    if hits.shape[1] != 3 or not np.isfinite(hits).all():
        raise TwigError(
            f"{path}: expected two integer identifiers and a finite bit score"
        )
    queries, targets = hits[:, :2].astype(np.int64).T
    if (
        not (hits[:, 0] == queries).all()
        or not (hits[:, 1] == targets).all()
        or queries.min() < 0
        or targets.min() < 0
        or queries.max() >= shape[0]
        or targets.max() >= shape[1]
    ):
        raise TwigError(f"{path}: hit contains an unknown search-local protein ID")
    scores = hits[:, 2]
    keep = scores > 0
    if same:
        keep &= queries != targets
    queries, targets, scores = queries[keep], targets[keep], scores[keep]
    if not len(scores):
        return sparse.csr_matrix(shape)
    # Record the best HSP for a pair. Sparse constructors would sum duplicates.
    order = np.lexsort((scores, targets, queries))
    queries, targets, scores = queries[order], targets[order], scores[order]
    last = np.r_[(queries[1:] != queries[:-1]) | (targets[1:] != targets[:-1]), True]
    return sparse.csr_matrix(
        (scores[last], (queries[last], targets[last])), shape=shape
    )


def _row_max(matrix):
    counts = np.diff(matrix.indptr)
    result = np.zeros(matrix.shape[0])
    nonempty = counts > 0
    if nonempty.any():
        result[nonempty] = np.maximum.reduceat(
            matrix.data, matrix.indptr[:-1][nonempty]
        )
    return result


def _save_block(search, record, lengths, mode, tmp):
    i, j = record["query"], record["target"]
    from twig.seqlab.phases import _pool_block

    matrix = (
        _pool_block(search, record["parts"])
        if "parts" in record
        else _read_block(
            search / record["path"],
            record["sha256"],
            (len(lengths[i]), len(lengths[j])),
            i == j,
        )
    )
    rows = np.repeat(np.arange(matrix.shape[0]), np.diff(matrix.indptr))
    cols = matrix.indices
    if mode == "geometric-rbh":
        matrix.data *= (lengths[i] ** -0.5)[rows]
        matrix.data *= (lengths[j] ** -0.5)[cols]
    elif matrix.nnz:
        params = _length_fit(lengths[i][rows] * lengths[j][cols], matrix.data)
        if params is None:
            matrix = sparse.csr_matrix(matrix.shape)
        else:
            a, b = params
            matrix.data *= (lengths[i] ** -a)[rows]
            matrix.data *= (lengths[j] ** -a)[cols]
            matrix.data *= 10 ** (-b)
    sparse.save_npz(tmp / f"score-{i}-{j}.npz", matrix, compressed=False)
    if i != j:
        mask = matrix.copy()
        maxima = _row_max(mask)
        mask.data = (
            mask.data > np.repeat(maxima - 0.001, np.diff(mask.indptr))
        ).astype(np.int8)
        mask.eliminate_zeros()
        sparse.save_npz(tmp / f"best-{i}-{j}.npz", mask, compressed=False)


def _cutoffs(i, count, sizes, mode, tmp):
    """Estimate each protein's weakest ortholog link from cross-assembly reciprocal best hits."""
    others = [j for j in range(count) if i != j]
    reciprocal = []
    best_other = np.zeros(sizes[i])
    unique = np.zeros((len(others), sizes[i]))
    for k, j in enumerate(others):
        score = sparse.load_npz(tmp / f"score-{i}-{j}.npz")
        best_other = np.maximum(best_other, _row_max(score))
        forward = sparse.load_npz(tmp / f"best-{i}-{j}.npz")
        reverse = sparse.load_npz(tmp / f"best-{j}-{i}.npz")
        pairs = forward.multiply(reverse.T).multiply(score).tocsr()
        pairs.sort_indices()
        n = np.diff(pairs.indptr)
        one = n == 1
        unique[k, one] = pairs.data[pairs.indptr[:-1][one]]
        rows = np.flatnonzero(n)
        # The release's indexed row update retains the last tied column for
        # this species. Retain that ordering for reproducible close-score ties.
        reciprocal.append((rows, pairs.data[pairs.indptr[rows + 1] - 1]))
    factors = np.ones(len(others))
    if mode == "geometric-rbh":
        # The tenth percentile of pairwise RBH ratios estimates how scores
        # change toward a more distant assembly. Missing pairs contribute unity.
        for a, first in enumerate(unique):
            for b, second in enumerate(unique):
                if a != b:
                    common = (first > 0) & (second > 0)
                    if common.any():
                        factors[b] = min(
                            factors[b],
                            np.percentile(first[common] / second[common], 10),
                        )
    limit = np.full(sizes[i], np.inf)
    for factor, (rows, scores) in zip(factors, reciprocal):
        limit[rows] = np.minimum(limit[rows], factor * scores)
    missing = np.isinf(limit)
    limit[missing] = best_other[missing] + 1e-6
    return limit


def _graph_part(i, offsets, limits, tmp):
    parts = []
    for j in range(len(limits)):
        matrix = sparse.load_npz(tmp / f"score-{i}-{j}.npz")
        reverse = sparse.load_npz(tmp / f"score-{j}-{i}.npz")
        reverse.data = (
            reverse.data >= np.repeat(limits[j], np.diff(reverse.indptr))
        ).astype(np.int8)
        reverse.eliminate_zeros()
        forward = matrix.copy()
        forward.data = (
            matrix.data >= np.repeat(limits[i], np.diff(matrix.indptr))
        ).astype(np.int8)
        forward.eliminate_zeros()
        # Either endpoint can admit the edge; support from both doubles its
        # weight. Keep the directed score when DIAMOND scores differ by direction.
        block = matrix.multiply(forward + reverse.T).tocsr()
        parts.append(block)
    full = sparse.hstack(parts, format="csr")
    full.sort_indices()
    with (tmp / f"graph-{i}").open("w") as stream:
        for row in range(full.shape[0]):
            a, b = full.indptr[row : row + 2]
            entries = "".join(
                f"{col}:{weight:.3f} "
                for col, weight in zip(
                    full.indices[a:b].tolist(), full.data[a:b].tolist()
                )
            )
            stream.write(f"{offsets[i]+row}    {entries}$\n")


def _write_graph(search, records, lengths, mode, threads, tmp):
    import shutil

    sizes = [len(s) for s in lengths]
    n = sum(sizes)
    offsets = np.cumsum([0, *sizes[:-1]])
    nsamples = len(sizes)
    # Limit simultaneous loaded proteomes. No worker materializes a dense
    # protein-by-protein matrix or holds the entire study graph in memory.
    workers = min(threads, 4)
    total = len(records)
    logger.info(
        "Normalizing {:,} directed hit blocks with {} scoring (worker limit: {})",
        total,
        mode,
        workers,
    )
    report_every = max(1, (total + 9) // 10)
    with ThreadPoolExecutor(workers) as pool:
        blocks = pool.map(
            lambda rec: _save_block(search, rec, lengths, mode, tmp), records
        )
        for count, _ in enumerate(blocks, 1):
            if count % report_every == 0 and count < total:
                logger.info("Normalized {:,}/{:,} hit blocks", count, total)
        logger.info(
            "Estimating graph cutoffs from reciprocal best hits across {} samples",
            nsamples,
        )
        limits = list(
            pool.map(lambda i: _cutoffs(i, nsamples, sizes, mode, tmp), range(nsamples))
        )
        logger.info("Writing sparse MCL graph for {:,} proteins", n)
        list(pool.map(lambda i: _graph_part(i, offsets, limits, tmp), range(nsamples)))
    graph = tmp / "graph.mci"
    with graph.open("wb") as stream:
        stream.write(
            f"(mclheader\nmcltype matrix\ndimensions {n}x{n}\n)\n\n(mclmatrix\nbegin\n\n".encode()
        )
        for i in range(nsamples):
            with (tmp / f"graph-{i}").open("rb") as part:
                shutil.copyfileobj(part, stream)
        stream.write(b")\n")
    return graph
