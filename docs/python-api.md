# Python API

The top-level `oecluster` package is the recommended way to use OECluster from
notebooks, scripts, and data-processing pipelines. It accepts OpenEye molecule
objects, computes pairwise and cross distance matrices, clusters them with
several algorithms, selects representatives, and reports cluster quality.

Advanced users can still reach the lower-level SWIG bindings at
`oecluster.oecluster` (and the compiled extension `oecluster._oecluster`) when
they need direct control over the C++ classes.

A generated reference for the classes and functions defined in the `oecluster`
package is in [](api/python). The option and storage structs that come straight
from the SWIG bindings and that the package exports -- `FingerprintOptions`,
`ButinaOptions` and `DenseStorage` among them -- are described on the generated
SWIG class page, [](api/swig-classes). This page is the narrative guide.

## Concurrency

A call that releases the GIL, as most long computations do, lets other
Python threads keep running. Such a call reads its inputs without a lock: do
not mutate anything passed to a running call from another thread. That covers
a matrix's storage, an `oefp.OEFPBatch` and a `DoubleVector`. Building a
comparison, computing descriptor statistics and `descriptor_excluded_indices`
keep the GIL.

Parallel work that runs OpenEye code needs a thread-safe OpenEye
memory-pool mode, one with the Mutexed or ThreadLocal bit, such as the
default. That work is comparison scoring for every comparison except
fingerprint and descriptor, descriptor calculation when a descriptor
comparison or descriptor statistics are built or `descriptor_excluded_indices`
is called, and Murcko extraction. When the
application sets a mode without either bit through `oechem.OESetMemPoolMode`,
oecluster runs that work single-threaded on the calling thread, and a call
that normally releases the GIL keeps it while its native work runs, except
while a progress callback runs Python code. Other Python threads then run no
Python code meanwhile, and two oecluster calls never run their native work at
the same time. This does not stop native code that another thread is already
running without the GIL, an OpenEye call included: an application that sets
such a mode must keep its own OpenEye work off other threads meanwhile, as
OpenEye requires under these modes anyway.

oecluster reads the mode from `openeye.oechem` when the application has
imported it; a read that fails, or a value that is not a plain int, is treated
as unsafe. If `openeye.oechem` was never imported, the mode reported by
oecluster's own OpenEye copy stands. This holds whether the extension links
OpenEye as shared libraries (the macOS and Linux wheels) or statically (the
Windows wheel).

Thread counts, timings and per-worker memory given elsewhere in these docs
assume a thread-safe mode. Under an unsafe mode, a comparison that runs
OpenEye code is scored by one worker on the calling thread, with one clone,
whatever `num_threads` asks for. Matrix inputs, and the fingerprint and
descriptor comparisons, keep the requested count.

## Distance Matrices

`pdist()` computes the symmetric within-set pairwise distance matrix. The first
argument is the item set (OpenEye molecules), the second names the comparison
method, and method-specific keywords are forwarded to that comparison.

```python
import oecluster

dm = oecluster.pdist(
    mols,
    "fingerprint",
    fp_type="morgan",
    metric="tanimoto",
    num_threads=8,
)

print(dm.condensed)     # scipy-compatible condensed vector
print(dm.squareform())  # full NxN matrix
dm.to_file("distances.npz")
```

`pdist()` returns a `SymmetricDistanceMatrix`. The supported comparison names
are `"descriptor"`, `"fingerprint"`, `"mcs"`, `"rmsd"`, `"rocs"`,
`"sitehopper"`, and `"superpose"` (`"sitehopper"` is a superpose mode). See
[Comparison Methods](#comparison-methods) for the keyword arguments each one
accepts, and [Metric Requirements](#metric-requirements) for which of them
produce a matrix the clustering algorithms will accept.

The second argument may instead be a **prebuilt comparison** such as
`FingerprintComparison(mols)`, and that form has a narrower contract, because
a prebuilt comparison already carries both its items and the options it was
built with. Anything passed beside it that it would discard is refused rather
than dropped in silence:

```python
cmp = oecluster.FingerprintComparison(mols)

oecluster.pdist(mols, cmp, metric="dice")
# TypeError: pdist does not take comparison options alongside a prebuilt
# comparison, ...

oecluster.pdist(mols[:5], cmp)
# ValueError: pdist was given 5 items and a prebuilt comparison over
# len(mols): ...

oecluster.pdist((m for m in mols), cmp)
# TypeError: pdist requires items to be a sized sequence when a prebuilt
# comparison is passed, ...
```

The keywords are judged first: no change to `items` makes a dropped option
take effect. `items` must then have a length, so the two can be checked
against each other -- a generator or any other unsized iterable is refused on
this branch, though both remain fine with a comparison *name*. On this branch
`items` contributes nothing but that count; the distances are the
comparison's, and the matrix carries no labels and no `params`.
`similarity=` is the one keyword that is not refused, being a named parameter
rather than a comparison option, but a prebuilt comparison ignores it and
reads its own orientation.

Storage is chosen by keyword:

```python
# Sparse: keep only short distances, for threshold graph algorithms.
dm = oecluster.pdist(mols, "fingerprint", metric="tanimoto", cutoff=0.35)

# Memory-mapped: dense distances that fit on disk but not in RAM.
dm = oecluster.pdist(mols, "fingerprint", output="distances.mmap")
```

`cdist()` computes the rectangular NxM cross distance matrix between two
distinct item sets and returns a `CrossDistanceMatrix`:

```python
cross_dm = oecluster.cdist(queries, targets, "fingerprint", metric="tanimoto")
print(cross_dm.matrix[0, :])  # distances from first query to all targets
```

Use `cdist()` when you need distances from one set (for example virtual
screening hits) to another (for example an in-house collection), rather than
the symmetric within-set distances `pdist()` computes.

Both functions accept `similarity=True` to return similarities instead of
distances where the comparison supports it, plus shared parallelism controls
(`num_threads`, `chunk_size`) and a `progress` callback.

Reload a saved matrix with `load_distance_matrix()`:

```python
dm = oecluster.load_distance_matrix("distances.npz")
```

## Clustering

Most clustering functions take a `DistanceMatrix`. Two do not: BitBirch takes an
OEFP fingerprint batch, and Murcko takes molecules directly, because it
partitions on chemical structure rather than on distance. All of them return a
result that subclasses `ClusteringResult`.
A result can also be built by hand, for example to score an external
partition with `cluster_report`. Its labels and members must be integers:
each goes through `operator.index`, so a float, a numeric string or `None`
raises `TypeError`, as `partition_agreement` and `sar_coherence` already
refuse non-integer bare labels.

```python
result = oecluster.butina(dm, threshold=0.35, reordering=False)

# Length-n, scikit-learn-style assignment array.
labels = result.labels

# Tuple of clusters, each a tuple of member indices.
for cluster_id, cluster in enumerate(result.clusters):
    print(cluster_id, len(cluster))

len(result)        # number of clusters
result[0]          # first cluster's member indices
result.method      # "butina"
```

The available algorithms and their key parameters:

| Function | Input | Key parameters |
|----------|-------|----------------|
| `butina(items, threshold, ...)` | `DistanceMatrix`, comparison, or items | `threshold`, `reordering`, `max_graph_bytes` |
| `sphere_exclusion(items, threshold, ...)` | `DistanceMatrix`, comparison, or items | `threshold`, `order`, `assignment` |
| `dbscan(items, eps, ...)` | `DistanceMatrix`, comparison, or items | `eps`, `min_samples`, `max_graph_bytes` |
| `hdbscan(items, ...)` | `DistanceMatrix`, comparison, or items | `min_cluster_size`, `min_samples`, `cluster_selection_method` |
| `agglomerative(items, ...)` | `DistanceMatrix`; comparison or items with `linkage="single"` | `n_clusters`, `distance_threshold`, `linkage` |
| `k_medoids(items, ...)` | `DistanceMatrix`, comparison, or items | `n_clusters`, `init`, `initial_medoids`, `max_comparisons` |
| `bitbirch(fingerprints, ...)` | `oefp.OEFPBatch` | `threshold`, `branching_factor`, `merge_criterion` |
| `murcko(mols, ...)` | `list[OEMolBase]` | `scaffold` |

Algorithm-specific outputs live on the specific result subclass — for example
`DBSCANResult.core_sample_indices` or `BitBirchResult.centroids` — so a result
never carries fields that do not apply to its algorithm.

### Clustering without a matrix

`butina()`, `dbscan()` and `sphere_exclusion(..., order="neighbors")` also
cluster straight from a comparison, holding no N x N matrix. Their first
argument, `items`, takes the three forms `cluster_report()` takes:

- a `SymmetricDistanceMatrix`, as before: dense or memory-mapped, and for
  `butina()` and `dbscan()` also sparse;
- a prebuilt comparison such as `FingerprintComparison(mols)`;
- a sequence of items with `comparison=` naming a comparison, whose options
  go in the remaining keyword arguments.

```python
result = oecluster.butina(mols, 0.35, comparison="fingerprint",
                          max_graph_bytes=8 * 2**30)
result = oecluster.dbscan(oecluster.FingerprintComparison(mols), 0.35,
                          min_samples=5)
```

For `butina()` and `dbscan()`, `distance_matrix=` remains a keyword alias
that accepts only a matrix, so `butina(dm, 0.35)`,
`butina(dm, threshold=0.35)` and
`butina(distance_matrix=dm, threshold=0.35)` all behave as before.

All three cluster from the threshold neighbor graph, and the comparison forms
build it in two passes over every pair: the first counts each item's
neighbors, the second records them. Only `sphere_exclusion()`'s
`assignment="nearest"` compares further pairs, O(N·k) of them for k centers.
The graph is the only pairwise structure they keep: on a 64-bit platform it
costs 16 bytes per within-threshold pair plus 16 bytes per item, where a
condensed matrix costs 8 bytes for every pair, about 40 GB at 100,000 items.

**The memory guard.** The first pass gives the graph's exact size before any
of it is allocated, and a graph above the limit raises `MemoryError` naming
the item count, the edge count and the bytes it would need. By default the
limit is the larger of the condensed matrix the graph replaces and 1 GiB;
`max_graph_bytes=` replaces it with an explicit budget. Set one on large
runs. At a million items the default is the 4 TB matrix size, which protects
nothing on a real machine, and on Linux an oversized allocation usually does
not fail when it is made: overcommit lets it succeed, and the process is
killed later, while filling it. `max_graph_bytes` is refused with a matrix,
and with `sphere_exclusion()` under any order other than `"neighbors"`,
because neither builds a graph from a comparison.

**Exactness.** The result equals the matrix form's over a matrix filled
through the same `Compare`, for every `num_threads` and `chunk_size`. Against
`pdist()` the agreement is per distance, to about 1e-12, so a pair that close
to the threshold can be decided differently. The two passes must see the same
value for every pair; the test suite checks every built-in comparison family
except ROCS, in one or two configurations each, and each returns
bit-identical values across calls and across clones with different
histories. ROCS passes that much too on the three fixtures it is run over,
now that every search builds its own overlay -- it did not while one was
reused per clone -- though OEShape promises no bit identity, so those
fixtures measure the property rather than guarantee it. The whole-graph
half of the check has never run for it, because these paths refuse it before
it starts. They still refuse it, now for want of evidence rather than against
it; cluster a ROCS matrix from `pdist()` instead. A native comparison that
changes a row's neighbor count between the passes raises `RuntimeError` rather
than returning a wrong graph, and a non-finite distance raises `RuntimeError`
naming the pair.

**What is refused.** For `butina()` and `dbscan()`, as for
`cluster_report()`'s comparison forms, and judged on the comparison's declared
facts before any pair is scored: a similarity, a non-zero self-distance, or
declared NaNs, always; a measure that violates the triangle inequality, or one
scored on per-pair feature subsets, unless `allow_nonmetric=True`.
`sphere_exclusion()` keeps its own rules, listed under
[Sphere Exclusion](#sphere-exclusion-leader--dise). A ROCS comparison is
refused on these paths, named or prebuilt, and a named one before it is built.
`similarity=True` is refused, because the threshold is a distance. Items that
normalization drops are refused by `butina()` and `dbscan()`, whose results
have no `excluded` field; `sphere_exclusion()` keeps reporting them in
`result.excluded`.

Since 5.19.0 an allocation failure in these three functions raises
`MemoryError` on every path, the matrix path included, where it raised
`RuntimeError`.

On an Apple M3 Max (14 CPUs, 36 GiB of memory),
`benchmarks/streaming_threshold.py` measured Butina over 20,000 molecules at
threshold 0.4519: from a comparison it took 1.54 s with a process peak RSS of
293 MB, and through `pdist()`, which builds a 1.6 GB matrix, 0.68 s with a
process peak RSS of 2.10 GB, so the comparison form took about 2.3 times as
long for about a seventh of the peak memory. At 100,000 molecules Butina from
a comparison took 51.8 s with a process peak RSS of 1.08 GB, and did not build
the 40 GB matrix the matrix form would.

### HDBSCAN and single linkage without a matrix

`hdbscan()` and `agglomerative(..., linkage="single")` also cluster straight
from a comparison, holding no N x N matrix. Their first argument, `items`,
takes the same three forms as `butina()`: a `SymmetricDistanceMatrix` (dense
or memory-mapped), a prebuilt comparison, or a sequence of items with
`comparison=`. `distance_matrix=` remains a keyword alias that accepts only a
matrix.

```python
result = oecluster.hdbscan(mols, comparison="fingerprint", min_cluster_size=5)
result = oecluster.agglomerative(oecluster.FingerprintComparison(mols),
                                 linkage="single", n_clusters=50)
```

Both build a minimum spanning tree with Prim's algorithm. Complete, average
and weighted linkage need a matrix, and `agglomerative()` refuses a
comparison with any of them; what they cost from a matrix is in
[Complete, average and weighted linkage](#complete-average-and-weighted-linkage)
below. What the comparison forms compare and hold
(P = N(N-1)/2 pairs, q = `min_samples` - 1):

| Path | `Compare` calls | Memory beyond the result |
|---|---|---|
| `hdbscan`, `min_samples` >= 2 | exactly P for the core distances, then at most P for the tree | N x q x 8 bytes during the core pass, a few numbers per item after |
| `hdbscan`, `min_samples` = 1 | exactly P | a few numbers per item |
| single linkage, comparison | exactly P | a few numbers per item |
| single linkage, matrix | none | a few numbers per item, where 5.19.0 held about 12 GB at 20,000 items |

The comparison forms also hold one clone of the comparison per worker thread
(one at a time for a comparison that runs OpenEye code, under an unsafe pool
mode), whose size depends on its family: a fingerprint clone is small, an MCS
clone holds about 10.4 KB per molecule.

**Threads.** For a matrix, or a comparison under a thread-safe memory-pool
mode (see [Concurrency](#concurrency)), `num_threads=0` uses every core for
the core-distance pass and at most 8 threads for the spanning tree. That pass
re-reads every remaining item at every step, so it is bound by memory traffic,
and every step waits for its slowest thread: on a busy machine a smaller
explicit `num_threads` can be faster.

**Exactness.** The result equals the matrix form's over a matrix filled
through the same `Compare`, for every `num_threads` and `chunk_size`,
provided the comparison is repeatable: `Compare(i, j)` must return a
bit-identical value on every call and every clone. The test suite checks
every built-in comparison family except ROCS, in one or two configurations
each, and each returns bit-identical values across calls and across clones.
ROCS passes that check too, on the three fixtures it is run over, now that
every search builds its own overlay -- a measurement, not a guarantee, since
OEShape promises no bit identity. These paths still refuse it, and the
whole-graph half of the evidence cannot be gathered while they do. Against
`pdist()` the agreement is per distance, to about 1e-12, so distances that
close can tie or order differently and change the tree.

**The distance domain.** Every linkage needs finite distances -- since
5.21.0 complete, average and weighted linkage do too, not single linkage
alone -- and HDBSCAN needs finite, non-negative distances whose quotient by
`alpha` is finite. Every pair is read at least once on every path. A
comparison reports a value outside the domain as `RuntimeError` naming the
two items. A distance whose quotient by `alpha` is not finite is a
`RuntimeError` naming `alpha`, from either input. A matrix's non-finite
values never get that far: the metric gate refuses them first with a
`ValueError`, as before, though a negative value in `hdbscan()`'s matrix is
a `RuntimeError` naming the two items.

Single linkage and HDBSCAN report a zero distance as +0.0. Complete, average
and weighted linkage copy the input's zero through unchanged, as in 5.20.0,
so a -0.0 in the matrix can reach `distances`.

**Single linkage at ties.** Since 5.20.0 the matrix form is built from the
same spanning tree, so the two forms always agree. Merge heights and
`distance_threshold` cuts are unchanged from earlier releases, but merges at
a tied height now come in the tree's order, so children and cluster-size
order within a tie level can differ, and an `n_clusters` cut that falls
inside a tie level can return a different, equally valid partition.

Since 5.20.0 an allocation failure in `hdbscan()` or `agglomerative()` raises
`MemoryError` on every path, the matrix path included, where it raised
`RuntimeError`.

**Measured.** `benchmarks/streaming_mst.py` runs each path in its own
process, on an Apple M3 Max (14 CPUs, 36 GiB of memory), over seeded library molecules, with the machine's
1-minute load average recorded before every row. Loads were 6.4 to 7.4
unless stated, so the machine was busy, and no run is a quiet-machine
timing.

- *Memory.* Matrix single linkage's process peak RSS fell from 5.19.0 to
  5.20.0: 4.88 to 0.65 GB at 10,000 molecules with one thread (load 43.2 for
  5.19.0, 6.40 for 5.20.0), 5.85 to 0.65 GB at 10,000 with the default
  threads (43.4, 6.61), 8.91 to 2.09 GB at 20,000 with one thread (44.1,
  7.41), and 12.11 to 2.10 GB at 20,000 with the default threads (41.9,
  6.92). The 5.19.0 figures include the heap algorithm's cluster distances
  and heap. Peak RSS does not depend on load. From a comparison at 20,000
  molecules, single linkage held 0.29 to 0.30 GB (load 6.48 at the default
  threads, 6.92 with one thread) where the matrix path held 2.10 GB.
- *Speed of matrix single linkage, 5.19.0 against 5.20.0.* The clustering
  step alone (the matrix build excluded) took 4.75 s to 0.268 s at 10,000
  with one thread, 3.84 s to 0.131 s at 10,000 with the default threads,
  27.9 s to 1.40 s at 20,000 with one thread, and 22.1 s to 0.588 s at
  20,000 with the default threads: 17.7x, 29.3x, 19.9x and 37.7x. Treat
  these as upper bounds. The 5.19.0 runs were taken at a load of 41.9 to
  44.1 and the 5.20.0 runs at 6.4 to 7.4, so the older runs had far less of
  the machine to themselves. Correcting for core share suggests a speedup
  nearer 6x to 11x; that correction is an estimate, not a measurement.
- *100,000 molecules.* HDBSCAN and single linkage from a comparison, at one
  thread and at the default threads, peaked at 1.04 to 1.07 GB of process
  RSS (loads 7.26, 16.88, 51.70 and 66.90), where the condensed matrix alone
  would need 40.0 GB and is never allocated. These four runs are evidence
  that the size is feasible and what it costs in memory. Their wall times
  were taken under loads above the benchmark's validity limit of 7 and make
  no timing or scaling claim.

### Complete, average and weighted linkage

These three need a matrix. Since 5.21.0 they are built from one condensed
workspace over the clusters still alive, where 5.20.0 held a `2N-1` node
distance table and an all-pairs heap beside it. The dendrogram is unchanged
for a finite, non-negative input: across 20,304 differential cases spanning
fixtures, linkages, cut modes, thread counts and chunk sizes, 18,792 match
the 5.20.0 heap -- kept as the test oracle in
`tests/cpp/agglomerative_oracle.cpp` -- bit for bit in children, merge
heights and cluster sizes, and the remaining 1,512 pin the overflowing
`chunk_size` that 5.20.0 itself got wrong. That identity holds for a given
build and is not a cross-compiler guarantee: average linkage's
`(nl*dl + nr*dr)` can contract to a fused multiply-add, and a build that
contracts differently could differ in the last bit.

**Memory, measured in C++ alone.** A standalone harness built from this
branch calls both paths from one binary, under one compiler and one
allocator, on a Red Hat Enterprise Linux 8.10 server (128 cores, 1.5 TB) at
`num_threads=16`, which is not what a default call resolves to: `0` gives the
merge loop at most 8 threads. A larger explicit value like this one is
honored. Peak RSS
does not depend on machine load, so these figures stand regardless of what
else was running; for the record the 1-minute load was 19.4 to 24.8 against
128 cores. Each cell is the process peak RSS and its multiple of the input
condensed matrix, over a random fixture; all three linkages agree to the
digits shown.

| N | 5.20.0 heap | 5.21.0 row cache | vs 5.20.0 |
|---:|---|---|---:|
| 2,000 | 227 MB, 14.18x matrix | 35 MB, 2.22x | 0.156x |
| 5,000 | 1,403 MB, 14.03x | 204 MB, 2.04x | 0.145x |
| 10,000 | 5,603 MB, 14.01x | 804 MB, 2.01x | 0.144x |
| 20,000 | 22,402 MB, 14.00x | 3,205 MB, 2.00x | 0.143x |

Subtracting the reading taken immediately before the clustering call, where
the input storage is all that is resident, gives what the algorithm itself
allocates: **1.00x the input matrix for the row cache against 13.00x for
the heap**, which is the single working copy the design calls for. Size a
container from the resident totals in the table -- 2.00x against 14.00x --
not from the difference between the two columns.

**Memory, end to end through Python.** `benchmarks/linkage_memory.py` on an
Apple M3 Max (14 CPUs, 36 GiB of memory), each measurement in its own
process. At 10,000 items the process peak RSS falls from 6,137-6,142 MB
(15.35-15.36x the matrix) to 947-950 MB (2.37x). Those are larger than the
C++ figures for the same size -- by about 535 MB on the 5.20.0 side and
about 145 MB on the 5.21.0 side -- and the excess is the interpreter and
numpy (66 MB before any matrix exists), a different allocator, and the
harness's own matrix-build phase. It is not the algorithm. Quote the C++
figures for what the algorithm costs and these for what a Python caller
observes, and do not mix the two.

At 20,000 items the end-to-end peak is 3,496-3,498 MB, 2.19x rather than
2.00x, and the extra is the build phase rather than the clustering. A
staged probe read 66 MB at baseline, 1,680 MB once the condensed numpy
source existed, and 3,496.5 MB while `from_condensed` held the native
storage beside that source -- which is already the high-water mark.
Releasing the source leaves the mark where it is, and clustering then adds
0.3 MB. Building the matrix without a transient second copy of it is
therefore what sets the ceiling for a 5.21.0 caller.

**A memory-mapped input now helps these linkages.** The input is read once,
in index order, into the workspace, after which its pages are clean and the
kernel is free to evict them. 5.20.0's node table and heap were dirty
anonymous memory no matter how the input was stored. No figure is published
for that path: both tables above were measured over dense storage.

**Speed.** On the same Linux server, wall time at 20,000 items falls from
316 / 271 / 248 s to 5.57 / 5.34 / 5.12 s for complete / average /
weighted. Read that as measured under those settings rather than as an
unconditional speedup: both sides ran at `num_threads=16`, and the 5.20.0
oracle's merge loop is serial where the row cache's is not, so part of the
ratio is parallelism rather than algorithm. End to end through Python on
the M3 Max, at 10,000 items, the clustering call falls from 24.93 / 35.20 /
29.55 s to 0.80 / 0.78 / 0.73 s for average / complete / weighted, every
one of those six runs taken at a 1-minute load of 3.07 to 5.26.

**The degenerate class.** The row cache keeps each row's nearest neighbour
and rescans only the rows whose cached partner has just been merged away.
When the distances are largely equal every row names the same cluster, so
each merge invalidates every row and the cost becomes cubic: over an
all-equal matrix an instrumented count of rescanned slots holds at
0.333 x N^3 from N = 200 to 8,000, and being a count rather than a timing
it is immune to machine load.
Measured against 5.20.0 on the real build, with average linkage on the
Apple M3 Max, where below 1.0 the row cache is the faster of the two:

| fixture | N=500 | N=2,000 | N=4,000 |
|---|---:|---:|---:|
| random (control) | 0.127x | 0.069x | 0.032x |
| duplicates | 0.384x | 0.085x | 0.088x |
| blocked, 20 blocks | 0.330x | 0.572x | 0.881x |
| all-equal | 1.98x | 3.23x | 5.31x |

Indicative only: the 1-minute loads behind these rows run from 4.2 to 18.8,
several of them above the benchmark's validity limit of 7. Of the four
fixtures measured, the synthetic all-equal matrix is the only one that
regresses; it does so from a few hundred items up, and the regression grows
with N. A duplicate-heavy library is a different case and stays 2.6x to 11x
faster than 5.20.0 at every size measured.

What drives the cost is how often a merge invalidates the cached nearest
neighbours. Each row remembers its nearest cluster; a merge forces a rescan
of every row whose remembered cluster was one of the two just merged. When
the cluster being built stays the nearest neighbour of most rows, nearly
every row rescans at every step and the total becomes cubic.

No simple property of the distances decides whether that happens. Equal
distances can produce it, which is what the all-equal row above measures --
and note it holds no identical items, only mutually equidistant ones, so
deduplicating identical items does not rule the shape out. But concentration
alone does not produce it: a few tight, well-separated groups share one
inter-group distance across most of the matrix and stay fast, because each
row's nearest neighbour stays inside its own group until only the groups
remain. Nor is a repeated value required: a geometry in which one growing
cluster remains everyone's nearest neighbour has the same effect with
entirely distinct distances. Since no cheap test on the distance
distribution separates these, measure before committing to a large run.

### k-medoids

`k_medoids()` places exactly `n_clusters` centers, each of which is a real
member of the input rather than a synthetic average, and chooses them by
minimizing the sum of every item's distance to its assigned center. It is the
algorithm to reach for when the cluster count is a requirement and the centers
have to be orderable compounds. This section describes the matrix form; since
5.22.0 it also clusters straight from a comparison, which is in
[k-medoids without a matrix](#k-medoids-without-a-matrix) below.

```python
result = oecluster.k_medoids(dm, n_clusters=10)

result.medoids        # (17, 42, ...) one item index per cluster, ascending
result.cost           # sum of each item's distance to its medoid
result.n_iterations   # swap iterations performed
result.converged      # True when no single swap lowers the cost
```

`init` selects the seeding strategy: `"build"` (the default; greedy PAM BUILD),
`"farthest_first"` (deterministic MaxMin from the global medoid, for
spread-out seeds), or `"explicit"` with `initial_medoids`. Passing a non-empty
`initial_medoids` with any other `init` raises, rather than silently deciding
which one you meant. An empty `initial_medoids` raises under every `init`: it
cannot be told apart from never passing the option.

Output is byte-identical across runs, `num_threads` values and `chunk_size`
values; those two options change runtime and memory use but not the result.

`converged` is a real guarantee, not a loop-exit flag: when it is `True`, no
single medoid swap lowers the cost the result reports. That claim is verified
by recomputing each candidate total rather than by trusting the optimizer's
incremental arithmetic (or holds vacuously when `n_clusters` equals the item
count, which returns the identity partition). Reaching `max_iterations` is not
an error -- the partition and its medoids are valid -- but `converged` is then
`False` and no optimality claim is made.

That guarantee is not free. The verification pass recomputes a full objective
for each of the `n_clusters * (n - n_clusters)` candidate swaps, so it costs on
the order of `n^2 * n_clusters` distance lookups and on large inputs can take
longer than the swap phase it verifies. The cheaper incremental check was
rejected deliberately: recomputing from scratch is what makes the comparison
independent of the optimizer's own accumulated arithmetic.

One consequence worth knowing: at a converged solution every medoid
minimizes the distance sum within its own cluster, so
`representative(result.clusters[i], dm, method="medoid")` returns
`result.medoids[i]` whenever that minimum is unique. Where two members of a
cluster tie on within-cluster distance sum, both are minimizers and the two
functions may name different ones; the medoid the result reports is still a
minimizer.

### k-medoids without a matrix

Since 5.22.0 `k_medoids()` also clusters straight from a comparison, holding
no N x N matrix. Its first argument, `items`, takes the same three forms as
`butina()`: a `SymmetricDistanceMatrix` (dense or memory-mapped), a prebuilt
comparison, or a sequence of items with `comparison=`. `distance_matrix=`
remains a keyword alias that accepts only a matrix, so `k_medoids(dm, ...)`
and `k_medoids(distance_matrix=dm, ...)` behave as before.

```python
result = oecluster.k_medoids(mols, comparison="fingerprint", n_clusters=20)
result = oecluster.k_medoids(oecluster.FingerprintComparison(mols),
                             n_clusters=20, init="farthest_first")
```

**Exactness.** The result equals the matrix form's over a matrix filled
through the same `Compare`, for every `num_threads` and `chunk_size`,
provided the comparison is repeatable: the test suite checks the two forms
bitwise on labels, medoids, cost and iteration count. ROCS is refused here as
on the other comparison paths. Its scores stopped depending on clone history
on the fixtures that measure it, once every search began building its own
overlay, but the refusal stands until the whole-graph evidence exists;
cluster a ROCS matrix from `pdist()` instead. Against `pdist()`, whose
batched kernels agree with `Compare` only to about 1e-12, a cost that close
to a tie can be decided differently.

**What it costs: passes, not exactness.** A converged run makes
`init passes + (iterations + 1) + n_clusters` passes over every pair, each of
`N * (N - 1)` comparisons, plus `N * n_clusters` for the one-off medoid
column fill. `init="build"` spends `n_clusters` passes initializing where
`init="farthest_first"` spends one, and the trailing `n_clusters` passes are
the verification that makes `converged` a guarantee. The matrix form reads
each of those pairs from storage instead, which is why streaming is slower in
time and far smaller in memory -- it is not a speedup, and it is not meant to
be one.

**Memory, measured.** `benchmarks/kmedoids_streaming.py` at
`--n-clusters 20`, one subprocess per cell, on an Apple M3 Max (14 CPUs,
36 GiB of memory) over seeded library molecules. Both paths returned the same
cost, the same iteration count and the same medoids in all six pairs. Peak
RSS does not depend on machine load, so these figures stand as measured; each
row is a single measurement.

| Items | `init` | Streamed peak RSS | Matrix peak RSS | Ratio | Condensed matrix |
| ---: | --- | ---: | ---: | ---: | ---: |
| 2,000 | `build` | 125 MB | 141 MB | 1.13x | 16 MB |
| 2,000 | `farthest_first` | 125 MB | 143 MB | 1.15x | 16 MB |
| 5,000 | `build` | 155 MB | 267 MB | 1.72x | 100 MB |
| 5,000 | `farthest_first` | 154 MB | 267 MB | 1.73x | 100 MB |
| 10,000 | `build` | 198 MB | 651 MB | 3.28x | 400 MB |
| 10,000 | `farthest_first` | 203 MB | 645 MB | 3.17x | 400 MB |

That ratio is a *process* ratio, not a data-structure ratio, and it
understates the difference. Both paths carry about 110 MB of interpreter,
oecluster and OpenEye plus an n-dependent cost of building the molecules
(about 88 MB at 10,000 items) that is already spent before clustering starts.
What the clustering call itself adds is 0.0 to 4.6 MB streamed against 2.4 to
52.7 MB from a matrix, and the structure the streamed path keeps in place of
the matrix is a medoid column cache of `N * n_clusters * 8` bytes: 1.6 MB at
10,000 items and `n_clusters=20`, against the condensed matrix's 400 MB. Both
paths build that cache, so it sits beside the matrix on the matrix form and in
place of it when streaming: a matrix run holds `N * n_clusters * 8` bytes more
than it did before 5.22.0, 16 MB at 100,000 items with `n_clusters=20`, which
is 0.04% of the condensed matrix at that size.

**Speed.** Across that grid a streamed run took 11.3x to 24.2x the matrix
path's clustering time, narrowing as the item count grows. Both sides were
timed in one window at a 1-minute load average of 12.1 to 30.2, against the
benchmark's validity limit of 7, so the ratio is indicative and neither
side's absolute time is published. A streamed fingerprint comparison costs
roughly 20 to 25 times a matrix read.

**What a pass costs.** A single-threaded in-kernel `Compare` on a 2048-bit
fingerprint was measured at **0.0356 microseconds**, flat to within 2% over a
4x range of item count. Multiplying a comparison count by that rate gives
*comparison work*, which is not elapsed time: the default chunking spreads a
pass over several workers, so a run finishes in a fraction of its work
figure.

| Case | Comparisons | Comparison work | Predicted wall time, default chunking |
| --- | ---: | ---: | ---: |
| 10,000 items, `n_clusters=20`, `init="build"` | 4.1e9 | about 2.4 minutes | about 1 minute (work / 2.44) |
| 45,000 items, `n_clusters=20`, `init="farthest_first"` | 4.5e10 | about 26 minutes | about 2.4 minutes (work / 10.99) |
| 45,000 items, `n_clusters=20`, `init="build"` | 8.3e10 | about 49 minutes | about 4.5 minutes (work / 10.99) |

Read the third column as work and the fourth as a prediction. **No figure in
this table is a measured wall clock.** The fourth column divides the work by
the parallelism the default `chunk_size` delivers at that size (below); that
model reproduces every row of the measured grid to within 3.3% and the
10,000-item row to 0.7%, which is why it is quoted, but it remains a model.
At 45,000 items the work figure is about 11x the predicted elapsed time, so
"49 minutes" describes the work and not the clock. These three are also
*floors* -- the initializer, the column fill, the final scan that finds no
improving swap and ends the loop (the `+ 1` in the formula above), and the
verification pass, which costs `n_clusters` passes of its own rather than
one -- and a real run adds a pass per swap iteration on top. With
`init="build"` that floor is `2 * n_clusters + 1` passes: `n_clusters` to
initialize, one to scan and `n_clusters` to verify.

So: exact streaming PAM is a tens-of-minutes-of-*work* operation at the sizes
this feature exists for, which the default chunking is predicted to run in
single-digit minutes of wall time at 45,000 items.

**`max_comparisons`.** It bounds that work, counting one pass over every pair
as `N * (N - 1)`. `None` applies the native default of 300,000,000,000, which
is about 2.97 hours of single-threaded comparison work at the measured rate.
That rate is a property of the comparison, not of k-medoids: a SiteHopper
`Compare` costs around 0.9 s, where the same count is geological, so a caller
whose comparison is far dearer or far cheaper should set a value rather than
inherit this one. `max_comparisons` is refused with a matrix, which leaves no
pair to score.

The passes no run can avoid -- the initializer, the column fill, one scan
for a swap and one verification pass, which is exactly what a run whose
starting medoids are already optimal spends -- are priced before any pair is
scored, and a call that
cannot afford them is refused with a `ValueError` that prices both the
initializer asked for and, under `init="build"`, the farthest-first floor
beside it:

```
k_medoids needs at least 409997900000 pair comparisons before any swap, over
the max_comparisons limit of 300000000000. init=farthest_first would need
219999800000 instead, which fits within this limit. Raise max_comparisons, or
cluster a matrix from pdist() instead
```

That is the default budget at 100,000 items with `n_clusters=20`, where the
floors are 4.1e11 for `build` and 2.2e11 for `farthest_first`.
`init="farthest_first"` is the lever the message names: it spends one
initializing pass against BUILD's `n_clusters`, so the floors are
`n_clusters + 2` passes against `2 * n_clusters + 1`, and switching therefore
saves under half however large `n_clusters` grows -- the scan and the
verification pass underneath are what neither initializer can shed. A budget
exactly at the floor is enough for a run whose starting medoids are already
optimal to converge.

Within the budget the swap loop stops between passes once it is spent, which
reads as `converged=False` with `n_iterations` *below* `max_iterations`; the
iteration cap gives `converged=False` with `n_iterations` equal to it. Either
way the partition and its medoids are valid and no optimality claim is made.

The bound is a brake, not a hard ceiling: it is accurate to within an
additive `O(n_clusters * N)`, the per-pass row bookkeeping each initializer
does being left unpriced. That remainder is 0.045% of a pass at 45,000 items
with `n_clusters=20` and cannot grow into a multiple of the limit. The medoid
column refreshed after each swap the loop tries, about `N` comparisons
against the `N * (N - 1)` pass that found the swap, is unpriced too. A caller
who needs a guarantee rather than a brake should leave that slack when
choosing a value.

**`chunk_size` is the tuning lever.** `effective_chunk_size()` is
`min(chunk_size, N)`, so the default `chunk_size=4096` divides a pass into
`ceil(N / 4096)` work units. The binding quantity is the largest unit rather
than their number, because a short tail unit finishes early while one worker
carries a full 4096: the parallelism a pass achieves is about
`N / max(unit size)`, which is 1.00x at 2,000 items, 1.22x at 5,000, 2.44x at
10,000, 10.99x at 45,000, and saturates at the core count of a 14-core
machine at 57,344 items. The whole measured grid sits in the worst part of
that curve, so it understates how well a large run parallelizes.

Set `chunk_size = ceil(N / num_threads)` to use the machine. The gain depends
entirely on where the default leaves you: at 2,000 items, where the default
runs a pass serially, a 14-unit chunk measured 6.4x the default's
single-threaded per-comparison rate on a loaded 14-core machine, while at
10,000 items the default already delivers 2.44x and the same tuning buys
roughly 2.6x more. This behaviour is not new and not specific to streaming --
`effective_chunk_size()` is unchanged and the matrix path has always chunked
the same way -- but it costs more here, because a streamed pass is bound by
`Compare` calls where a matrix pass reads memory.

**Non-finite distances.** A streamed run checks each distance as it scores
it and raises `RuntimeError` naming the two items, where the matrix form
relies on the metric gate having refused a non-finite matrix with a
`ValueError` before the native call. That divergence is not new in 5.22.0:
the streamed MST paths of 5.20.0 report a non-finite distance the same way,
because a path with no stored matrix for the gate to scan has to check what it
scores. 5.21.0 extended the same named-pair `RuntimeError` to complete,
average and weighted linkage, but those are matrix-only paths and that change
was a C++ one: Python refuses a comparison for them outright, and the metric
gate still catches a non-finite matrix with a `ValueError` first, so a Python
caller does not see the named-pair error there.

### Murcko scaffolds

`murcko()` is the one clustering entry point that partitions on chemical
structure rather than on distance, so it takes molecules directly. Two molecules
share a cluster exactly when their Bemis-Murcko scaffolds canonicalize to the
same SMILES.

```python
result = oecluster.murcko(mols)

result.scaffolds          # ('c1ccccc1', 'c1ccccc1', '', ...) one per molecule
result.cluster_scaffolds  # ('c1ccccc1', 'c1ccncc1') sorted, indexed by label
result.labels             # -1 for a molecule with no ring system
```

`scaffold="generic"` reduces each framework to its topology -- every heavy atom
carbon, every bond single -- so scaffolds differing only in element or bond
order collapse together.

`murcko_scaffolds()` returns the same per-molecule strings without clustering,
which is what closes the loop with the functions that consume a scaffold
annotation:

```python
scaffolds = oecluster.murcko_scaffolds(mols)
dm = oecluster.pdist(mols, "fingerprint", metric="tanimoto")
clustering = oecluster.butina(dm, threshold=0.35)
agreement = oecluster.scaffold_agreement(clustering.labels, scaffolds)
```

`scaffolds` is per-item and in input order, so it is also what the
representative functions take as `scaffold_labels`:

```python
index = oecluster.representative(clustering.clusters[0], dm,
                                 method="weighted_medoid",
                                 scaffold_labels=scaffolds)
```

Molecules are taken as given: there is no salt stripping and no largest-component
selection. This matters less than it sounds, because an acyclic counter-ion has
no ring system and so contributes no scaffold region -- a hydrochloride, a
sodium salt and a mesylate all give the same scaffold as the free base. Only a
counter-ion that carries its own ring, such as a tosylate, adds a `.`-joined
component that will not match the free base. Stereochemistry is dropped and
explicit hydrogens are suppressed, so scaffold identity does not depend on how a
molecule was read, and hydrogen counts and formal charges are recomputed on the
atoms a sidechain cut touched, so diphenyl sulfone, diphenyl sulfoxide and
diphenyl sulfide share one framework scaffold. Only the cut atoms: a charged
ring atom whose bonds all survive keeps its charge, so an N-methylpyridinium
reduces to pyridine while a pyridinium stays a pyridinium.

### BitBirch Variants

`bitbirch()` incrementally inserts binary fingerprints into a Birch-style tree
and merges leaf subclusters. Two specialized strategies build on it:

`bitbirch_recluster()` runs a two-stage pass. The first stage fits the
fingerprints at `initial_threshold`, then re-clusters the leaf summaries at
`second_threshold` with an optional `second_tolerance` penalty:

```python
result = oecluster.bitbirch_recluster(
    fingerprints,
    initial_threshold=0.65,
    second_threshold=0.7,
    branching_factor=50,
    mode="strict_parity",
)
```

`bitbirch_refine()` fits a tree and then applies refinement passes. Enable
`redistribute_largest_cluster` to redistribute the largest cluster, or set
`reassign_top_clusters` (a count of two or more) to reassign members of the
top-K largest clusters against cluster centroids:

```python
result = oecluster.bitbirch_refine(
    fingerprints,
    threshold=0.65,
    branching_factor=50,
    redistribute_largest_cluster=True,
    reassign_top_clusters=3,
)
```

All three return a `BitBirchResult` with `labels`, `clusters`, `centroids`, and
`cluster_sizes`, and every cluster in it has at least one member. At that last
point `bitbirch_refine()` departs from the Python reference, in two passes that
can empty a leaf subcluster. Its prune pass can empty one, which the reference
reports as an empty cluster and `bitbirch_refine()` drops. Its reassignment
pass empties one whenever a selected centroid is the nearest centroid of none
of the pooled members, and that one is dropped too. The reference does not
empty the starved centroid's subcluster. It writes the centroids that won
members into the first selected subclusters in order and leaves the rest as
they were, so with `s` starved centroids its last `s` selected subclusters
keep their members -- members it has already placed in another cluster --
unless they were empty to begin with, which `redistribute_largest_cluster`
can arrange. Neither duplicate fingerprints nor near-identical centroids are
needed to starve a centroid: a tie goes to the lower centroid index, so equal
centroids starve the later one, but so does any centroid no member prefers --
an all-zero majority centroid, which scores zero against every fingerprint
that has a bit set, is the measured case. The member lists are ordered by
member count, largest first, so a dropped one is trailing and no label moves.

The `mode` parameter accepts `"strict_parity"` (exact
reference-implementation parity for the fit) or `"fast"` (partition-merge
parallelism with deterministic output). Fast mode applies to `bitbirch()` and
`bitbirch_recluster()`; `bitbirch_refine()` always runs in strict parity
because its prune/reassign passes are order-sensitive, so its `mode` argument is
accepted for API symmetry but does not change behavior.

## Representatives

Representatives are cluster members chosen to summarize a cluster. They are
distinct from BitBirch centroid fingerprints, which are synthetic summaries and
may not correspond to a real molecule.

`representative()` returns the single best member index, `rank_representatives()`
returns a ranked list of `ClusterRepresentative` objects, and
`select_representatives()` returns more than one.

```python
medoid = oecluster.representative(cluster, dm, method="medoid")
minimax = oecluster.representative(cluster, dm, method="minimax")

ranked = oecluster.rank_representatives(cluster, dm, method="medoid")
best = ranked[0]
print(best.member, best.metrics.cluster_radius)

selected = oecluster.select_representatives(
    cluster, dm, k=3, method="medoid", selection="diversity",
)
```

The supported `method` values are `"medoid"`, `"minimax"`,
`"highest_neighborhood"`, and `"weighted_medoid"`. The
`"highest_neighborhood"` method requires a `threshold`. The weighted medoid
biases centrality by project metadata:

```python
ranked = oecluster.rank_representatives(
    cluster,
    dm,
    method="weighted_medoid",
    alpha=1.0,
    beta=0.5,
    gamma=0.4,
    liability_penalties=liabilities,
    priority_scores=priorities,
    scaffold_labels=scaffolds,
)
```

`select_representatives()` takes `selection="score"` (top-K by representative
score) or `selection="diversity"` (spread across the cluster). Each
`ClusterRepresentative` carries a `RepresentativeMetrics` object exposing
`mean_distance_to_cluster`, `max_distance_to_cluster`,
`neighbor_fraction_at_threshold`, `cluster_radius`, `cluster_diameter`,
`silhouette_like_score`, `scaffold_purity`, `representative_rank`, and related
quality fields.

## Cluster Quality Reports

`cluster_report()` computes a method-agnostic scorecard for any clustering
result, and `compare_reports()` aligns two or more scorecards side by side:

```python
butina_result = oecluster.butina(dm, threshold=0.35)
dbscan_result = oecluster.dbscan(dm, eps=0.35, min_samples=5)

butina_report = oecluster.cluster_report(butina_result, dm)
dbscan_report = oecluster.cluster_report(dbscan_result, dm)

print(butina_report)
print(oecluster.compare_reports(butina_report, dbscan_report))
```

Distances are Tanimoto/Jaccard (`distance = 1 - similarity`), so smaller means
more similar. Choose a threshold preset to match the use case, or override the
individual thresholds:

```python
report = oecluster.cluster_report(butina_result, dm, preset="tight")

report = oecluster.cluster_report(
    butina_result,
    dm,
    coverage_thresholds=[0.2, 0.3],
    boundary_threshold=0.25,
)
```

The presets are `"tight"`, `"default"`, and `"diversity"`. Metrics that are
undefined for a given clustering (for example separation metrics when there is
only one cluster) are reported as `NaN`. `num_noise` (HDBSCAN-style unclustered
points, label `-1`) and `num_singletons` (size-1 clusters) are always reported
separately; `treat_noise_as_singletons=True` (the default) folds noise into the
singleton interpretation. The report requires complete pairwise distances
(dense or memory-mapped storage); a sparse (`cutoff`) matrix raises.

### Scoring without a matrix

`cluster_report()` also scores a comparison directly, holding no N x N
matrix. Its second argument, `items`, takes three forms:

- a complete `SymmetricDistanceMatrix`, as before;
- a prebuilt comparison such as `FingerprintComparison(mols)`;
- a sequence of items with `comparison=` naming a comparison, whose options
  go in the remaining keyword arguments.

```python
report = oecluster.cluster_report(result, mols, comparison="fingerprint")

comparison = oecluster.FingerprintComparison(mols)
report = oecluster.cluster_report(result, comparison, num_threads=8)
```

`distance_matrix=` is a keyword alias for `items` that accepts only a
`SymmetricDistanceMatrix`; passing both raises `TypeError`. A matrix or a
prebuilt comparison already fixes the distances, so `comparison=` or any
keyword `cluster_report()` does not take beside one is a `TypeError` too,
which is how a misspelled keyword is caught.

The comparison forms are exact. Each pair is read through the same
unordered-pair seam `pdist()` fills through, never as a self-pair, and the
report is identical, field for field, to the matrix form over a matrix
holding those same values. For every comparison but `"rocs"` that seam is
`Compare(min(i, j), max(i, j))`, as before; `"rocs"` scores both orientations
and keeps the better overlay. `"rocs"` has no bulk `pdist` kernel, so for it
the comparison form and a `pdist()` matrix of the same molecules agree
exactly, where before 5.25.0 they were two different numbers.
Medians are exact: a distribution small enough to hold is
stored and sorted, a larger one is found by radix selection that rereads
its pairs, so memory stays O(N) per worker while a large cluster's pairs
are compared more than once: with `compute_per_cluster_records=True`, each
pair of a cluster above 2^20 pairs is compared about eight times. Median
selection rereads only within-cluster pairs, and the cross-cluster pass is
made once; the later stages that measure to representatives or medoids,
coverage among them, read some pairs again. One
exception holds on every path: a zero median is reported as `+0.0` even
where the input held `-0.0`.

Against `pdist()` of the same items the agreement is approximate rather
than exact wherever `pdist` takes a bulk kernel instead of scoring pair by
pair: it computes its fingerprint distances by a different
route, so individual distances agree with `Compare` only to about 1e-12.
That is a per-distance agreement, not a guarantee on the report: any
thresholded count, and any field derived from an argmin (medoids,
representatives, nearest cluster, the CH and DB indices), can differ when
inputs sit within that margin of a threshold or a tie.

`chunk_size` (default 4096) is the number of pairwise distances in one
unit of work. It must be an integer of at least 1 and is checked on every
path, but only the comparison forms use it, and no result depends on it.

The comparison forms refuse what the matrix form refuses, judged on the
comparison's declared facts before any pair is scored:

- a similarity, a measure whose self-distance is not zero, or one that
  declares it can produce NaN, with the same messages as
  [`maxmin_select()`](#diversity-selection);
- a measure that violates the triangle inequality, or one scored on a
  per-pair feature subset (`missing='ignore'`), unless
  `allow_nonmetric=True`, worded as the matrix gate's messages but naming
  the comparison;
- `compute_pair_rank_indices=True`, with `ValueError` "cluster_report cannot compute pair-rank indices from a
  comparison; pass a SymmetricDistanceMatrix or set
  compute_pair_rank_indices=False". Those two indices rank all pairs at
  once, which no O(N) path can do;
- items that normalizing drops or expands, for example a molecule with no
  descriptors. Labels are positional, so a dropped item would shift every
  label after it. For a dropped item the `ValueError` names the item and
  the reason, and is raised before the comparison is built; an expansion
  is refused with the item counts;
- a result and a comparison of different sizes.

Python refuses pair-rank indices before it builds the comparison, so that
a costly comparison is never built just to be refused; the C++ overload
checks the comparison's facts first. Both raise before any distance is
read.

A non-finite value the comparison did not declare is caught as the pair
is scored, with the engine's `RuntimeError`, not the matrix gate's
"non-finite entries" message. Only scored pairs are checked: the matrix
gate scans every stored pair, so a non-finite value on a pair no metric
reads (a pair between two noise points, say) is
refused on the matrix path and never seen on the comparison path. No
field depends on such a pair, so the comparison result is still the
right one. When several pairs are bad, the report names the earliest in
row order whatever `num_threads` is.

`cluster_report()` refuses any result carrying an empty cluster, with a
`RuntimeError` reading `Cluster must contain at least one member`;
`isim_report()` refuses it the same way and with the same message, since it
reuses `cluster_report()`'s native partition checks. `bitbirch_refine()` used
to hit that refusal by returning the leaf subcluster its prune pass emptied as
an empty member list; it now drops that subcluster. It also used to hit the
neighbouring `sample N appears in clusters A and B` refusal, from the
reassignment pass leaving a trailing selected subcluster holding members it
had already placed elsewhere, which happened when more selected centroids won
no members than there were already-empty selected subclusters; each centroid
now writes back to its own subcluster, and a starved centroid's subcluster is
emptied and dropped.

### Internal validity indices

Seven internal cluster-validity indices sit alongside the original scorecard
fields. Five of them are always computed:

| Metric | Direction | What it reports |
|--------|-----------|-----------------|
| `calinski_harabasz_medoid` | higher is better | Between-cluster scatter divided by within-cluster scatter, each scaled by its degrees of freedom. `NaN` when there are fewer than two clusters, when every cluster is a singleton, or when the within-cluster scatter is zero. |
| `davies_bouldin_medoid` | lower is better | Mean over clusters of the worst ratio of two clusters' spreads to the distance between their centers. `NaN` when there are fewer than two clusters, and infinite when two centers coincide, which is reported rather than divided by. |
| `dunn_mean_separation_mean_diameter` | higher is better | Smallest mean between-cluster distance over the largest mean within-cluster distance. Averaging both terms makes it far less outlier-sensitive than `dunn_index`, which takes the extreme of each. |
| `dunn_medoid_separation_medoid_spread` | higher is better | Smallest medoid-to-medoid distance over the largest medoid spread, the spread being twice a cluster's mean medoid-to-member distance, averaged over all `n_k` members and so counting the medoid's own zero. This field ignores `representative_method` and always uses the true medoid, so a report requested with `representative_method="minimax"` still reports medoid-based values here. |
| `point_biserial` | higher is better | Correlation between the pairwise distances and the within-versus-between split. Positive means between-cluster pairs are the more distant ones. The sign convention is stated because published sources differ on it. |

> Two of these five are **medoid-substituted** indices. The published
> Calinski-Harabasz and Davies-Bouldin definitions use centroids, which do not
> exist for a distance matrix, so each cluster's medoid stands in for its
> centroid. Calinski-Harabasz also has a grand-mean term, and the global medoid
> stands in for that; Davies-Bouldin has no such term. The values are therefore
> not comparable with published figures or with scikit-learn's. Both ignore
> `representative_method` and always use the true medoid, so a report requested
> with `representative_method="minimax"` still reports medoid-based values here.

The remaining two of the seven are read off the ranked pairwise distances and
are computed only when `compute_pair_rank_indices=True`:

| Metric | Direction | What it reports |
|--------|-----------|-----------------|
| `c_index` | lower is better | Where the within-cluster distance sum falls between the smallest and largest sums the same number of pairs could have taken. Zero is perfect. `NaN` when there are no within-pairs, no between-pairs, or no spread between those two bounds. |
| `baker_hubert_gamma` | higher is better | Rank correlation over couples of one within-pair and one between-pair: the concordant count minus the discordant, over their total. Ranges from -1 to 1. `NaN` when no couple is either. |

### Optional report stages

Two options, both off by default, turn on the report's optional stages:

```python
report = oecluster.cluster_report(
    butina_result,
    dm,
    compute_pair_rank_indices=True,
    compute_per_cluster_records=True,
)
```

`compute_pair_rank_indices` is off by default because it is the one optional
stage whose pair-scaled cost grows with all `Nc` clustered points rather than
with the largest single cluster. The two sorted arrays it reads hold every
pairwise distance among those points, `Nc * (Nc - 1) / 2` doubles in total,
which is roughly 400 MB at `Nc = 10,000` and 10 GB at `Nc = 50,000` -- and
both are built only under the flag. Without it no path holds a pair-sized
array: `median_intra_distance` is taken by an exact selector whose state is
fixed size. A failed allocation raises
`MemoryError`. One option covers both indices rather than two because they come
off the same sorted arrays; once those are paid for, the second index is nearly
free.

`compute_per_cluster_records` populates `report.records`, one `ClusterRecord`
per cluster in member-list order. Each record carries the cluster's `label`,
`size`, `representative`, `mean_intra_distance`, `median_intra_distance`,
`radius`, `diameter`, `mean_representative_distance`, `nearest_cluster`,
`nearest_cluster_distance`, `silhouette` and `boundary_violations`. A record's
`boundary_violations` counts pairs *involving* that cluster, so summing the
column gives twice the scorecard's `boundary_violations`, which counts each
pair once. `ClusterRecord` is a `typing.NamedTuple`, so
`pandas.DataFrame(report.records)` works without a conversion step; pandas is
not a dependency. A cluster with at most 2**20 pairs has its median taken from
a buffer of its distances; a larger cluster's median is selected by
re-walking its pairs, so the stage buffers at most 2**20 doubles (8 MB) on
every path. Under `compute_pair_rank_indices`, which already holds every
pair, each cluster is buffered whole.

`report.noise_coverage_at` restricts the coverage curve to the noise points,
parallel to `coverage_thresholds` in the same way `coverage_at` is. Its length
always matches `coverage_at`: the threshold count when the clustering has at
least one cluster, and empty when it has none. Every entry is `NaN` when the
clustering has no noise, rather than 0.0, which would read as "no noise point is
covered" instead of "there is nothing to cover".

### Asked-for versus undefined

`report.requested` is a `ClusterReportRequested` naming the two optional
computations the caller asked for, `pair_rank_indices` and
`per_cluster_records`. It records the request and not the outcome, which is what
makes a `NaN` readable: `False` means nobody asked, and `True` with `NaN` means
asked and undefined.

`compare_reports(...).to_table()` applies the same distinction to its cells. A
cell is `None` when that report never asked the question -- an opt-in metric it
did not request, a threshold it did not use, or a threshold it does carry but
answered nothing at, as when the clustering has no clusters and both coverage
curves come back empty -- while `nan` keeps its single meaning of asked and
undefined. `__repr__` renders `None` as `--`. A caller reading cells as floats
must test for `None` before doing arithmetic on them.

## Approximate Reports From Fingerprints

`isim()` and `isim_report()` score binary fingerprints directly, without a
materialized pairwise distance matrix, rather than `cluster_report()`'s
O(N^2). `isim()` is linear in the number of fingerprints; `isim_report()`'s
default core is too, and its optional centroid stage
(`compute_centroid_indices=True`) adds O(N K + K^2) time for K clusters --
see Cost below.

### isim()

```python
oecluster.isim(fingerprints, *, metric="tanimoto")
```

iSIM is the union-weighted Tanimoto similarity of a batch of binary
fingerprints: every pair's intersection popcount is summed, every pair's union
popcount is summed, and the similarity is the first sum over the second. That
is exact for the quantity it computes, but it is **not** the mean of the
`N * (N - 1) / 2` individual pairwise Tanimoto similarities -- summing
intersections and unions before dividing weighs each pair by the size of its
union, so it is not interchangeable with an average over per-pair values. It
is `NaN` for fewer than two fingerprints and `1.0` when every fingerprint in
the batch is all-zero (the zero-union rule), and both the popcounts and the
accumulation run in a single linear pass over the batch, so the whole call is
O(N words + sum of popcounts).

### isim_report()

```python
def isim_report(result, fingerprints, *, metric="tanimoto", preset="default",
                coverage_thresholds=None, treat_noise_as_singletons=True,
                compute_centroid_indices=False,
                compute_per_cluster_records=False, num_threads=0):
```

`isim_report()` is `cluster_report()`'s fingerprint-native counterpart: a
clustering-quality scorecard built from an `oefp.OEFPBatch` instead of a
`SymmetricDistanceMatrix`, so it never materializes an O(N^2) matrix.

```python
import oecluster

result = oecluster.bitbirch(fps, threshold=0.65)
report = oecluster.isim_report(result, fps, compute_centroid_indices=True)
print(report.isim_intra_distance, report.isim_silhouette)
```

`preset` and `coverage_thresholds` seed `report.coverage_thresholds` exactly
as they do for `cluster_report()`. `compute_per_cluster_records=True` fills
`report.records`, one `ISimClusterRecord` per cluster in member-list order
(`label`, `size`, `medoid`, `isim_intra_distance`, `isim_separation`,
`radius`, `mean_medoid_distance`, `isim_silhouette`, `nearest_cluster`,
`nearest_cluster_similarity`). `num_threads` (0 means hardware concurrency) is
capped at the cluster count.

### What each field means

`ISimReport`'s fields fall into three provenance groups:

- **Exact profile fields** -- `num_samples`, `num_clusters`, `num_noise`,
  `num_singletons`, `noise_fraction`, `singleton_fraction`,
  `largest_cluster_fraction`, `cluster_size_median`, `cluster_size_p90`,
  `size_gini`, `size_entropy` -- are computed from cluster sizes alone, the
  same way and with the same meanings as `cluster_report()`'s identically
  named fields.
- **`isim_*` ratios** -- `isim_intra_distance`, `isim_inter_distance`, and the
  per-record `isim_intra_distance` and `isim_separation` -- are `1 -` an iSIM
  ratio (summed intersections over summed unions), not a mean of per-pair
  Tanimoto distances. The centroid stage adds `isim_silhouette` (scalar and
  per-record) and the per-record `nearest_cluster`/`nearest_cluster_similarity`
  to this group.
- **Exact given the iSIM medoids** -- `median_radius`,
  `median_medoid_member_distance`, `calinski_harabasz_medoid`, and the
  per-record `medoid`, `radius`, `mean_medoid_distance` -- are computed exactly
  once each cluster's iSIM medoid is chosen. The centroid stage adds
  `davies_bouldin_medoid`, `dunn_medoid_separation_medoid_spread`,
  `coverage_at` and `noise_coverage_at` to this group.

`compute_centroid_indices=True` runs the O(N K) centroid stage described under
Cost below; it is what fills `isim_silhouette`, the per-record
`nearest_cluster`/`nearest_cluster_similarity`, `davies_bouldin_medoid`,
`dunn_medoid_separation_medoid_spread`, `coverage_at` and `noise_coverage_at`.
Without it those scalars read `NaN`, the two coverage tuples are empty, and
`report.requested.centroid_indices` is `False` -- the same asked-versus-undefined
convention `cluster_report()` uses, carried by `ISimReportRequested`.

Noise (label `-1`) is excluded from `K`, every medoid, every `isim_*` and
medoid-relative field, and `records`, exactly as `cluster_report()` excludes
it. `treat_noise_as_singletons` (default `True`) affects only
`singleton_fraction`: as in `cluster_report()`, `singleton_fraction` is the
fraction of *clusters* that are singletons, not of samples, and under the flag
each noise point is folded into both the singleton count and the cluster
count. `coverage_at` and `noise_coverage_at` are the exception to the
noise-exclusion rule: they score every sample, noise included, against the
cluster medoids.

### Accuracy

iSIM values are union-weighted, exact for that quantity, and have no tight
bound to the mean pairwise Tanimoto similarity -- use `cluster_report()` when
an exact mean-pairwise value is what is needed. The iSIM medoid can differ
from the true (mean-distance-minimizing) medoid, so each cluster's
`mean_medoid_distance` is at least `cluster_report()`'s exact
`mean_representative_distance` for the same cluster, up to the roughly 1e-12
last-bit agreement between a popcount Tanimoto and `Compare()`.
`nearest_cluster` is the cluster with the highest iSIM cluster-to-cluster
similarity, not `cluster_report()`'s single-linkage nearest cluster. Reach for
`cluster_report()` instead of `isim_report()` whenever an exact value is
required, or when the field needed is one of those listed as "not provided"
in the field map below.

### Cost

The core stage is O(N words + sum of popcounts + K bits) -- still linear in N
since K <= N: one linear pass over the fingerprint batch, plus a per-cluster
bit-count scan and buffer reset. The centroid stage
(`compute_centroid_indices=True`) adds
O(sum of popcounts x K + K^2 words + N K words) time, for K clusters, plus a
`K * bits * 4` byte column store for the per-cluster bit counts -- about 8 MB
at K = 1000 clusters and 2048-bit fingerprints. `num_threads` (0 means
hardware concurrency) is capped at the cluster count, so a report over a
handful of clusters does not oversubscribe.

### Field map

| `cluster_report` field | `isim_report` counterpart |
|---|---|
| `num_samples`, `num_clusters`, `num_noise`, `num_singletons`, `noise_fraction`, `singleton_fraction`, `largest_cluster_fraction`, `cluster_size_median`, `cluster_size_p90`, `size_gini`, `size_entropy` | Same name |
| `mean_intra_distance` | `isim_intra_distance` (iSIM) |
| `median_radius`, `median_medoid_member_distance`, `calinski_harabasz_medoid`, `davies_bouldin_medoid`, `dunn_medoid_separation_medoid_spread`, `coverage_at`, `noise_coverage_at` | Same name, relative to the iSIM medoid |
| `silhouette` | `isim_silhouette` |
| `median_intra_distance`, `p95_diameter`, `boundary_violations`, `dunn_index`, `dunn_mean_separation_mean_diameter`, `point_biserial`, `c_index`, `baker_hubert_gamma`, `representative_redundancy` | Not provided |

### Which exception you get

`isim()` checks, in order: `fingerprints` must be an `oefp.OEFPBatch`
(`TypeError`), then `metric` must be `"tanimoto"` (`ValueError`).

`isim_report()` checks, in order: `result` must be a `ClusteringResult`
(`TypeError`); `fingerprints` must be an `oefp.OEFPBatch` (`TypeError`);
`metric` must be `"tanimoto"` (`ValueError`); `preset` must resolve
(`ValueError`, same as `cluster_report()`); each `coverage_thresholds` entry
must be non-NaN and non-negative (`ValueError`); `treat_noise_as_singletons`,
`compute_centroid_indices` and `compute_per_cluster_records`, checked in that
order, must each be `bool` or `numpy.bool_` (`TypeError` -- truthiness is
refused because a string such as `"no"` would silently switch the O(N K)
stage on); `num_threads` must be an integer (`TypeError` for a float, string
or `None`) and non-negative (`ValueError`); and `result` and `fingerprints`
must cover the same number of samples (`ValueError` naming both counts).

Those Python checks are a convenience layer in front of the native ones,
which run as a backstop: `metric` other than `"tanimoto"`, a non-empty batch
of zero-width fingerprints, fingerprints of 2^31 or more bits, and a batch of
2^32 or more fingerprints all raise `std::invalid_argument`; `isim_report()`
additionally raises
`std::invalid_argument` for a NaN coverage threshold (a negative one is
accepted, same as `cluster_report()`) and reuses `cluster_report()`'s native
rules and exception types for a label count or cluster membership that does
not match the batch. Every native refusal surfaces in Python as
`RuntimeError`, regardless of which `std::invalid_argument` or
`std::out_of_range` it started as. An allocation failure is the exception: a
`std::bad_alloc` or `std::length_error` out of `isim()` or `isim_report()`
surfaces as `MemoryError`, the same mapping `cluster_report()` uses (see
[Optional report stages](#optional-report-stages)). The centroid stage's
K * bits * 4-byte column store is the allocation most likely to fail.

## Parameter Selection

`select_parameter()` chooses a clustering parameter from data. It runs one
algorithm over an explicit grid of one keyword, scores every partition with
the scorecards above, and returns the scored table plus the winner under a
named validity index. `ClusteringSpec` is the reusable description of
"which algorithm, with which fixed options" that it runs; later workflow
features (stability resampling, consensus) build on the same object.

```python
import oecluster

matrix = oecluster.load_distance_matrix("distances.npz")
spec = oecluster.ClusteringSpec("butina", num_threads=4)
selection = oecluster.select_parameter(
    spec, matrix, "threshold", [0.2, 0.3, 0.4, 0.5, 0.6],
    criterion="silhouette", min_clusters=2,
    max_clusters=matrix.num_samples // 2)
print(selection)                   # the scored table, winner marked
best = selection.winner            # a SweepRow, or None if no row qualified
if best is None:
    raise SystemExit("no threshold satisfied the bounds")
best.value, best.result, best.report
```

### `ClusteringSpec`

`ClusteringSpec(algorithm, **options)` names a clustering entry point and
the keyword options it is run with. `algorithm` is one of the roster names
`butina`, `dbscan`, `hdbscan`, `agglomerative`, `k_medoids`, `bitbirch`,
`bitbirch_recluster`, `bitbirch_refine`, `sphere_exclusion`,
`jarvis_patrick`, `leiden`, `murcko` (matched case-insensitively), the
corresponding function object, or any callable that returns a
`ClusteringResult`. A roster function maps back to its name, so
`ClusteringSpec(oecluster.butina).name == "butina"`; a foreign callable
keeps its `__name__` (or its type's name when it has none). The spec is
unbound from the input: `spec.run(items, **overrides)` calls
`algorithm(items, **{**options, **overrides})` and returns the result,
raising `TypeError` if the callable returned something else (`knn_graph`
returns a graph, for instance). `spec.name`, `spec.algorithm` and
`spec.options` (a read-only mapping) are what a later serialization needs.
Specs compare equal on the same algorithm object and equal options, and
are not hashable. Construction raises `ValueError` for a string that is
not a roster name, and `TypeError` for an `algorithm` that is neither a
string nor callable.

The options are not validated at construction; the algorithm validates
them when it runs, exactly as a direct call would.

### `select_parameter()`

```python
oecluster.select_parameter(algorithm, items, parameter, values, *,
                           criterion=None, max_noise_fraction=None,
                           min_clusters=None, max_clusters=None,
                           report_options=None)
```

- `algorithm`: a `ClusteringSpec`, a roster name, or a callable (the last
  two mean a spec with no fixed options).
- `items`: a `SymmetricDistanceMatrix` with dense or memory-mapped storage,
  a prebuilt comparison such as `FingerprintComparison(mols)`, or an
  `oefp.OEFPBatch`. Passed to the algorithm and to the scorer untouched.
- `parameter`: the keyword to sweep. Every roster parameter can be passed
  as a keyword, including `butina`'s `threshold` and `dbscan`'s `eps`.
- `values`: the grid, any non-empty iterable (not a string), run in order.
  Duplicates are allowed; the earlier one wins a tie.
- `criterion`: a validity index from the table below; `None` means
  `silhouette`, or `isim_silhouette` for fingerprints.
- `max_noise_fraction`, `min_clusters`, `max_clusters`: bounds a partition
  must satisfy to be eligible; `None` means unconstrained.
- `report_options`: a mapping forwarded verbatim to `cluster_report()` or
  `isim_report()` (`preset`, `coverage_thresholds`, `num_threads`, and so
  on). The caller's mapping is never mutated.

The scorer follows the input: a matrix or a prebuilt comparison scores
through `cluster_report()`, a fingerprint batch through `isim_report()`. A
raw item sequence is refused: it would name the comparison twice, once for
the algorithm and once for the scorer, with nothing keeping the two the
same, so wrap it in a prebuilt comparison, which both calls then read. A
sparse matrix is refused before anything runs, because `cluster_report()`
needs complete distances; so are a `CrossDistanceMatrix` and a `KNNGraph`.

Grid points run one after another in the caller's order; each native call
still uses its own thread pool, so `num_threads` in the spec and in
`report_options` is where the parallelism lives. Every result and report
is kept on its row. A `ClusteringResult` holds its labels and its member
tuples, roughly 50 to 100 bytes per item, so a million items over twenty
grid values retain about 1 to 2 GB; BitBirch rows also keep their centroid
batch.

### Criteria

| Criterion | Direction | Produced by |
| --- | --- | --- |
| `silhouette` | higher is better | `cluster_report` |
| `isim_silhouette` | higher | `isim_report` (centroid stage) |
| `dunn_index` | higher | `cluster_report` |
| `dunn_mean_separation_mean_diameter` | higher | `cluster_report` |
| `dunn_medoid_separation_medoid_spread` | higher | both (centroid stage on `isim_report`) |
| `calinski_harabasz_medoid` | higher | both |
| `point_biserial` | higher | `cluster_report` |
| `baker_hubert_gamma` | higher | `cluster_report` (pair-rank stage) |
| `davies_bouldin_medoid` | lower is better | both (centroid stage on `isim_report`) |
| `c_index` | lower | `cluster_report` (pair-rank stage) |

Only these fields can be a criterion. The profile metrics (counts,
fractions, size statistics, intra distances, radius, diameter) have no
direction of their own and are refused with a `ValueError` listing the
table; they shape the search through the bounds instead. A criterion the
scorer does not produce (`dunn_index` over fingerprints) is refused the
same way.

A criterion behind an optional stage switches that stage on. `c_index`
and `baker_hubert_gamma` set `compute_pair_rank_indices=True`, which
sorts every pairwise distance and allocates quadratically (see
[Optional report stages](#optional-report-stages)); because
`cluster_report()` does not build that array from a comparison, these two
need a `SymmetricDistanceMatrix` and are refused with a prebuilt comparison
before anything runs. The three `isim_report` fields set
`compute_centroid_indices=True`, which adds O(N K) time and a
`K * bits * 4` byte column store, so the fingerprint default is not
linear; `calinski_harabasz_medoid` is the linear-time choice there. If
`report_options` names the flag and sets it false, the call raises
`ValueError` rather than returning a table of NaN; a flag that is not a
`bool` is a `TypeError` before anything runs, as the scorers themselves
refuse truthiness.

**Degenerate partitions.** A validity index can still be flattered by a
degenerate partition. With every clustered point its own cluster, each
medoid scatter is zero, so `davies_bouldin_medoid` reads 0.0, its optimum,
on both scorers; the silhouette term of a singleton is 0.0 by convention;
`calinski_harabasz_medoid`, `dunn_index` and the pair-rank indices are
NaN. With one cluster every index is NaN. Set `min_clusters=2` and a
`max_clusters` below the sample count whenever the grid can reach either
end; the examples here do.

### Bounds and ranking

Each row is checked, in this order, against
`noise_fraction <= max_noise_fraction`, `num_clusters >= min_clusters` and
`num_clusters <= max_clusters` (noise excluded from the count, as the
scorecards define it). The first violated bound is recorded on the row as
text, for example `num_clusters 1 < min_clusters 2`, and the row is
ineligible; its result and report are kept.

Among eligible rows the winner has the best score in the criterion's
direction. NaN scores never win; infinities are defined values and rank by
direction (`davies_bouldin_medoid` reports positive infinity for
coincident medoids, its worst value). Equal scores keep the caller's grid
order. When no eligible row has a non-NaN score, `winner` and
`winner_index` are `None` and the table is still returned.

### `ParameterSelection` and `SweepRow`

`select_parameter()` returns a read-only `ParameterSelection`:

- `spec`, `parameter`, `criterion`: what was run.
- `rows`: a tuple of `SweepRow`, one per grid value in grid order. Each is
  a `NamedTuple` of `value`, `result` (the `ClusteringResult`), `report`
  (`ClusterReport` or `ISimReport`), `score` (the criterion as a float,
  NaN when undefined), `eligible` and `rejection` (the violated bound, or
  `None`).
- `winner`, `winner_index`: the winning row and its index, or `None`.
- `columns` and `to_table()`: the column names
  `(parameter, criterion, "num_clusters", "noise_fraction", "eligible",
  "rejection")` and a list of matching tuples, the `compare_reports()`
  convention.

`repr(selection)` prints the header, the four leading columns, a `*` on
the winner's line and `rejected: <reason>` on ineligible lines. The rows
keep every report, so a table can be re-ranked under any other field
those reports already carry without rerunning anything.

### Errors

Argument validation runs before the first clustering: `TypeError` for a
non-string `parameter`, a string or non-iterable `values`, a non-mapping
`report_options`, a non-string `criterion`, a stage flag in
`report_options` that is not a `bool`, a `bool`, a non-numeric noise
cap, a non-integer cluster bound, or an unsupported `items` kind;
`ValueError` for an empty `parameter` or grid, a bound out of range
(`max_noise_fraction` outside [0, 1] or NaN, a cluster bound below 1,
`min_clusters > max_clusters`), a sparse matrix, or a criterion that is not
in the table, not produced by the scorer, or unavailable for the input.

Nothing is wrapped during the sweep. A grid value the algorithm refuses
raises that function's own exception, and a partition the scorer refuses
raises the scorer's. `bitbirch_refine` used to reach that second case by
returning an empty cluster and no longer does; the clean way to reach it now
is a foreign clusterer that returns one, which both scorecards reject with
`RuntimeError`. A degenerate partition is not an error; it becomes a row with
a NaN score or a rejected row.

### Fingerprints

```python
import oecluster
import oefp

batch = oefp.OEFPBatch.from_fingerprints(fingerprints)
selection = oecluster.select_parameter(
    "bitbirch", batch, "threshold", [0.5, 0.6, 0.7, 0.8],
    min_clusters=2, max_clusters=len(fingerprints) // 2)
if selection.winner is not None:
    print(selection.winner.value)
```

The default criterion here is `isim_silhouette`, which runs the O(N K)
centroid stage on every grid point; pass
`criterion="calinski_harabasz_medoid"` to stay linear.

## Cluster Stability

`cluster_stability()` tells you which clusters survive perturbation of the
data. It reruns a `ClusteringSpec` on repeated subsamples of the items,
matches every cluster of a reference partition to its best counterpart in
each resample by Jaccard overlap, and reports Hennig's clusterboot
statistics per cluster, plus one adjusted Rand index per resample for the
partition as a whole.

```python
import oecluster

matrix = oecluster.load_distance_matrix("distances.npz")
spec = oecluster.ClusteringSpec("butina", threshold=0.3)
stability = oecluster.cluster_stability(spec, matrix, resamples=100,
                                        fraction=0.5, seed=0)
print(stability)                     # one line per reference cluster
for record in stability.records:
    if record.dissolved > 0.5:
        print(f"cluster {record.label} ({record.size} members) is unstable")
```

### Subsets with `take`

`take(items, indices, *, num_threads=0)` is the row-subset primitive the
resampling rests on, and it is public because other workflows need it too.
`items` is a `SymmetricDistanceMatrix` or an `oefp.OEFPBatch`; `indices` is
any sequence or array of item positions, in any order, and the result follows
that order. Positions must be integers after `numpy.asarray` (a float,
boolean or string array is refused with `TypeError`, never coerced), one
dimensional, distinct, in range and non-empty (`ValueError`).

For a matrix the result is a new `SymmetricDistanceMatrix` over the selected
items: dense and memory-mapped sources produce `DenseStorage`, a sparse
source produces `SparseStorage` with the same cutoff and only its stored
pairs. `comparison_name`, `params` and the sliced `labels` carry over, and
so do the facts that describe the comparison (`is_distance`, `zero_self`,
`triangle`). The data-dependent facts follow the data: a permutation of
every item excluded nothing and inherits every fact (so `fraction=1` cannot
slip a proven violation past the metric gate); a proper subset of a dense or
memory-mapped source whose triangle probe had run is probed again on the
subset with the `from_condensed` defaults (because the probe draws the same
100000 triples from a smaller matrix, a subset is sampled more densely than
its source was: a resample can surface a violation the full-matrix probe
missed, and the subset then claims exactly what a fresh `from_condensed` of
the same data would; `allow_nonmetric=True` on the spec's options remains the
override), while a sparse subset inherits the probe fields unchanged; a source
stamped NaN-present is re-measured on the subset: it becomes complete when
every NaN was excluded, except that a descriptor matrix computed with
`missing="ignore"` (or one that records no policy) becomes subset-scored,
because its remaining pairs were scored on per-pair feature subsets; complete
and subset-scored integrity are inherited. For a batch the result is a new
`oefp.OEFPBatch` with the source's fingerprint spec and the selected rows.

`num_threads` applies to the dense and memory-mapped gather (0 selects the
hardware concurrency); the sparse and fingerprint gathers are single passes.
A dense subset of `m` items allocates `4 m (m - 1)` bytes, so a large
fraction of a huge memory-mapped matrix needs that much RAM for the subset.
As with every call that releases the GIL, do not mutate the matrix's storage
or the batch from another thread while `take` runs; see
[Concurrency](#concurrency).

### Resampling

```python
oecluster.cluster_stability(algorithm, items, *, resamples=100, fraction=0.5,
                            seed=0, reference=None, noise="singletons",
                            keep_partitions=True, num_threads=0)
```

- `algorithm` is a `ClusteringSpec`, a roster name, or a callable; a name or
  callable is wrapped as `ClusteringSpec(algorithm)` with no fixed options.
- `items` is a `SymmetricDistanceMatrix` (any storage kind the spec's
  algorithm accepts) or an `oefp.OEFPBatch`, with at least two items.
- Each of the `resamples` draws keeps `m = max(2, round(fraction * N))`
  items without replacement (`fraction` in `(0, 1]`, default half, the
  clusterboot `subset` scheme): a duplicate item would be a coincident point
  that biases exactly the distances and neighbour counts these algorithms
  decide by. The draw is `numpy.random.default_rng(seed)` followed by
  `numpy.sort(rng.choice(N, m, replace=False))` per resample, so for an
  integer `seed` the subsets depend only on `(seed, N, fraction, resamples)`;
  `seed=None` draws fresh entropy and records `None`.
- `reference` is the `ClusteringResult` over all `items` to score; `None`
  runs the spec once on the full input. A supplied reference is never rerun.
- `noise` is forwarded to `partition_agreement()` for the per-resample
  agreement only (`"singletons"`, `"grouped"` or `"excluded"`); it is
  validated there on the first resample.
- `keep_partitions` retains each resample's positions and labels, two
  `intp` arrays per resample.
- `num_threads` is passed to `take`; the spec's algorithm threads through
  its own options.

### Scoring

For every non-noise reference cluster `C` and every resample, the members of
`C` that were drawn form `C'`. If `C'` is empty the cluster was not evaluated
in that resample and its entry is NaN. Otherwise the entry is the best
Jaccard overlap `max |C' ∩ D| / |C' ∪ D|` over the resample's non-noise
clusters `D`; members of `C'` that the resample labelled noise belong to no
`D` and count against the overlap through the union, and a resample with no
cluster at all scores 0.0. Noise is therefore never a cluster in the
matching, whatever `noise` says; that argument shapes only the agreement
call. Per cluster, over the resamples it was evaluated in:

| Field | Meaning |
|---|---|
| `mean_jaccard` | mean best Jaccard |
| `dissolved` | fraction of resamples with best Jaccard below 0.5 |
| `recovered` | fraction of resamples with best Jaccard above 0.75 |
| `evaluated` | number of resamples the cluster had a member in |

The thresholds are Hennig's and are fixed. All three statistics are NaN for
a cluster that was never evaluated. `mean_jaccard` on the result is the
unweighted mean over the evaluated clusters, on purpose: a size-weighted
figure is dominated by the largest cluster and hides the small clusters
resampling exists to expose; the records carry the sizes for anyone wanting
a weighted figure. `agreement` holds one adjusted Rand index per resample
between the reference restricted to the subset and the resample's partition,
NaN where `partition_agreement()` leaves it undefined (fewer than two
samples survive `noise="excluded"`), and `mean_agreement` averages the
defined entries.

The matching costs O(m log m) per resample with O(m + K + K') workspace: only
the observed contingency cells are formed, never a K x K' table, so a
partition of many singletons costs no more than any other. Labels are
re-encoded densely per resample, so a callable returning labels such as
`2**40` is scored without allocating by label value.

`fraction=1` selects every item on every resample. With a roster algorithm
that is deterministic for its options and a reference produced by that same
spec, every resample reproduces the reference (Jaccard 1.0 everywhere,
agreement 1.0); with a supplied reference from elsewhere, a stochastic
algorithm or a foreign callable it measures how far the spec's own
partitions sit from that reference.

### The result

`ClusterStability` is read-only (assignment raises `AttributeError`):

| Attribute | Content |
|---|---|
| `spec`, `reference` | the spec that was resampled and the partition that was scored |
| `records` | tuple of `ClusterStabilityRecord(label, size, mean_jaccard, dissolved, recovered, evaluated)` in ascending label order |
| `jaccard` | read-only `(K, R)` float64 array, NaN where a cluster was absent |
| `mean_jaccard` | unweighted mean over evaluated records, NaN if none |
| `agreement`, `mean_agreement` | per-resample adjusted Rand indices and their mean over defined entries |
| `resamples`, `fraction`, `seed` | the arguments as resolved |
| `indices`, `labels` | tuples of `R` `intp` arrays, or `None` under `keep_partitions=False` |
| `columns`, `to_table()` | `("label", "size", "mean_jaccard", "dissolved", "recovered", "evaluated")` and a fresh list of matching tuples |

`repr` prints a header with the spec, resample count, fraction, mean Jaccard
and mean agreement, then one aligned line per record. A reference with no
non-noise cluster yields no records and a `(0, R)` Jaccard array; the
agreement is still computed. A resample on which the spec raises propagates
that exception; a callable returning a partition of the wrong size, returning the reference
result object itself again, relabelling the reference while resampling, or
returning labels that are not one-dimensional raises `ValueError` naming the
resample where one is involved.

### Memory

Peak extra memory during the loop is one `m`-item subset (`4 m (m - 1)`
bytes for a dense matrix, or the sub-batch) plus the current resample's
`ClusteringResult` (50 to 100 bytes per sampled item) plus the O(m + K + K')
scoring workspace, plus an `intp` row map over the full reference (8 bytes per item) held for
the loop's duration, plus, while a gather runs, an 8-byte-per-item position
map for a sparse source and a temporary copy of the selected fingerprint rows
for a batch (roughly doubling the sub-batch during its construction), plus what is retained across resamples: the `K x R`
float64 Jaccard array and the `R` agreements always, and under
`keep_partitions=True` two `intp` arrays per resample, 16 bytes per sampled
item per resample (about 800 MB for 100 resamples at half of a million
items). `keep_partitions=False` retains only `reference`, `records`,
`jaccard`, `agreement` and the scalars.

Over fingerprints the same call runs BitBirch on sub-batches:

```python
import oecluster
import oefp

batch = oefp.OEFPBatch.from_fingerprints(fingerprints)
spec = oecluster.ClusteringSpec("bitbirch", threshold=0.65)
stability = oecluster.cluster_stability(spec, batch, resamples=50, seed=0)
unstable = [r.label for r in stability.records if r.recovered < 0.5]
```

## Consensus Clustering

`consensus()` turns an ensemble of partitions into one partition. It counts
how often each pair of items was placed in the same cluster, divides by how
often the pair was observed together, and reads a partition off the
resulting co-association distances. The ensemble is whatever the other
workflow features produce.

```python
import oecluster

matrix = oecluster.load_distance_matrix("distances.npz")
spec = oecluster.ClusteringSpec("butina", threshold=0.3)
stability = oecluster.cluster_stability(spec, matrix, resamples=100, seed=0)

agreed = oecluster.consensus(stability)
print(agreed)                      # one line per consensus cluster
for record in agreed.records:
    if record.cluster_consensus < 0.6:
        print(f"cluster {record.label} rests on thin evidence")
```

### The ensemble

`ensemble` is one of three things:

- a `ClusterStability` whose `keep_partitions` was true, contributing one
  member per resample. Its reference partition is not a member: it was not
  drawn from the same process, and including it would weight one full-data
  run against every subsample.
- a `ParameterSelection`, contributing every row's `result` in grid order,
  ineligible rows included. A row is a partition the sweep produced; the
  bounds that made it ineligible decide which row wins, not whether the
  partition is evidence.
- a sequence whose elements are each a `ClusteringResult` over all `N`
  items or a `(positions, labels)` tuple describing a partial member.

`num_items` is inferred from the first full member or from a stability
reference. It is required when every member is partial, because positions
alone do not bound the item count, and when you pass it as well it must
agree with what the ensemble implies.

Positions must be distinct and in range; their order does not matter,
because only the set of observed items and the grouping among them is read.
Labels must be a one-dimensional integer array of the member's length, and
any negative label is noise.

### The co-association matrix

For each pair, `d(i, j) = 1 - co(i, j) / obs(i, j)`, where `co` counts the
members that placed both items in one cluster and `obs` the members that
observed both. An item a member labelled noise was still observed: the
member saw it and placed it in no cluster, which is evidence against
co-clustering rather than an absence of evidence. A pair no member observed
together has no evidence either way, is given distance 1.0, and is counted
in `result.unobserved_pairs`.

`result.matrix` is an ordinary `SymmetricDistanceMatrix`, so everything that
takes one takes it: `cluster_report`, the representative selectors, another
clustering run. It is a `DenseStorage` by default and an `MMapStorage` when
`output=` names a file, as `pdist` does. Its facts record `is_distance` and
`zero_self` as true and leave `triangle` unknown, with the usual triangle
probe.

What the probe finds depends on the ensemble. An ensemble of full partitions
always gives a metric: co-clustering is transitive within a member, and every
pair divides by the same member count. Members that observe different items
divide by different counts and can violate the inequality, and a
`ClusterStability`'s members are partial by construction — so the matrix from
the example above is the case that can be non-metric. When the probe does find
a violation, a consumer that assumes a metric refuses the matrix until it is
told otherwise:

```python
report = oecluster.cluster_report(agreed, agreed.matrix, allow_nonmetric=True)
```

`matrix.metric_probe` reports what the probe saw, and it reads one way only.
`"violations_found"` is conclusive: the matrix is definitely not a metric, and
`cluster_report` and the other metric-assuming consumers will refuse it.
`"no_violations_found"` is not a certification. The probe samples a bounded
number of triples — 100,000 — rather than enumerating all `O(N^3)` of them, so
a violation confined to a few triples can hide, and a matrix that is provably
non-metric can still pass both the probe and the gate. A partial-member
ensemble that co-clusters only a handful of pairs is exactly that shape: with
`d(0, 1) = d(1, 2) = 0` and the unobserved `d(0, 2) = 1.0`, the one violating
triple is almost never drawn out of a thousand items. Treat the probe as a
cheap way to catch the common case, not as a proof of metricity; if a
downstream result must not depend on the triangle inequality, decide that from
how the ensemble was built rather than from the probe.

### Extracting the partition

By default every pair whose co-association is at least `threshold` (0.5) is
merged, and the connected components are the clusters. This needs no cluster
count, costs only `O(N)` beyond the matrix, and reads a memory-mapped matrix
front to back once. An item that merges with nothing is a cluster of one,
not noise.

The comparison runs in the distance domain, against `1 - threshold`, so a
pair whose support is exactly the threshold merges. Supports an ensemble of
`R` members can produce are separated by at least `1 / R^2`, far above the
resolution of a double, so the boundary is unambiguous for any ensemble up
to about a million members. Perturbing the threshold itself by one
representable step is a different matter and is not guaranteed to change
anything.

Single-link extraction can chain: a strand of moderately supported pairs
joins two groups that mostly disagree. That shows up in the output, as a low
`cluster_consensus` for the merged cluster and low `item_consensus` for the
bridging items, and `threshold` and `method` are the levers.

`method=` replaces the default with any clustering spec, roster name or
callable that accepts a distance matrix, which is the classical
evidence-accumulation form:

```python
spec = oecluster.ClusteringSpec("agglomerative", n_clusters=4,
                                linkage="average")
agreed = oecluster.consensus(stability, method=spec)
```

A custom method is handed the consensus matrix itself, not a copy, because
copying it would cost `O(N^2)` on every call and defeat the memory-mapped
`output=` path this feature exists to support at scale. A spec's entry point
must therefore treat the matrix as read-only: writing through
`matrix.condensed` from inside a method contaminates the retained matrix
and every statistic computed after it, so `item_consensus` and each record's
`cluster_consensus` describe the mutated matrix rather than the ensemble,
while `num_partitions` and `unobserved_pairs`, computed before extraction,
still describe the original. Writing through `result.matrix.condensed`
after the call instead leaves the matrix disagreeing with statistics
already computed from it.

`threshold` and `method` are mutually exclusive. The roster entries that
take fingerprints or molecules (`bitbirch`, `bitbirch_recluster`,
`bitbirch_refine`, `murcko`) cannot read a distance matrix and are
refused. If the matrix probed a
triangle violation, an entry point that insists on a metric needs
`allow_nonmetric=True` among the spec's options; `k_medoids` needs nothing,
since PAM never appeals to the triangle inequality.

### What the result reports

`ConsensusResult` is a `ClusteringResult`, so `labels` and `clusters` behave
as they do everywhere else. Its labels are canonical, `0..K-1` with `-1` for
noise, whichever extraction produced them: the package's own consumers
require it, and a spec's original label values are not retained.
The result's properties cannot be rebound and `item_consensus` refuses
in-place writes, but `labels` and the matrix are writable like any
`ClusteringResult`, and writing to them leaves `clusters`, `records` and
`agreement` describing the previous partition.

| Attribute | Content |
|---|---|
| `matrix` | the consensus `SymmetricDistanceMatrix` |
| `threshold`, `spec` | whichever extraction ran; the other is `None` |
| `num_partitions` | number of members |
| `unobserved_pairs` | pairs no member observed together |
| `records` | one `ConsensusRecord(label, size, cluster_consensus)` per cluster |
| `item_consensus` | read-only array, each item's mean co-association with its own cluster |
| `agreement`, `mean_agreement` | one adjusted Rand index per member, and the mean over the defined ones |
| `columns`, `to_table()` | the record fields and a fresh list of tuples |

`item_consensus` and each record's `cluster_consensus` are Monti's consensus
statistics. An item that travels with its cluster in every member scores 1.0;
an item merged in over a thin bridge scores near the threshold or below. Both
are NaN for a cluster of one, and `item_consensus` is NaN as well for an item
the extraction left unlabelled, which a `method=` spec that emits noise can
produce. `agreement` compares the consensus with each
member over the items that member observed, and `noise` chooses how
`partition_agreement` treats noise there; it never affects the matrix.

### Memory

The matrix dominates: `4 N (N - 1)` bytes, which is 100 MB at 5000 items and
1.6 GB at 20000, the scale at which `output=` starts to matter. Beside it
the kernel holds one membership bitmask per item (`8 N ceil(R / 64)` bytes)
and the ensemble is copied once into contiguous native vectors (about
`12 R N` bytes for full partitions, plus the Python lists the SWIG vectors
are filled from, which dominate that figure while the call is being built).
Extraction needs `O(N)`.

## Command Line

`oecluster` runs the clustering roster and the three workflow features above
over a distance matrix that was computed somewhere else. There are five
commands. `algorithms` takes no matrix and no algorithm, only an optional
name. `cluster`, `select-parameter` and `stability` each take one matrix file
and one algorithm, named by its roster name with its options as repeated
`--set key=value`:

```bash
oecluster cluster distances.npz --algorithm butina --set threshold=1.5
```

```
╭───────────────────────────────── cluster ──────────────────────────────────╮
│ butina threshold=1.5                                                       │
│ distances.npz  (40 items)                                                  │
╰────────────────────────────────────────────────────────────────────────────╯
┏━━━━━━━━━┳━━━━━━┓
┃ cluster ┃ size ┃
┡━━━━━━━━━╇━━━━━━┩
│ 0       │ 10   │
│ 1       │ 10   │
│ 2       │ 10   │
│ 3       │ 10   │
└─────────┴──────┘
clusters=4 noise=0 (0.0%)
```

`consensus` takes the same pair in bootstrap mode, where `--resamples` is
required as well — it has no default, unlike `stability`'s 100. In
cross-algorithm mode it takes its members as `--member 'NAME;key=value'`
instead, and `--algorithm` and `--set` are refused.

`--help` is the command line's own documentation. Every command carries a
description there and every option its help text, `oecluster algorithms`
prints the roster as the installed version actually has it, and
`oecluster --version` names that version. This section covers what a help line
cannot say.

### Discovering what will run

`oecluster algorithms` lists every roster entry with the input it consumes and
whether that input can be a distance matrix. The four fingerprint and molecule
entries — `bitbirch`, `bitbirch_recluster`, `bitbirch_refine` and `murcko` —
are listed rather than hidden, because a user who knows the name should learn
why it cannot be used here rather than that it does not exist:

```bash
oecluster algorithms
oecluster algorithms butina
```

Naming one eligible algorithm prints the options it accepts through `--set`,
with their types, whether each is required, and the default of each optional
one. The table is derived from the roster signature, so it describes the
installed library rather than a list kept beside it:

```
                  butina
┏━━━━━━━━━━━━┳━━━━━━━┳━━━━━━━━━━┳━━━━━━━━━┓
┃ option     ┃ type  ┃ required ┃ default ┃
┡━━━━━━━━━━━━╇━━━━━━━╇━━━━━━━━━━╇━━━━━━━━━┩
│ threshold  │ float │ required │         │
│ reordering │ bool  │ optional │ False   │
└────────────┴───────┴──────────┴─────────┘
```

The table is the `--set` surface, not the whole signature. `algorithms
k_medoids` lists `init`, `max_iterations` and `n_clusters`; `initial_medoids`
is not on it. These names are left off and are refused by `--set`:
`num_threads` and `allow_nonmetric`, which have their own flags; `chunk_size`;
`comparison`, `similarity`, `distance_matrix`, `max_graph_bytes` and
`max_comparisons`, on the entries that take items; and `initial_medoids`. The
command line always loads a matrix, so those five, which build a comparison,
alias the matrix, or bound the work done against a comparison, do not apply.

Naming an ineligible one prints the reason instead: `murcko takes mols, not a
distance matrix`.

### The four working commands

`cluster` runs one algorithm once and reports the cluster sizes, the cluster
count and the noise fraction, as in the example above.

`select-parameter` sweeps one option over an explicit grid and marks a winner,
which is `select_parameter()` with the grid given as text:

```bash
oecluster select-parameter distances.npz --algorithm butina \
  --parameter threshold --values 0.5,1.0,1.5,2.0 --criterion silhouette
```

```
winner threshold=1.0 (4 evaluated) clusters=4 noise=0 (0.0%)
```

Every comma-separated field is kept and checked by position, so `0.5,,1.5` is
refused rather than quietly evaluated as a two-point grid. `--criterion` picks
the validity index; `--max-noise-fraction`, `--min-clusters` and
`--max-clusters` are the bounds. Both are documented under
[Parameter Selection](#parameter-selection). With no winner the command says
whether no value was eligible or none was scorable, which are opposite
problems:

```
no winner: no eligible threshold value (2 evaluated)
no winner: no scorable threshold value (2 evaluated)
```

`stability` reruns the spec on resampled subsets and reports Hennig's
per-cluster statistics:

```bash
oecluster stability distances.npz --algorithm butina --set threshold=1.5 \
  --resamples 50 --seed 0
```

```
resamples=50 clusters=4 noise=0 (0.0%) mean_jaccard=1.0000 mean_agreement=1.0000
```

`--resamples`, `--fraction` and `--seed` are `cluster_stability()`'s own, and
`--noise` chooses how noise is treated in the agreement call. It governs
`mean_agreement` and nothing else: the Jaccard matching never treats noise as
a cluster.

`consensus` combines an ensemble into one partition, in either of two modes.
Bootstrap mode resamples one algorithm, which is the stability ensemble reused
as evidence:

```bash
oecluster consensus distances.npz --algorithm butina --set threshold=1.5 \
  --resamples 50
```

```
clusters=4 noise=0 (0.0%) partitions=50 mean_agreement=1.0000
```

Cross-algorithm mode runs one or more named members over all the items, one
`--member` each, with that member's options inside its own argument. They need
not be different algorithms — two `butina` members at different thresholds are
a legitimate ensemble, and a single member is accepted and reported as
`partitions=1`:

```bash
oecluster consensus distances.npz \
  --member 'butina;threshold=1.5' \
  --member 'dbscan;eps=1.5;min_samples=3' \
  --member 'k_medoids;n_clusters=4'
```

```
clusters=4 noise=0 (0.0%) partitions=3 mean_agreement=1.0000
```

The two modes are exclusive: `--algorithm` or `--resamples` selects the first,
`--member` the second, and mixing them is refused. Bootstrap mode needs both
of its own — either one alone is refused with `bootstrap mode needs both
--algorithm and --resamples`. `--set` belongs to bootstrap mode and is refused
in the other. The member grammar is deliberately minimal —
no roster option takes a value containing `;` or `=`, so one is refused rather
than escaped.

`--threshold` is the co-association support the default extraction merges at,
and `--mmap PATH` keeps the co-association matrix on disk, which is the
`output=` argument of `consensus()` and the thing to reach for past a few
thousand items. `--mmap` and `--output` must name different files, and so must
either of them and the input; see [Writing results](#writing-results).

### Algorithms and their options

`--set key=value` gives an algorithm's options to `cluster`,
`select-parameter`, `stability` and bootstrap `consensus`; a cross-algorithm
`--member` carries its own inside its argument instead. Either way they reach
the same validation, against the roster and before the matrix is read. An
unknown key is refused with a suggestion rather than arriving as a `TypeError`
from inside the library:

```
butina has no option 'threshhold'; did you mean 'threshold'?
```

Values are coerced to the option's own type, which the registry derives from
the signature and declares where there is no default to derive from. An integer
option refuses a fractional value rather than truncating it, a boolean option
takes only `true` or `false`, and a float option refuses an infinity or a NaN.
A missing required option is named before anything is loaded.

`--threads` and `--allow-nonmetric` are flags of their own rather than `--set`
keys. `--allow-nonmetric` reaches the `cluster_report` scoring behind
`select-parameter` as well as the clustering call, and `--threads` reaches
every resample. Setting either through `--set` is refused pointing at the
flag:

```
set num_threads with --threads, not --set
set allow_nonmetric with --allow-nonmetric, not --set
```

`--threads 0`, the default, auto-detects. An option that takes a sequence —
`k_medoids`'s `initial_medoids` — is not expressible in a `key=value` grammar
and is refused pointing at the Python API.

### Accepted inputs

Three formats are read:

| Input | What is needed |
|---|---|
| `.npz` | the archive alone; it carries whatever labels and facts it was saved with |
| `.npy` | the file plus its JSON sidecar, as `oepdist` writes the pair |
| `.bin` | the same, the raw `double` array plus its sidecar |

A `.npz` was written by the Python API and is used as loaded, because
rebuilding it would discard the orientation evidence the metric gate depends
on. A `.npy` or `.bin` carries nothing, so it is reconstructed from the
sidecar beside it: the sidecar supplies the shape and the provenance, and the
titles when it records any. A missing sidecar is refused rather than guessed
around.

A `.npy` read this way must be one-dimensional. `oepdist` writes a condensed
`pdist` array as 1-D and a cross-distance matrix as 2-D, and it writes the
data file before its sidecar — so an interrupted run can leave a 2-D
cross-distance file beside the previous run's `pdist` sidecar. Flattened, a
2x3 cross matrix holds six values, which is exactly the condensed size of
four items, so every count agrees and the cross-distances would cluster as
four items. The shape is the only thing that disagrees, and it is named in
the refusal:

```
cross.npy holds an array of shape (2, 3), not a one-dimensional condensed
array; oepdist writes a cross-distance matrix as 2-D, so this file and its
pdist sidecar are from different runs
```

A `.bin` cannot be checked this way. It is doubles and nothing else, so a 2x3
cross matrix and a four-item condensed matrix are the same 48 bytes, and a
mismatched pair is indistinguishable from a good one. Keep a `.bin` with the
sidecar written beside it.

`.csv` is not accepted. `oepdist` writes titles unquoted, which a title
containing a comma makes unparseable, writes values at eight significant
digits, and records no provenance at all. Re-run `oepdist` with a `.npy`
output, or save a `.npz` from Python.

A file whose sidecar records that it holds similarities rather than distances
is refused:

```
this file holds similarities, not distances; re-run oepdist without --sim,
or convert it with the Python API
```

A `.npz` is refused on the same evidence read from the archive's own facts:

```
sim.npz holds similarities, not distances: its stored facts record
is_distance false. Rebuild it from distances, or convert it with the Python
API
```

That refusal needs proof. A sidecar that records `similarity: true` is proof;
one that records no similarity flag at all is not, and every `oepdist rocs`
sidecar is in that position, since the ROCS writer records `score` and
`color_ff` and no orientation. An unproven orientation warns on stderr and
proceeds, treating the values as distances, which is the library's own rule:
only a proven similarity refuses.

```
distances.npz: orientation unproven, treating values as distances
```

That warning is not silenced by `--quiet`, which suppresses the terminal
summary on stdout only. A `.npz` built by
`SymmetricDistanceMatrix.from_condensed()` warns too: that constructor stamps
all three capability facts `"unknown"`, because the caller asserting an
orientation is not evidence.

A sidecar that records `similarity: false` is proof the other way, and is
read as such: no warning, and `input.orientation` reads `"true"` in the JSON
output. The producer's record is evidence where a caller's assertion is not,
so the loader stamps the matrix it builds with what the sidecar proved — and
a `.npz` saved from that matrix carries the fact and reloads without a
warning.

Two more refusals land before the clustering rather than after it. A matrix
holding a negative value is not a distance matrix. And two *different* labels
that render as the same id cannot be told apart, so the file is refused:

```
arrays.npz: items 0 and 1 have different labels that both render as '[1.]',
so the id column cannot tell them apart; relabel the matrix through the
Python API
```

Two items genuinely carrying one label are fine, and are meant to be: two
molecules both called `mol1` share an id on purpose and still export two rows.
The rule is about a rendering that loses a distinction, not about a repeated
id.

### Writing results

`--output PATH` writes the result to a file, as CSV or JSON chosen by the
extension; any other extension is refused before the run rather than after it.
The CSV is the command's own table, with no summary row beyond it:

| Command | CSV header |
|---|---|
| `cluster` | `id,label` |
| `select-parameter` | `winner` followed by the scored table's own columns |
| `stability` | `label,size,mean_jaccard,dissolved,recovered,evaluated` |
| `consensus` | `id,label` |

`select-parameter`'s columns follow the criterion that ran, so the header is
`winner,threshold,silhouette,num_clusters,noise_fraction,eligible,rejection`
for the sweep above. Where there is an `id` column it holds the matrix's own
labels, or the item indices when it has none. Every boolean cell is written
lowercase, `true` or `false`, so the `winner` column and the `eligible`
column beside it read the same way.

The JSON adds what a flat table has no room for: the structured results, and
the scalars that describe the run as a whole rather than one row of it. It is
a `schema_version` 1 envelope, the same five keys for every command. A
boolean in it is a JSON boolean. `input.orientation` is not one — it is a
string, because orientation has three states, and it reads `"true"` or
`"unknown"`; a proven similarity never reaches the output, having been
refused at the load. Here in full, from a four-item matrix:

```json
{
  "schema_version": 1,
  "command": "cluster",
  "input": {
    "path": "tiny.npz",
    "num_items": 4,
    "orientation": "unknown"
  },
  "spec": {
    "algorithm": "butina",
    "options": {
      "threshold": 0.5,
      "num_threads": 0
    }
  },
  "result": {
    "labels": [
      1,
      1,
      0,
      0
    ],
    "ids": [
      "m0",
      "m1",
      "m2",
      "m3"
    ],
    "num_clusters": 2,
    "num_noise": 0
  }
}
```

`result` is what differs. `cluster` reports `labels`, `num_clusters` and
`num_noise`, plus `ids` when the matrix carried labels of its own.
`select-parameter` reports `columns`, `rows` and `winner_index`. `stability`
reports `columns`, `rows` and `reference_labels`, plus `mean_agreement` and the
`noise` mode it was computed under. `consensus` reports the `cluster` fields
plus `num_partitions`, `unobserved_pairs`, `threshold`, `mean_agreement`,
`noise`, the per-member `agreement`, `item_consensus` and one `records` entry
per cluster.

`spec` describes what ran, in one of two shapes. `cluster`,
`select-parameter`, `stability` and bootstrap `consensus` write
`{"algorithm": …, "options": {…}}`, and bootstrap `consensus` adds
`"resamples"` to it. Cross-algorithm `consensus` writes
`{"members": [{"algorithm": …, "options": {…}}, …]}` instead, with no
top-level `algorithm` or `options` at all.

Do not read `spec` as the command line. Some run parameters are recorded, some
are not, and which is which varies by command: a `stability` run given
`--resamples 4 --fraction 0.7 --seed 3` writes a document in which none of
those three appears anywhere, while the same `--resamples` under bootstrap
`consensus` lands in `spec`. Check the document for the field you need rather
than assuming the invocation can be recovered from it.

`mean_agreement` and the `noise` mode it was computed under are JSON-only on
purpose. A CSV here is one row per cluster or one row per item, so a trailing
summary row would make every column change meaning on the last line and a
repeated column would restate one scalar on every row. The mode travels beside
the statistic because it is that statistic's unit: the same partitions score
differently under each mode, so the number cannot be compared across runs that
chose differently.

Non-finite values are encoded rather than dropped. In JSON, NaN becomes `null`
and the infinities become the strings `"inf"` and `"-inf"`. The two are kept
apart because collapsing them would erase a real distinction: NaN means
undefined — a cluster of one has no consensus score — while an infinity is a
defined extreme some criteria produce. In a CSV, NaN is an empty field and the
infinities are `inf` and `-inf`.

A value that was simply absent encodes the same way as a NaN: `null` in JSON,
empty in a CSV. A `select-parameter` row reads
`[100.0, null, 1, 0.0, true, null]`, where the first `null` is a NaN
`silhouette` and the second a `rejection` the row never had.

The file is rendered and encoded in full before it is opened, so a value the
encoder cannot write fails before anything is touched. That ordering does not
survive a failure during the write itself: the file is opened `wb`, which
truncates it, so an I/O error part way through leaves a partial file — and if
a previous result was there, destroys it. Write to a fresh path, or to a
temporary one you move into place, if that matters.

Every destination is checked before any work is done. With input `distances.npy`
the obvious `--output distances.json` would truncate exactly the sidecar the run
depends on, and a `--mmap` pointed at the input would overwrite the matrix while
it is mapped; both are refused, as is a destination whose parent directory does
not exist. Two destinations that name one file are refused the same way, decided
by asking the filesystem rather than by comparing the names — on a case-folding
volume `--output r.json --mmap R.JSON` is one file, and on a case-sensitive one
it is two.

### Exit codes and failures

| Code | Meaning |
|---|---|
| 0 | the run succeeded |
| 1 | the loader refused the file, or the run failed inside the library |
| 2 | the invocation was refused, including by one of the library's own gates |

The line between 1 and 2 follows the kind of error raised, not how the problem
reads. A `ValueError` or `TypeError` becomes a usage error and exits 2, which
covers Click's parse errors and the command's own validation — and also the
library's gates, which raise `ValueError`. Everything the loader refuses, and
every other runtime failure, exits 1.

That has one consequence worth knowing before a script branches on it. A
matrix with proven triangle violations, under an algorithm that assumes a
metric, exits **2** rather than 1: the refusal comes from the library's gate,
which raises `ValueError`. Reading it as a usage error is defensible here,
because there is an invocation that works — `--allow-nonmetric`.

Measured against the cases in this section: `.csv` input, a missing file, a
missing sidecar, a sidecar-proven similarity, a `.npz` whose stored facts
record `is_distance` false, a negative value and a label collision exit 1;
an unknown `--set` key, a bad value, a colliding destination and an unflagged
non-metric matrix exit 2.

Both codes print the message in an error panel, word-wrapped to the terminal,
rather than a traceback.

`--traceback`, or `OECLUSTER_CLI_TRACEBACK` set to a non-empty value other than
`0`, shows the original exception instead, with the frame that actually failed
rather than the frame that renamed it.

### Memory

Once a run is under way the figures are the ones given under each feature
above: the command line holds one matrix and hands it to the same functions,
and its own structures — the label, id and consensus lists it builds for the
output — are `O(N)` beside the matrix's `O(N^2)`. The matrix dominates, at
`4 N (N - 1)` bytes dense, and `consensus` builds a second one of that size.
`--mmap` is the lever for the second: past a few thousand items it keeps the
co-association matrix on disk, where `consensus()`'s `output=` puts it.

Loading is the exception. The values exist as a numpy array while the native
storage is being built from them, so the peak while loading is roughly two
matrices rather than one. For a 6000-item matrix — 144 MB of condensed
values — the measured peak increase was 334 MB from a `.npy` and 306 MB from a
`.npz`. Size the job for that peak, not for the resident matrix.

## Partition Agreement

`partition_agreement()` scores two labelings of the same samples against each
other, and `scaffold_agreement()` scores a clustering against a per-sample
scaffold annotation. Neither takes a distance matrix, so comparing two methods
costs nothing beyond the labels they already produced:

```python
butina_result = oecluster.butina(dm, threshold=0.35)
dbscan_result = oecluster.dbscan(dm, eps=0.35, min_samples=5)

agreement = oecluster.partition_agreement(
    butina_result,
    dbscan_result,
    noise="excluded",
    adjusted_mutual_information=True,
)
print(agreement)
print(agreement.adjusted_rand_index, agreement.v_measure)
```

`scaffold_agreement()` takes one scaffold string per sample, in the same order
as the molecules the clustering was built from -- `scaffolds` below is the same
per-molecule list `rank_representatives()` accepts, so it has one entry for
every molecule in `mols`. A length mismatch raises `ValueError`:

```python
print(oecluster.scaffold_agreement(butina_result, scaffolds).completeness)
```

Either function accepts a clustering result, a list or tuple of ints, or a
numpy integer array on each label side. Labels are held natively as 32-bit
signed ints, so one outside that range raises `ValueError` naming the argument
rather than being truncated. Side A is the first argument:
`homogeneity` is `MI / H(a)` and `completeness` is `MI / H(b)`, and swapping
the arguments exchanges that pair, along with `num_clusters_a` and
`num_clusters_b`; every other metric is symmetric, with
`adjusted_mutual_information` symmetric only to within rounding, since a swap
transposes the contingency table and trades the two marginal values inside each
expected-MI term, changing the order those terms evaluate in. For
`scaffold_agreement()` the clustering is side A, so `completeness` is the
scaffold-purity reading -- whether each cluster's members share a single
scaffold -- and `homogeneity` is its transpose, whether each scaffold landed in
a single cluster.

`noise=` takes `"singletons"` (the default; each negatively-labelled sample
becomes its own cluster), `"grouped"` (each side's noise forms one cluster,
which is how scikit-learn reads a -1 label), or `"excluded"` (a sample noisy on
either side is dropped from both, which can make `num_samples` smaller than the
input length). An empty scaffold string is missing data, not a category, and
follows `noise=` exactly as a negative label does.

`adjusted_mutual_information=True` adds the seventh metric. It is opt-in
because the other six come essentially free once the contingency table is
built, while the expected-MI correction pays for a pass of its own: an O(N)
table of log factorials, then a sum over pairs of distinct marginal values --
distinct cluster sizes, not clusters -- each term walking the hypergeometric
support. `agreement.requested` records the request and not the outcome, the
same convention `cluster_report()` uses: `False` means nobody asked, `True`
with `nan` means asked and undefined. An opt-in metric nobody asked for reads
`None` from `to_table()` and `--` from `repr()`, while `nan` keeps its single
meaning of asked and undefined.

AMI's accuracy is limited where its denominator -- the mean entropy
minus the expected mutual information -- approaches zero, which happens when
both partitions are close to all-singleton. Numerator and denominator are then
each a difference of nearly equal sums over N terms, and the quotient loses
significance: two 1.5-million-sample partitions differing by one merged pair
have a true value of zero and report about 0.035. Partitions whose denominator
is order one are unaffected. The limit is inherent to computing the correction
in double precision -- scikit-learn shares it -- rather than a property of this
implementation.

An undefined metric is `nan` rather than a substituted value, which diverges
from scikit-learn on five degenerate inputs. This table is the complete list:

| Case | Fixture | scikit-learn 1.9.1 | OECluster |
| --- | --- | --- | --- |
| Fewer than two surviving samples | `a = b = [0]` | every metric `1.0`, except `fowlkes_mallows = 0.0` | every metric `nan` |
| Side A is one cluster, partitions differ | `[0,0,0,0]` vs `[0,0,1,1]` | `homogeneity = 1.0` | `nan` |
| Side B is one cluster, partitions differ | `[0,0,1,1]` vs `[0,0,0,0]` | `completeness = 1.0` | `nan` |
| One side all singletons, partitions differ | `[0,1,2,3]` vs `[0,0,1,1]` | `fowlkes_mallows = 0.0` | `nan` |
| Both sides all singletons, N >= 2 | `[0,1,2,3]` vs `[3,2,1,0]` | `fowlkes_mallows = 0.0` | `1.0` |

The last row is not a `nan` case: two all-singleton partitions are the same
partition, so the six always-computed metrics are 1.0 -- and
`adjusted_mutual_information` with them if it was asked for.

## SAR Coherence

Three functions ask whether a structure-activity relationship is there at all,
and whether a clustering captured it. `sar_coherence()` decomposes an activity
vector across a labeling you already have. `activity_landscape()` and
`modelability()` take a distance matrix instead of a labeling, so they answer
the question without clustering first:

```python
import math

activity = [...]   # one measurement per molecule, in the matrix's sample order

coherence = oecluster.sar_coherence(butina_result, activity)
print(coherence.eta_squared, coherence.omega_squared)

landscape = oecluster.activity_landscape(
    dm, activity, distance_threshold=0.30, activity_threshold=1.0)
print(landscape.num_cliffs, landscape.cliff_density, landscape.max_sali)

# The nan arm is not optional: nan >= 6.0 is False, so a comprehension
# without it labels every missing measurement "inactive".
classes = ["" if math.isnan(a) else "active" if a >= 6.0 else "inactive"
           for a in activity]
print(oecluster.modelability(dm, classes).modi)
```

All three treat a `nan` activity -- or, for `modelability()`, an empty class
string -- as missing rather than as a value. The sample is dropped, and every
result reports `num_samples`, the length of the input, beside `num_scored`,
how many of those samples entered the metric. For `activity_landscape()` and
`modelability()` that is exactly the count that carried a usable value.
`sar_coherence()` drops whatever `noise=` excludes as well, so under its
`"excluded"` default a gap between the two figures can be noise rather than
missing data: `sar_coherence([-1, 0, 0, 1, 1], [1.0, 2.0, 3.0, 4.0, 5.0])`
reports `num_samples` 5 and `num_scored` 4 with every activity usable. An
undefined metric is `nan`, never a substituted number, on the same convention
`cluster_report()` and `partition_agreement()` follow.

### `sar_coherence()`

`eta_squared` is the fraction of activity variance that falls between clusters
rather than within them, and `omega_squared` is the same quantity with the
variance a random labeling would explain removed. η² rises with the number of
clusters whether or not the clusters mean anything, so ω² is the one to compare
across labelings of different granularity. That comparison only means something
across labelings that score the same samples, and under the `"excluded"` default
two labelings of the same molecules need not: over activities
`[0., 0., 10., 10., 0., 10.]`, the labelings `[0, 0, 1, 1, 0, -1]` and
`[0, 0, 1, 1, -1, 0]` both report `num_scored` 5 and two clusters yet read ω²
1.0 and 0.21875, having scored different fives. Equal `num_scored` does not
establish that two labelings scored the same samples. ω² can go below zero,
which says the labeling explains less than chance would; η² cannot. Read
"chance" there as approximately rather than exactly zero. Two conditions
together lift the chance level: the clusters are mostly singletons, so
`num_scored - num_clusters` is small, and the activity variance is concentrated
in a few samples. Over activities `[1.0] + [0.0] * 99`, a labeling of one
11-member cluster plus 89 singletons has an exact chance expectation of 0.075;
five actives among 95 inactives give 0.014 at the same shape. Neither condition
acts alone -- under balanced clusterings of two, four, ten, twenty and fifty
clusters those same two activities have exact expectations of zero and of
0.0000017 through 0.00016. Distinct values are not the protective property: the
100 distinct activities `[1.0] + [i * 1e-6 for i in range(1, 100)]` reach 0.075
again at the singleton-heavy shape, because what matters is where the variance
sits, not whether the values are tied or discrete. A tight `butina()` threshold
produces just such a singleton-heavy labeling, so on screening data read a
small positive ω² as unresolved rather than as weak signal. Both are
`nan` when fewer than two samples are scored, and both are `nan` when the
scored activities have zero variance -- there is nothing to apportion. ω² has
one further `nan` case of its own: when every scored sample is its own cluster
there are no within-cluster degrees of freedom for the chance correction to
divide by. η² does not share that case. On an all-singleton labeling it reads
1.0 whenever the scored activities vary at all, and `nan` when they do not, the
zero-variance rule above outranking everything else.

`coherence.clusters` is a tuple of `ClusterActivity` rows -- `label`,
`num_scored`, `mean_activity`, `stddev_activity` -- and it feeds
`pandas.DataFrame(coherence.clusters)` directly. There is a row for every
cluster that kept at least one scored sample, and no row for the others: a
cluster whose every member was dropped as noise or as a missing measurement is
absent from the table rather than present with `nan` statistics, and
`num_clusters` counts the rows that are there. A row that is present is not
therefore a row with complete statistics -- `stddev_activity` is `nan` for
every cluster down to one scored member, a spread over one sample not being
defined -- so `dropna()` over this table deletes every cluster with one scored
member, which need not be a cluster with one member, and not the absent ones.
Nor is `label` a key: under `noise="singletons"` each promoted noise point
becomes its own row carrying the negative label it arrived with, and nothing
stops two of those from being equal, so
`sar_coherence([-1, -1, 0, 0], [1.0, 2.0, 3.0, 4.0], noise="singletons")`
returns three rows labelled `[-1, -1, 0]`, where the same call over
`[-1, -2, 0, 0]` returns `[-1, -2, 0]` and repeats nothing. A dict
comprehension keyed by `label` silently keeps the last of any repeat and
reports two clusters where there are three, and `set_index("label").loc[-1]`
hands back a frame rather than the row the caller was reaching for. Position
distinguishes those rows; the label does not. The rows follow the order in
which their labels first appear among the scored samples, not sorted label
order, so a clustering result and a reordering of the same labels can list the
same clusters in different positions. "Among the scored samples" is the
operative part: with labels `[1, 0, 1]` and activities `[nan, 2.0, 3.0]` the
rows come out `[0, 1]`, because the first `1` carries no measurement and so
does not get to claim the first position for its cluster.

The first argument is a clustering result, a list or tuple of ints, or a numpy
integer array, on the same terms as `partition_agreement()`. `noise=` takes the
same three spellings -- `"singletons"`, `"grouped"`, `"excluded"` -- but here
the default is `"excluded"`: noise is not a structural hypothesis, and counting
each noise point as its own cluster inflates η² for a reason that has nothing
to do with the labeling under test.

### `activity_landscape()`

`activity_landscape()` sweeps every pair of scored samples once.
A pair is an activity cliff when the two are close and their activities are
far apart: `distance <= distance_threshold` and `abs(delta) >=
activity_threshold`, both inclusive, both in the caller's own units.
`cliff_density` is `num_cliffs / num_pairs_scored`, where `num_pairs_scored` is
every pair of scored samples, so the reading is per-pair and comparable across
sets of different size.

`max_sali` and `mean_sali` summarise the SALI ratio `abs(delta) / distance`
over the pairs where that ratio is defined. At zero distance it is not: the
ratio is infinite where the two activities differ and `0/0` where they agree.
Zero-distance pairs are therefore excluded from both figures either way and
counted in `num_zero_distance_pairs` instead -- a non-zero count there is worth
reading before the SALI figures, because a zero-distance pair whose activities
differ sharply is the sharpest cliff there is and neither figure sees it. Such
a pair is still counted as a cliff, on the same
`abs(delta) >= activity_threshold` test as any other -- a zero distance clears
every permitted `distance_threshold` -- so `num_cliffs` and `cliff_density`
include it.

`rmodi` scores the landscape without a distance threshold at all. For each
scored sample it finds the nearest neighbour whose activity is inside the
sample's band and the nearest one outside it. A neighbour is inside the band
when its activity differs from the sample's by at most `rmodi_delta *
activity_stddev`, the comparison being inclusive; `rmodi_delta` is thus a
half-width in standard deviations, reaching that far either side of the
sample's own activity, and the band spans twice it. `activity_stddev` is the
population standard
deviation of the scored activities and is reported on the result, so the band
is auditable. `rmodi` is the fraction of samples whose in-band neighbour is
strictly nearer than the out-of-band one. The default `rmodi_delta=0.625` is
the published one.

Both extremes are reachable from the band width alone, so read `rmodi` against
`activity_stddev` rather than as a verdict on the landscape. A sample with no
in-band neighbour has its in-band minimum left at infinity and counts as
discordant, so if every pair's activity difference exceeds the band then every
sample is discordant and `rmodi` is 0.0 however faithfully distance tracks
activity. Five points whose pairwise distances equal their activity
differences exactly do that when they are also equally spaced: activities
`[1, 2, 3, 4, 5]` score 0.0 at the default `rmodi_delta` and 1.0 at
`rmodi_delta=1.0`. Read that as one five-point fixture rather than as a rule
about even spacing. The band is scaled to the whole spread, so lengthening the
run widens it while leaving the gap alone, and `[1, 2, 3, 4, 5, 6]` already
reads 1.0 at the default; the same construction over `[1, 2, 4, 8, 16]` reads
0.6 and 0.8 at those two widths. At the other end, flat
activity collapses the band to zero width but puts every pair inside it, no
sample has an out-of-band neighbour, and `rmodi` is 1.0 from two scored samples
up -- correctly, since nothing about the activity contradicts the distances --
and `nan` below that. Sweep `rmodi_delta` before concluding anything from a
value at either end.

### `modelability()`

`modelability()` asks the same question of a class annotation: `modi` is the
mean, over the classes, of the fraction of each class's members whose nearest
scored neighbour carries the same class. Averaging per class rather than per
sample is what keeps a large class from burying a small one. `report.classes`
is a tuple of `ClassConcordance` rows -- `label`, `num_members`,
`fraction_same_class` -- and also feeds `pandas.DataFrame` directly. As with
`coherence.clusters`, there is a row for every class that kept at least one
scored sample and no row for the others, ordered by first appearance among the
scored samples rather than sorted by label. The distinction that bites
`coherence.clusters` does not arise here: the only unscored sample is one whose
class string is empty, and that is no class at all, so this is plain input
order over the classes that exist. `modi` is `nan` when fewer than two classes
are scored: with one class no neighbour could carry a different one, so the
comparison has no content. The concordance sweep is skipped rather than run to
a foregone answer -- the distances are still validated -- so the single row's
`fraction_same_class` is `nan` as well, not 1.0.

Nearest-neighbour ties resolve to the lowest scored index, so `modi` and the
`fraction_same_class` rows behind it depend on the order the samples arrive in
wherever distances tie: over a matrix whose off-diagonal distances are all
equal, the classes `["A", "A", "B", "B"]` read 0.5 where `["A", "B", "A", "B"]`
read 0.25 on the same four samples, and across the six orderings of that data
`modi` spans 0.25 to 0.5 where each class's fraction spans the whole 0.0 to
1.0. Two duplicate molecules are enough to produce such a tie, being
equidistant from every third sample, so reordering rows can move these figures
on a real matrix as well.

`modi` is not chance-corrected, and its chance level is not zero: random labels
over N scored samples in K classes average about `(N - K) / (K * (N - 1))`,
which approaches `1/K` as N grows and does not move with the class balance.
Read a `modi` against that figure rather than against 0.0.

The annotation is a sequence of strings, one per sample, and an empty string is
missing data rather than a category -- the same reading `scaffold_agreement()`
gives it. A bare `str` is rejected rather than iterated, so `"AAB"` raises
`TypeError` instead of quietly becoming three annotations.

### Scoring a comparison

`activity_landscape()` and `modelability()` take the same three forms of
first argument as [`cluster_report()`](#scoring-without-a-matrix): a
complete matrix, a prebuilt comparison, or items with `comparison=`, plus
the `distance_matrix=` alias, `chunk_size` and the keyword rules that come
with them.

```python
landscape = oecluster.activity_landscape(mols, activity,
                                         comparison="fingerprint")
modi = oecluster.modelability(oecluster.FingerprintComparison(mols),
                              classes).modi
```

The results are identical to the matrix form over a matrix holding, for
every pair, the value the unordered-pair seam `pdist()` fills through
reports -- `Compare(min(i, j), max(i, j))` for every comparison but
`"rocs"`, which scores both orientations and keeps the better overlay. Since
5.25.0 a `"rocs"` run therefore agrees with a `pdist()` matrix rather than
with a direct-`Compare` one.
Against `pdist()`, individual fingerprint distances agree to
about 1e-12 on the same terms, and any thresholded count or
argmin-derived field (RMODI, MODI) can differ when inputs sit within that
margin of a threshold or a tie.
`activity_landscape()` compares each pair once, `N * (N - 1) / 2` calls.
`modelability()` makes `N * (N - 1)`, twice as many, when at least two
classes are scored: its nearest-neighbour search runs over each sample's
whole row, so every pair is compared from both ends. With a single scored
class there is nothing to score, and each pair is only validated, once.
Both counts are over scored samples only.

A comparison is refused on the facts the matrix gate refuses, read before
any pair is scored: a similarity, a non-zero self-distance, a declared
NaN, and a per-pair feature subset, the last with no override, as below.
Items that normalizing drops or expands are refused, and so is an activity
or class annotation whose length differs from the comparison's, with the
message naming "the comparison" rather than "the matrix".

Only the pairs the sweep reads are checked for a non-finite value. A pair
involving a sample with no activity is never read, so a NaN there is
refused on the matrix path and never seen on the comparison path, where
it cannot change the result.

### What the matrix functions require

`activity_landscape()` and `modelability()` check their distance matrix, or
their comparison's declared facts, against a weaker standard than the
clustering entry points use. They rank
distances against one another and compare them to a threshold; neither
operation needs the triangle inequality, so a matrix a clustering algorithm
would refuse is usually fine here and there is no `allow_nonmetric` parameter
to pass. What they do refuse is sparse storage, a similarity, a measure whose
self-distance does not vanish, a non-finite distance, and -- alone among the
entry points in refusing it outright, with no override -- a matrix stamped
`data_integrity == 'subset_scored'`.

Sparse storage is the refusal most callers meet first, because `pdist(...,
cutoff=...)` produces it as a matter of course. Both functions read every
pairwise distance among the scored samples, which a matrix that kept only the
distances below a cutoff cannot supply, so both raise `ValueError` from the
Python layer before the gate runs. The rest are the gate's:

```python
dm = oecluster.pdist(mols, "descriptor", missing="ignore")
oecluster.activity_landscape(dm, activity)   # ValueError
```

A matrix built with `missing='ignore'` scores each pair on whatever features
that pair happens to share, so two of its distances answer different questions
and the smaller one is not necessarily the nearer pair. Ranking is the whole
operation here, so this one is not overridable; recompute with
`missing='complete_case'`.

### Which exception you get

Four exception types are in play, not two. The order they are described in
below is the order of this prose and not a precedence rule, and the three
functions do not share one order between them either. `activity_landscape` and
`modelability` check how their first argument was passed, then whether its
storage is sparse, then everything else, so `activity_landscape(sparse_dm, "abc")` reports
the sparse `ValueError` and never looks at the activity. The `subset_scored`
refusal is not in that early position: the activity and the options are read
first, so against a `missing='ignore'` matrix a bad one of those is what you
see, and the type does not tell them apart either -- that refusal, a length
mismatch and a rejected option all raise `ValueError`. `sar_coherence` checks
the activity's type, whether its elements convert to a double, and whether it
is empty, all before it judges `result`, so `sar_coherence(3.5, "bad")` names
the activity rather than the result and `sar_coherence(3.5, [])` raises
`ValueError` over a `result` `TypeError` already pending. The length check runs
the other way about, after `result` rather than before it. Catch on the
exception type rather than on the check you expect to run first.

On the comparison forms the length check moves later, after the
comparison is built and its facts are read, because its size is not known
before that.

`TypeError` is for an argument of the wrong kind rather than the wrong value:
a first argument that is none of a `SymmetricDistanceMatrix`, a comparison, or
items with `comparison=`, a `result` that is
neither a clustering result nor an iterable of ints, an activity element that
is not a number, and a class element that is not a string. A bare `str` and a
mapping are both refused rather than iterated in any of the three iterable
positions -- `result`, the activity, the class annotation. What is not checked
in any of them is ordering: a `set` of labels is accepted, and its members are
paired to the activities in the set's own iteration order, which need not be
the order they were written in. `{5, 3, 1, 0}` gives label 0 the first activity
where `[5, 3, 1, 0]` gives it the last, and neither is an error, so pass a
sequence when the pairing matters. The same silence in the activity position
costs more than a pairing: `sar_coherence([0, 0, 1, 1], [10., 20., 30., 40.])`
reports an `eta_squared` of 0.8, and the same call with those four values as a
`set`, which iterates `40.0, 10.0, 20.0, 30.0`, reports 0.0. The numeric
options are each coerced before they are range-checked. The three thresholds,
`distance_threshold`, `activity_threshold` and `rmodi_delta`, go through
`float()`: `None` or a list raises `TypeError` from that coercion, while a
string it cannot parse raises `ValueError` from the same call. `num_threads`
goes through `operator.index`, which raises `TypeError` for any non-integer --
a float, a string, `None` or a list alike.

Each of the three raises `ValueError` for whatever its own signature lets
Python see for itself: a length mismatch, an empty labeling, an empty activity,
an out-of-range label, an unknown `noise=` spelling, a non-finite or negative
threshold, a `num_threads` of -1 or below (a non-integer such as `-0.5` is a
`TypeError`), and every
refusal above from the matrix check. The two overloads of `sar_coherence()`
agree on all of the conditions they share, which is worth saying because they
reach the native layer by different routes: an empty activity and a label too
wide for the native 32-bit type are refused in Python on both routes, not left
to whichever one happens to notice. The emptiness check runs ahead of the
length check in all three functions, and that ordering is the whole of what
makes the promise true: a zero-sample matrix and an empty clustering are both
constructible, and against an empty annotation a length check compares 0 with 0
and agrees. Leave it out of any one of the three and that function alone
reports the empty case as `RuntimeError`. Conditions only the C++ sweep can
reach arrive as `RuntimeError` instead -- an infinite activity value, a
negative stored distance, a mean or an accumulator that overflows to
infinity -- because the bindings map every native exception to `RuntimeError`,
the same way `cluster_report()` already does. The negative distance is the one
worth knowing about: the matrix check tests that entries are finite, which a
negative number is, so nothing catches it until the sweep reads it.

The fourth type is `OverflowError`, and it derives from `ArithmeticError`, so
an `except ValueError` does not catch it. Only `num_threads` reaches it, in
both functions that take one, and only as an integer past the native
`size_t` -- `10**30`, though not `2**64 - 1` -- which fails where the bindings
assign it to the options struct. `float("inf")` does not reach it: like every
float, it is a `TypeError` from `operator.index`. The three `float()` options
cannot reach it at all, each being finiteness-guarded before use, so
`distance_threshold=float("inf")` is
`ValueError: distance_threshold must be finite`; and a `nan` is a `ValueError`
for the three `float()` options and a `TypeError` for `num_threads`.

## Diversity Selection

Two functions choose or count a spread-out subset of a collection rather than
partition it. `maxmin_select()` picks a diverse subset farthest-first, and
`circles()` measures coverage as the size of a packing at a distance
threshold. Both run on the same deterministic kernel, and neither result is a
clustering: each names a subset, not a partition.

```python
picked = oecluster.maxmin_select(mols, comparison="fingerprint", count=50)
subset = [mols[i] for i in picked.indices]

packing = oecluster.circles(mols, comparison="fingerprint", threshold=0.75)
print(packing.count)
```

### Three ways to pass the data

The first argument decides how distances are read:

- a `SymmetricDistanceMatrix` reads a precomputed matrix, which passes the
  same gate `k_medoids()` uses: a similarity matrix, a nonzero self-distance,
  any non-finite entry and `missing='ignore'` data are refused up front;
- a native comparison object, such as the one `FingerprintComparison(mols)`
  returns, is evaluated lazily;
- anything else is a sequence of items, and `comparison=` names how to compare
  them, exactly as for `pdist()`, again evaluated lazily. Comparison options
  go in as keywords.

The lazy paths compare only the pairs the selection needs -- O(N·k) for k
picks -- and never build the O(N^2) matrix, so they are the route for a
library too large to hold one. Each worker thread holds one clone of the
comparison; for a comparison that copies its items, such as `mcs`, that is
O(N) memory per worker (one worker for a comparison that runs OpenEye code
under an unsafe pool mode; see [Concurrency](#concurrency)).

A lazy comparison is refused before any pair is scored when its declared
facts rule ranking out: a similarity orientation, a nonzero self-distance,
`missing='propagate'` (values may be NaN) and `missing='ignore'` (distances
scored on different feature subsets are not comparable). A NaN or infinite
distance that is actually read during a lazy run raises `RuntimeError` naming
the pair; on the matrix path the gate has already refused it.

Every position -- `seed`, `initial`, the returned `indices` and `members`, and
`excluded` -- refers to the caller's items, even when normalization dropped
some of them. A descriptor comparison that drops a molecule for a missing
value reports it in `excluded` as `[original_index, reason]`, and the indices
around it keep their original numbering. A `seed` or `initial` entry that
names a dropped item raises `ValueError`. A normalization that would add items
-- RMSD's conformer expansion -- is refused, because one position would then
name several selectable items; expand the conformers yourself, or pass
`expand_conformers=False`.

`similarity=True` is refused on every path: both functions rank distances.

### `maxmin_select()`

Each pick is the unselected item farthest from everything already selected,
ties to the smaller index, so the result depends only on the distances and the
arguments, never on `num_threads`. `count` is the total selection size and
`threshold` stops before a candidate at or within that distance of the
selection; at least one is required, and whichever is reached first ends the
run. With a threshold and no `initial`, every pick is strictly farther than
the threshold from every earlier pick.

`seed` chooses the first pick: an item position (the default starts from the
first item that survived normalization), `"farthest"` for the item farthest
from that first surviving item, or `"medoid"` for the item with the smallest distance sum.
`"medoid"` needs every pairwise distance, so it is accepted on the matrix path
only. `initial` extends an existing selection instead, and cannot be combined
with an explicit `seed`.

The result is a `MaxMinSelection`: `indices` in selection order, `initial`
first; `pick_distances`, each pick's distance to the earlier selection, `nan`
for the seed and every `initial` entry and never increasing after them;
`stop`, one of `"count"`, `"threshold"` or `"exhausted"`; and `excluded`.

### `circles()`

#Circles (Xie et al., ICLR 2023) is the size of a set of items that are
pairwise strictly farther apart than `threshold`; the paper's headline
threshold is a Tanimoto distance of 0.75. The rule is strict, so a pair at
exactly the threshold does not both belong. Finding the largest such set is
NP-hard, and any valid packing is a lower bound on it, so `count` is a lower
bound under either method, and the two methods can disagree.

- `method="maxmin"` (the default) packs farthest-first from the first item
  that survived normalization. It is `maxmin_select()` with this threshold, no
  count and the default seed.
- `method="sequential"` is the paper's reference greedy pass over input order:
  an item joins when it is farther than `threshold` from every member so far.
  The paper's implementation also shuffles and repeats that pass in chunks;
  this one does not, so the result is deterministic and depends on input
  order. Because greedy packing is order-dependent, its count can differ
  from values published with the paper's full procedure.

The result is a `CirclesResult`: `count`, `members` (pick order for maxmin,
input order for sequential), `threshold`, `method` and `excluded`.

| Operation | Comparisons or reads | Working memory |
|-----------|----------------------|----------------|
| `maxmin_select`, k picks | O(N·k) | O(N) |
| `seed="farthest"` | one extra row, O(N) | |
| `seed="medoid"` | O(N^2) reads, matrix path only | O(N) |
| `circles`, maxmin | O(N·m), m = `count` | O(N) |
| `circles`, sequential | the sum of the member counts seen, at most O(N·m) | O(m) |

Sequential #Circles over an expensive comparison such as `mcs` is serial
between candidates, so its O(N·m) comparisons cannot overlap across them.

### Which exception you get

`TypeError` is for arguments that fit none of the three paths: a
`CrossDistanceMatrix`, `comparison=` or comparison options beside a matrix or
a prebuilt comparison, an item list without a comparison name, an unknown
comparison option, a non-integer `initial` entry, an explicit `seed` together
with `initial`, and `seed` or `initial` passed to `circles()`. `ValueError` is
for a value that fits a path but not the data: a bad `count`, `threshold`,
`seed`, `initial`, `method`, `num_threads` or `chunk_size`, `similarity=True`,
`SparseStorage`, an empty input, a refused matrix or comparison, and the
position errors above. `RuntimeError` comes from the native layer: a
non-finite distance read during a lazy run, and a `"medoid"` seed whose
distance sum overflows. The argument checks run before the input is resolved,
so a bad option is reported ahead of a bad input.

## Set Diversity Scores

`vendi_score()` and `logdet_diversity()` score how diverse a whole set is,
from the similarity kernel K that its distances define. They take the same
three kinds of input as `maxmin_select()`: a `SymmetricDistanceMatrix`, a
prebuilt comparison, or a list of items with a comparison name. On the lazy
paths every pair is compared once. `excluded` reports the items that
normalization dropped, and native error messages name positions among the
items that survived.

```python
v = oecluster.vendi_score(mols, comparison="fingerprint")
v2 = oecluster.vendi_score(library, comparison="fingerprint", order=2)
ld = oecluster.logdet_diversity(mols, comparison="fingerprint", ridge=1e-6)
```

### The kernel

`kernel="complement"` (the default) is `K = 1 - d`, which needs every distance
in [0, 1]. Tanimoto distances qualify, and `1 - d` is then the Tanimoto
similarity, a positive semidefinite (PSD) kernel on binary fingerprints.
`kernel="laplacian"` is `K = exp(-d / bandwidth)` for any non-negative
distance, with a positive `bandwidth`. The diagonal is always 1.

A distance the kernel cannot use raises `ValueError` on the matrix path,
where the whole matrix is checked up front. On the comparison paths it raises
`RuntimeError` when the pair is read.

### `vendi_score()`

The Vendi score (Friedman and Dieng, TMLR 2023) is the effective number of
distinct items: 1 when all items are identical, and n when every pair is at
distance 1 under the complement kernel.

- `order=1` (the default) is `exp(-sum p log p)` over `p = lambda / n`, for
  the eigenvalues `lambda` of K above the tolerance `n * eps * max|lambda|`.
  As in the reference implementation, the remaining eigenvalues are dropped
  and the kept ones are **not** renormalized. A kernel that is not PSD can
  have negative eigenvalues; the result reports the smallest as
  `min_eigenvalue`, and the dropped negative mass, `sum |lambda| / n`, as
  `negative_mass`, so you can judge how far from PSD the kernel was.
- `order=2` is `n^2 / ||K||_F^2`. It needs no eigendecomposition, so it has
  no size ceiling, and on a comparison it holds only O(N) memory. For a PSD
  kernel it equals the reference's order-2 value. For a non-PSD kernel it
  includes the squares of the negative eigenvalues, which the reference
  drops, and so reads lower. `min_eigenvalue` and `negative_mass` are `None`.

The result is a `VendiResult`: `score`, `order`, `size`, `kernel`,
`min_eigenvalue`, `negative_mass` and `excluded`.

### `logdet_diversity()`

`logdet_diversity()` is `log det(K + ridge I)` computed from the same
spectrum. It is a **positive-definite** log-determinant: if any eigenvalue of
`K + ridge I` is at or below `n * eps * max|mu|`, the score is `-inf`. Two
cases produce this:

- a singular kernel, as duplicate items give, where `min_eigenvalue` is about
  0;
- an indefinite kernel, where `min_eigenvalue` is clearly negative. It scores
  `-inf` even when an even number of negative eigenvalues makes the
  determinant positive, because such a K is not a valid similarity kernel.

`nonpositive_count` counts the offending eigenvalues. A `ridge` lifts every
eigenvalue, but it rescues a singular PSD kernel only if it clears the
tolerance. For n identical items that tolerance is about `n * eps * n`, so a
ridge such as `1e-20` still scores `-inf`.

The result is a `LogDetResult`: `score`, `ridge`, `size`, `kernel`,
`min_eigenvalue`, `nonpositive_count` and `excluded`.

### The tolerance

Duplicate items make K exactly singular, but round-off leaves its zero
eigenvalues near `±1e-16`. Without a tolerance, a tiny positive one would
make the log-determinant about -36 instead of `-inf`, and the value would
depend on the platform. Both scores therefore treat eigenvalues within
`n * eps * max|lambda|` of zero as zero, which is numpy's `matrix_rank`
rule. An eigenvalue that is genuinely positive but below that tolerance is
treated as zero too.

### The exact-size ceiling

`vendi_score(order=1)` and `logdet_diversity()` build and decompose a dense
n x n kernel, so they refuse more than `max_exact` items (default 2048) with
a `ValueError` naming `order=2`. The ceiling is applied after normalization.
Raising `max_exact` is allowed, but memory grows as `8 n^2` bytes (800 MB at
n = 10,000) and time as `n^3`.

| Score | Comparisons or reads | Working memory | Time |
|-------|----------------------|----------------|------|
| `vendi_score`, order 1 | n(n-1)/2 | O(n^2) | O(n^3) |
| `vendi_score`, order 2 | n(n-1)/2 | O(n) | O(n^2) |
| `logdet_diversity` | n(n-1)/2 | O(n^2) | O(n^3) |

The comparison paths also hold one comparison clone per worker thread (see
[Concurrency](#concurrency) for the unsafe-mode cap). A comparison that copies
its items (`mcs`) costs O(n) per clone.

The table's figures are for the native scoring pass. On the
`SymmetricDistanceMatrix` path, the Python wrapper first validates the stored
distances in two passes over the n(n-1)/2 entries: the gate's non-finite
check and the kernel range check. Both scan in fixed-size chunks, so their
temporaries do not grow with n, and both read a view of the matrix's storage
rather than a copy (sparse storage is refused before either runs). Order 2 on
a matrix therefore stays within the table's O(n) working memory. The
comparison and named-item paths do not run these passes; native code checks
each distance as it reads it.

### Which exception you get

`TypeError` is for arguments that fit none of the three paths, as for
`maxmin_select()`, and for a `bandwidth` or `ridge` that is not a number.

`ValueError` is for:

- a bad `order` (only the ints 1 and 2), `kernel`, `bandwidth`, `ridge`,
  `max_exact`, `num_threads` or `chunk_size`;
- `similarity=True`;
- `SparseStorage`, or an empty input;
- more than `max_exact` items on an exact path;
- a refused matrix or comparison;
- a matrix distance the kernel cannot use.

`RuntimeError` comes from the native layer: a comparison distance that is
non-finite or that the kernel cannot use, or an eigenvalue solver that did
not converge.

## Sphere Exclusion (Leader / DISE)

`sphere_exclusion()` is one clustering loop with a pluggable seed order.
Centers are taken in order. Each center claims every unclaimed item at or
within `threshold` of it, so centers are pairwise farther apart than the
threshold. Every non-excluded item is assigned. An item that normalization
dropped has the label -1, appears in no cluster, and is listed in
`result.excluded`. Clusters are in center order and list their center first,
then the rest in ascending position. A kept item's label is its cluster's
position, and `centers[i]` is `clusters[i][0]`.

```python
result = oecluster.sphere_exclusion(dm, 0.6)                     # leader
result = oecluster.sphere_exclusion(dm, 0.6, order="neighbors")  # Butina
result = oecluster.sphere_exclusion(mols, 0.6, comparison="fingerprint",
                                    order=numpy.argsort(to_reference,
                                                        kind="stable"))  # DISE
result.centers     # one caller position per cluster
result.excluded    # [position, reason] for items normalization dropped
```

| `order` | Algorithm | Inputs | Cost |
|---------|-----------|--------|------|
| `"input"` | Leader (Hartigan) | matrix, comparison, items | O(N·k) distances for k centers |
| `"neighbors"` | Taylor-Butina | matrix, comparison, items | O(N²) to build the threshold graph, comparing every pair twice on the lazy paths |
| sequence of positions | Directed Sphere Exclusion (Gobbi and Lee) | matrix, comparison, items | O(N·k) distances |

- Under `order="neighbors"` with `assignment="first"` the result equals
  `butina()` with the same `threshold` and `reordering`. Nearest assignment
  keeps Butina's centers but may move members between them. Equal neighbor
  counts go to the *larger* index, as in Butina, and not to the smaller-index
  rule used elsewhere in the library. `reordering=True` is accepted only with
  this order. On the lazy paths the neighbor order builds the threshold graph
  in two passes, as `butina()` does from a comparison (see
  [Clustering without a matrix](#clustering-without-a-matrix)), and
  `max_graph_bytes=` bounds it.
- A sequence order must name every caller position exactly once, dropped
  positions included. Dropped positions are skipped. A DISE direction is one
  `argsort` of whatever ranks the items: distance to a reference compound, an
  activity, or a shuffled range.
- `assignment="nearest"` keeps the centers and moves each other item to its
  nearest center, with ties going to the earlier center. Members stay within
  the threshold of their center. It costs another O(N·k) distances.
- `items` dispatches as for `maxmin_select()`. A matrix passes the
  `require_comparable` gate, so a non-finite entry is a `ValueError`. A matrix
  or prebuilt comparison with no items gives an empty result, but an empty
  sequence of items is refused.
- `num_threads` and `chunk_size` reach the comparison chunks on the lazy paths
  and the threshold graph under `order="neighbors"`. The ordered matrix path is
  single-threaded. Results do not depend on either option.

`ValueError` covers:
- a bad `threshold`, `order`, `assignment`, `num_threads` or `chunk_size`;
- `reordering` without the neighbor order;
- `similarity=True`;
- sparse storage;
- a ROCS comparison under the neighbor order on a lazy path;
- a `max_graph_bytes` that is not positive;
- comparison facts that rule out ranking.

`TypeError` covers:
- arguments that fit no input path;
- a comparison option is unknown;
- an `order` that is neither a string nor a sequence of ints, or has a bool entry;
- a string `reordering`;
- a `max_graph_bytes` beside a matrix or an order other than `"neighbors"`,
  or one that is a bool or not an integer.

`RuntimeError` comes from the native layer when a comparison returns a
non-finite distance. `MemoryError` comes from it when the neighbor order's
threshold graph would exceed its limit, or memory runs out.

## k-Nearest-Neighbor Graph and Jarvis-Patrick

`knn_graph(items, k, ...)` returns each item's `k` nearest other items as a
`KNNGraph`. `jarvis_patrick(items, *, kmin, k=None, ...)` clusters by the
classic Jarvis-Patrick rule, from a `KNNGraph` or from any input `knn_graph`
accepts.

```python
graph = oecluster.knn_graph(mols, 6, comparison="fingerprint")
result = oecluster.jarvis_patrick(graph, kmin=3)
same = oecluster.jarvis_patrick(mols, k=6, kmin=3, comparison="fingerprint")
```

**Inputs.** A `SymmetricDistanceMatrix` (dense, memory-mapped or sparse), a
prebuilt comparison, or a sequence of items with `comparison=` and comparison
options, as for `sphere_exclusion`. Lazy paths evaluate every ordered pair,
N(N-1) comparisons, and keep only the O(N*k) graph, plus one comparison clone
per running worker during the build (one worker for a comparison that runs
OpenEye code under an unsafe pool mode; see [Concurrency](#concurrency)). A
comparison that copies its items, such as `mcs`, costs O(N) per clone.

**Rows.** Each row lists `k` items other than its own, ordered by ascending
(distance, position); equal distances go to the lower position. The result
does not depend on `num_threads` or `chunk_size`. The stored values are raw
distances, not affinities.

**Sparse matrices.** The matrix must hold every pair at or within its
cutoff, as `pdist(..., cutoff=...)` produces; the builder cannot verify that,
and a missing nearer pair silently changes a row. An item with fewer than `k`
stored neighbors raises `RuntimeError`; raise the cutoff or lower `k`.

**Linkage.** Items i and j are linked when each is in the other's list and
the lists share at least `kmin` items. Clusters are the connected components,
and an unlinked item is a singleton. `kmin` must be below `k`.

**Converting from a self-inclusive formulation.** Some references count an
item among its own neighbors. Their `k` is this `k + 1`, and their `kmin` for
a mutual pair is this `kmin + 2`.

| `KNNGraph` member | Meaning |
| --- | --- |
| `k` | Neighbors per row |
| `indices` | `(rows, k)` `int64` array of neighbor caller positions |
| `distances` | `(rows, k)` `float64` array of distances |
| `positions` | `(rows,)` `int64` caller position of each row |
| `excluded` | `[position, reason]` for items normalization dropped |
| `len(graph)` | Number of rows |

The `indices`, `distances` and `positions` properties return copies; mutating
them does not change the graph.

`JarvisPatrickResult` adds `k`, `kmin` and `excluded` to the common result
members. Excluded items have label -1 and appear in no cluster.

With a `KNNGraph`, `k` must be omitted or equal `graph.k`, comparison
arguments raise `TypeError`, and `num_threads` and `chunk_size` are validated
but unused. With raw input, `k` is required. A zero-item matrix, comparison or
graph returns an empty result before the `k`, `kmin` and rankability checks;
an empty item sequence still raises `ValueError`.

| Condition | Exception |
| --- | --- |
| Input fits no path; comparison arguments with a graph; missing `k` with raw input | `TypeError` |
| Invalid `k`, `kmin`, `num_threads`, `chunk_size` (including one item, `k > n - 1`, `kmin >= k`); a graph whose `k` differs; `similarity=True`; an empty sequence; a matrix or comparison that cannot be ranked | `ValueError` |
| A sparse item with fewer than `k` stored neighbors; a NaN or infinite comparison distance | `RuntimeError` |

## Leiden Community Detection

`leiden(items, *, k=None, objective="modularity", resolution=1.0, ...)`
partitions items by Leiden community detection (Traag, Waltman and van Eck,
2019) on a shared-nearest-neighbor weighting of the k-nearest-neighbor
graph. It takes a `KNNGraph` or any input `knn_graph` accepts, routed as in
`jarvis_patrick`.

```python
result = oecluster.leiden(mols, k=15, comparison="fingerprint")
graph = oecluster.knn_graph(mols, 15, comparison="fingerprint")
same = oecluster.leiden(graph, seed=0)
print(result.clusters, result.quality, result.iterations)
```

**Weights.** N+(i) is the row of i plus i itself, k + 1 items. The edge
{i, j} weighs s / (2(k + 1) - s), where s = |N+(i) & N+(j)|, a Jaccard index
between 1/(2k + 1) and 1. Only pairs in which one item names the other get
an edge. Edges whose weight is below `prune` (default 1/15) are dropped; an
edge exactly at `prune` is kept.

**Converting from Seurat.** Seurat's `k.param` counts the item itself, so it
is this `k + 1`; `prune.SNN` is `prune`. Seurat also links pairs that share
neighbors without either naming the other. This graph does not, so the same
settings can give a sparser graph and somewhat different clusters.

**Objectives.** `"modularity"` (Reichardt-Bornholdt, the default) maximizes
the sum over clusters of e_c / m - resolution * (K_c / 2m)^2, where e_c is a
cluster's internal weight, K_c its total strength and m the graph's total
weight. Resolution 1.0 is classic modularity; higher values give more,
smaller clusters. `"cpm"` (Constant Potts Model) maximizes the sum of
e_c - resolution * N_c (N_c - 1) / 2, so a cluster is worth keeping while its
internal edge density exceeds `resolution`. With Jaccard weights,
`resolution` for CPM typically needs to be well below the median edge
weight; 1.0 gives singletons whenever every weight is below 1. `quality` is
the objective's value for the returned partition.

**Iterations and randomness.** `n_iterations=-1` (the default) repeats full
passes until one leaves the partition unchanged; `iterations` counts every
pass, including that last one. A non-negative value runs exactly that many
passes, and 0 returns singletons. `theta` (default 0.01) sets how random the
refinement step is. Every returned cluster is connected in the weighted
graph.

**Determinism.** The same inputs, options and build give identical labels,
`quality` and `iterations`, whatever `num_threads` is. The random stream is
the same on every platform, but results across platforms or compilers are
not promised to match: an ulp of difference in `exp`, or a different
floating-point contraction, can change a refinement draw or a tie.

**Memory.** At 1,000,000 items with k = 50, the kNN graph holds 800 MB
(an 8-byte index and an 8-byte distance per entry) and the weighted graph at
most 1.2 GB (each pair stored in both directions as a 4-byte index and an
8-byte weight; pruned and mutual pairs make it smaller). Building the
weights also needs 0.4 GB of per-arc weights and 0.2 GB of sorted
neighborhoods, freed before optimization. From raw input the kNN graph is
freed before optimization, which then needs the weighted graph, O(N) work
arrays and, while aggregating, the next level's smaller graph. The kNN
graph's own build costs are as described above.

`LeidenResult` adds `quality`, `iterations`, `objective` (the string),
`resolution`, `k` and `excluded` to the common result members. Excluded
items have label -1 and appear in no cluster.

The `k`, graph, empty-input and comparison rules are those of
`jarvis_patrick`: with a `KNNGraph`, `k` must be omitted or equal
`graph.k`, comparison arguments raise `TypeError`, `num_threads` drives
the SNN weight computation, and `chunk_size` is validated but unused by
the graph build. `objective` is matched exactly, without case folding.

| Condition | Exception |
| --- | --- |
| Input fits no path; comparison arguments with a graph; missing `k` with raw input | `TypeError` |
| Invalid `k`, `objective`, `resolution` (negative or not finite), `prune` (outside [0, 1)), `theta` (not a positive finite number), `n_iterations` (outside [-1, 2**63 - 1]), `seed` (outside [0, 2**64 - 1]), `num_threads`, `chunk_size`; a graph whose `k` differs; `similarity=True`; more than 2,147,483,647 items; an empty sequence; a matrix or comparison that cannot be ranked | `ValueError` |
| A sparse item with fewer than `k` stored neighbors; a NaN or infinite comparison distance | `RuntimeError` |

## Metric Requirements

`butina()`, `dbscan()`, `hdbscan()`, `agglomerative()`, and `cluster_report()`
assume their input is a metric: an item's distance to itself is zero, and the
triangle inequality holds. Those five are the entry points that check.
`k_medoids()`, `knn_graph()`, `jarvis_patrick()`, `leiden()`,
`sphere_exclusion()`, `activity_landscape()` and `modelability()` check a
weaker standard described below -- they rank, threshold and add distances but
never assume the triangle inequality. `k_medoids()`, `knn_graph()`,
`jarvis_patrick()`, `leiden()` and `sphere_exclusion()` are the *clustering*
algorithms in that weaker group, which is not an oversight. PAM's objective is
a sum of distances and its swap step compares two such sums. Sphere exclusion
only compares each distance with the threshold and, under nearest assignment,
with other distances. The k-NN graph, Jarvis-Patrick and Leiden rank distances
to select neighbors and count shared neighbors; Leiden then works only with
those counts. None of these appeals to the triangle inequality, so none takes
an `allow_nonmetric` parameter: there is no assumption for a flag to override.

That produces one asymmetry worth expecting. A Dice matrix that `k_medoids()`
clusters without complaint will be refused by `cluster_report()` unless you pass
`allow_nonmetric=True`, because the internal validity indices do lean on metric
behavior where PAM does not. Both calls are behaving correctly; it is the
sequence that surprises.

A second asymmetry follows from the same rule. `sphere_exclusion(...,
order="neighbors")` computes exactly what `butina()` computes, yet it accepts a
non-metric matrix that `butina()` refuses without `allow_nonmetric=True`.
`butina()` keeps its metric check for compatibility; the computation itself
needs only comparable distances.

`representative()`, `rank_representatives()`, and
`select_representatives()` also take a distance matrix, and consult none of
these facts. Not every comparison produces a metric, so each matrix records
what its comparison actually guarantees:

```python
dm = oecluster.pdist(mols, "fingerprint", metric="dice")
dm.is_distance           # True
dm.metric_capabilities   # {'zero_self': True, 'triangle': False}
dm.data_integrity        # 'complete'
dm.metric_probe          # 'not_run'
```

`is_distance` is kept separate from the capabilities because it answers a
different question: not whether the numbers form a metric, but which direction
they run. A similarity is not a distance however its diagonal behaves.

Three refusals cannot be overridden, because the algorithms would return
plausible-looking wrong answers rather than fail: a matrix of similarities, a
matrix whose measure does not score an item as identical to itself, and a
matrix stamped `data_integrity == 'nan_present'` or holding a non-finite
distance. The remedies are, respectively, to recompute with
`similarity=False`, or to choose a metric that has a distance form at all --
`tversky` does not, and refuses `similarity=False`; to choose a comparison or
configuration whose measured diagonal vanishes; and to recompute with
`missing='complete_case'` if the values came from descriptors, or otherwise to
remove the offending items. The third check does not trust the stamp alone --
it also scans the stored distances, so a matrix edited through `.condensed`
after it was stamped is still caught.

`zero_self` is measured rather than assumed. A ROCS comparison scores every
molecule against itself at construction and stamps the capability from what it
finds, so the same `score_type` can pass over one molecule set and refuse over
another. As a distance, two independent things make a diagonal fail to vanish.
A shape self-overlay does not always saturate: on small compact molecules the
best self-overlay comes back a little short, leaving a `score_type="shape"`
self-distance around `1e-2` rather than `0`. Methane, water, Cl2 and Br2 have
all been measured there, while ethane, benzene and ethanol seat on themselves
exactly -- and whether a given small molecule lands on zero depends on the
conformer it was embedded with, which is why the stamp is measured per set and
not tabulated per `score_type`. Separately, a colour term contributes nothing
for a molecule that carries no colour features, so `color` self-scores `1.0`
as a distance there; methane and Cl2 do that, water does not. `combo_norm`
(the default) and `combo` average the two terms and inherit both causes:
methane's `combo_norm` self-distance was measured at `5.1e-01`, and water's at
`5.6e-03` even though water's colour term vanishes. No `score_type` is
guaranteed to vanish for every molecule, so read
`dm.metric_capabilities['zero_self']` for the set in hand rather than choosing
a `score_type` in the hope of one. None of that carries over to
`similarity=True`, where a self-score sits at or just under 1.0 instead of
vanishing -- the same shortfall as above, read from the other end: methane's
shape self-similarity measures `0.9896` and Cl2's `0.9863` where ethane's is
exactly `1.0`. Either way the value is nowhere near zero, so on a non-empty set
`shape` stamps `zero_self` false, and so do `combo_norm`, `combo` and `color`
on coloured molecules. The one exception among non-empty sets is a colour
similarity over molecules with no colour features, which self-scores 0.0 and is
stamped `zero_self` true. It is refused anyway: a similarity fails
`is_distance` before `zero_self` is consulted, which is why the two facts are
kept apart. An empty set is stamped true as well, and vacuously so: `pdist`
accepts it, and with no diagonal to measure the stamp comes back true for every
`score_type` in either mode.

The remaining checks are soundness warnings that `allow_nonmetric=True`
overrides: a measure known to violate the triangle inequality, distances
scored on a per-pair feature subset (`missing='ignore'`), and violations found
by the ingress probe.

`activity_landscape()` and `modelability()` take the three refusals above as
they stand, waive the two triangle-inequality warnings without being asked --
which is why they have no `allow_nonmetric` parameter -- and promote
`missing='ignore'` from a warning to a refusal they will not waive. See
[SAR Coherence](#sar-coherence) for why ranking incomparable distances has no
correct reading.

A comparison passed to any of these three functions is held to the same
rules, read from its declared facts rather than from a matrix stamp:
`cluster_report()` refuses a triangle-violating or subset-scored
comparison unless `allow_nonmetric=True`, and the other two waive the
first and refuse the second outright. A comparison has no `metric_probe`
stamp, so that check applies to matrices only.

```python
oecluster.butina(dm, 0.4, allow_nonmetric=True)
```

A matrix built with `SymmetricDistanceMatrix.from_condensed()` is checked at
ingress: values must be finite and non-negative, a square input must
additionally be symmetric to within `rtol=1e-5, atol=1e-8` and have a diagonal
zero to within `3e-2` of the largest distance, and a sample of triples is
tested against the triangle inequality. The probe can only disprove -- finding
no violation leaves `triangle` unknown, and the gate stays out of the way.

```python
dm = oecluster.SymmetricDistanceMatrix.from_condensed(scipy_condensed)
dm.metric_probe      # 'no_violations_found'
dm.is_distance       # 'unknown'
```

The three capability facts -- `is_distance`, `zero_self` and `triangle` --
stay `'unknown'` on that path. There is no comparison to interrogate, and a
caller's assurance is not evidence, so the probe result is the only capability
claim made. What the checks do record is `data_integrity`, stamped
`'complete'`, and the probe's own `metric_probe`, `probe_violations` and
`probe_sampled`. Pass `probe_triples=0` to skip the probe alone, or
`check=False` to skip the value checks and the probe together, which also
leaves `data_integrity` at `'unknown'` since nothing measured it. The refusals
that do not read the numbers still run either way, among them the shape and
length arithmetic, the label count, the masked-array refusal and the
complex-dtype refusal.

Distance matrices written before 5.0.0 record no facts at all. They load with
`is_distance`, `zero_self` and `triangle` all `'unknown'`, and with
`data_integrity` `'unknown'` too, unless the values hold a NaN or an infinity,
when it reads `'nan_present'`. Any loaded file gets that correction: a
`complete` or `unknown` stamp the values contradict reads back as
`nan_present`, while `subset_scored` is kept. The exception is a cross matrix
whose values are not real numbers (strings, complex numbers, timedeltas and so
on), which keeps its stamp whatever it holds. An unknown fact never refuses on
its own, so legacy files cluster as they always did, except for the
non-finite scan, which reads the numbers rather than the stamp and so applies
to them too.

## Comparison Methods

The comparison keyword arguments are forwarded by `pdist()` and `cdist()` to the
selected method.

### Fingerprint

| Parameter | Values | Default |
|-----------|--------|---------|
| `fp_type` | `morgan`, `atom_pair`, `topological_atom_pair`, `topological_torsions` (OEFP); `circular`, `tree`, `path`, `maccs` (OpenEye OEGraphSim) | `morgan` |
| `storage` | `binary`, `count`, `sparse`, `sparse_count` | `binary` |
| `metric` | `jaccard`, `tanimoto`, `dice`, `sokal_sneath`, `matching`, `rogers_tanimoto`, `russell_rao`, `kulsinski`, `sokal_michener`, `euclidean`, `manhattan`, `chebyshev`, `hamming`, `canberra`, `bray_curtis`, `minkowski`, `tversky` | `tanimoto` |
| `numbits` | Fingerprint size in bits | `2048`; OpenEye's default for `circular`, `tree`, `path` |
| `radius` | Morgan radius | `2` |
| `min_distance` | Minimum graph distance: atom pairs, the circular radius, or tree/path bonds | `1`; OpenEye's default for `circular`, `tree`, `path` |
| `max_distance` | Maximum graph distance, read as for `min_distance` | `30`; OpenEye's default for `circular`, `tree`, `path` |
| `torsion_atom_count` | Torsion path length | `4` |
| `use_chirality` | Distinguish stereocenters (`morgan`, `atom_pair`, `topological_torsions`) | `False` |
| `atom_type` | OpenEye atom type expression for `circular`, `tree`, `path`, such as `AtmNum\|Arom\|Chiral` | OpenEye's default |
| `bond_type` | OpenEye bond type expression for `circular`, `tree`, `path`, such as `Order\|Chiral` | OpenEye's default |
| `p` | Minkowski order | `2.0` |
| `tversky_alpha` | Tversky reference weight | `0.5` |
| `tversky_beta` | Tversky fit weight | `0.5` |

Every metric in that list works under the default `similarity=False` except
`tversky`, which has no distance form and requires `similarity=True`.

Family, storage and metric names are matched case-insensitively.
`topological_atom_pair` is an alias of `atom_pair`: OEFP has one atom-pair
generator and it is the 2D graph-distance model. Every OEFP family and storage
combination works except `topological_torsions` with `sparse_count`, for which
OEFP provides no batch kernel.

The OpenEye types `circular`, `tree`, `path` and `maccs` are generated by
OEGraphSim and scored by OEFP, so Tanimoto distances equal
`1 - oegraphsim.OETanimoto` and every metric for binary fingerprints applies.
With `similarity=True` the same holds except that two fingerprints with no
bits set (hydrogen-only molecules) score 0 where `OETanimoto` gives 1;
distances are unaffected. They accept `storage='binary'` only. A width, range or type that is not given
takes OpenEye's default for the type, read from the installed toolkit; with
toolkit 2026.1:

| Type | Bits | Range | Atom type | Bond type |
|------|------|-------|-----------|-----------|
| `circular` | 4096 | radius 0-5 | `AtmNum\|Arom\|Chiral\|FCharge\|HCount\|EqHalo` | `Order` |
| `tree` | 4096 | 0-4 bonds | `AtmNum\|Arom\|Chiral\|FCharge\|HvyDeg\|Hyb` | `Order` |
| `path` | 4096 | 0-5 bonds | `AtmNum\|Arom\|Chiral\|FCharge\|HvyDeg\|Hyb\|EqHalo` | `Order\|Chiral` |
| `maccs` | 166 | fixed | n/a | n/a |

`atom_type` and `bond_type` take OpenEye's type names joined by `|`, or a
preset such as `"DefaultCircularAtom"`; an expression OpenEye cannot parse
raises `RuntimeError` naming it. A value OEGraphSim would replace with one of
its own (a width outside 16-65535, a circular radius above 10, or a tree/path
maximum bond count above 20) raises
`RuntimeError` naming the option, the value requested and the value OpenEye
would use, and so does an input containing an empty molecule. `lingo` is not
supported: its width varies from molecule to molecule.

```python
oecluster.pdist(mols, "fingerprint", fp_type="circular", numbits=2048,
                atom_type="AtmNum|Arom|Chiral")
```

Binary and sparse storage record which features are present; count and
sparse-count storage record how many times each occurs. The seven numeric
metrics -- `euclidean`, `manhattan`, `chebyshev`, `hamming`, `canberra`,
`bray_curtis` and `minkowski` -- read those counts. The other ten are bit-set
coefficients that would binarize their input first, so a counted storage
refuses them and names the numeric alternatives. Counts matter when molecules
differ mainly in how often a feature repeats: binary Morgan fingerprints of
hexadecane and triacontane are identical, putting their Tanimoto distance at
`0.0`, while count fingerprints under `bray_curtis` put them `0.313` apart.

Similarity mode (`similarity=True`) is available for `tanimoto` and `tversky`,
the two metrics with a similarity form. That is the only place `jaccard` and
`tanimoto` differ: their distances are equal to the bit, but only `tanimoto`
can be asked for a similarity. `tversky` goes the other way -- it has no
distance form, so it requires `similarity=True` and refuses the default
`similarity=False` rather than quietly returning a similarity anyway. A
similarity is not a distance, and the clustering entry points refuse one
outright; see [Metric Requirements](#metric-requirements).

Naming an option that the rest of the configuration would ignore raises
`TypeError` naming the ignored option and a way out -- a replacement option
where one exists, and otherwise dropping the option or changing the setting
that made it inapplicable -- rather than accepting a value that has no effect:

```python
oecluster.pdist(mols, "fingerprint", max_distance=2)
# TypeError: max_distance does not apply to fp_type='morgan'; it belongs to
# 'atom_pair', 'circular', 'tree' and 'path'. Use radius instead, or select
# one of those families.

oecluster.pdist(mols, "fingerprint", p=3.0)
# TypeError: p does not apply to metric='tanimoto'; it belongs to
# 'minkowski'. Drop p, or select metric='minkowski'.
```

The rule covers `radius`, `min_distance`, `max_distance`, `torsion_atom_count`,
`atom_type` and `bond_type` against the selected `fp_type`; `numbits` against a
sparse `storage`; and `p`, `tversky_alpha` and `tversky_beta` against the
selected `metric`. `maccs` is a fixed 166-key fingerprint and refuses
`numbits`, `min_distance`, `max_distance`, `atom_type` and `bond_type`.
`use_chirality` is read by `morgan`, `atom_pair` and `topological_torsions`
and refused by the OpenEye types, which take chirality from `Chiral` in
`atom_type` and `bond_type`.
The C++ `FingerprintOptions` struct applies none of these rules: it receives
values rather than argument names and cannot tell a default from a choice.
C++ still speaks first either way -- a family, storage or metric it refuses
outright raises before any of these rules run, so the message names the
problem that has to be fixed first.

**Changed in 5.0.0.** `max_distance` no longer sets the Morgan radius. It is
the atom-pair window only, the Morgan radius is `radius`, and passing
`max_distance` with `fp_type="morgan"` now raises rather than quietly doing
something else. The atom-pair window itself now defaults to OEFP's `1`-`30`
instead of the previous `0`-`2`. That old window discarded every pair more
than two bonds apart, at a cost that grows with the molecule: it leaves
ethanol's three on-bits untouched, but takes aspirin from 68 on-bits to 27,
caffeine from 79 to 30, and hexadecane from 70 to 12. Code that passed
`max_distance=2` for Morgan must pass `radius=2`; code that wanted the old
atom-pair window must ask for it with
`fp_type="atom_pair", min_distance=0, max_distance=2`.

### ROCS

| Parameter | Values | Default |
|-----------|--------|---------|
| `score_type` | `combo_norm`, `combo`, `shape`, `color` | `combo_norm` |
| `color_ff_type` | `1` (ImplicitMillsDean), `2` (ExplicitMillsDean) | `1` |

Distance ranges: combo_norm [0, 1], combo [0, 2], shape [0, 1], color [0, 1].

**A ROCS score is directional, and `pdist` is the one entry point that hides
it.** Scoring a pair makes the first molecule the overlay reference and
searches only the second molecule's conformers, so the two orientations are
two different searches whose answers may differ. They need not: a self-pair,
a duplicate and any genuinely symmetric pair come back the same either way,
which is why the symmetrizing seam runs one search when the two indices are
equal. Measured over three flexible multiconformer molecules at twenty
conformers each, the largest gap between the two orientations is 0.0355 on
`combo_norm`, 0.0710 on `combo`, 0.0660 on `shape` and 0.0010 on `color` --
each on its own scale, and one fixture rather
than a bound. `pdist` stores a single triangle and mirrors it, so it scores
both orientations and keeps the better overlay.

**Scoring both orientations is only half of it.** `OEOverlay` also keeps state
between calls, and that state is not a small perturbation: a phenol with one
atom displaced to 200 A -- accepted input, a fiftieth of the 10,000 A
coordinate-extent guard -- scores 0.546 against benzene on an overlay used for
the first time and saturates at exactly 1.0 on one that has scored anything
before. While `pdist` reused one overlay per worker, which branch a pair got
depended on where it fell in the input order, and permuting three such
molecules moved the matrix by **0.45**. `pdist` therefore builds a fresh
overlay for each search, so the value it stores for a pair is a function of
that pair alone.

`cdist` and a direct `Compare` build their overlays the same way, and for the
same reason: reusing one made a `cdist` cell move between 0.546 and the
saturated 1.0 with the thread count and with where an unrelated molecule sat
in the target list, which no reading of directionality justifies. What they do
keep is the direction. Entry `[i, j]` of a `cdist` block is what `items_a[i]`
finds when it searches `items_b[j]`'s conformers, which is the question a
cross-distance block is asked; taking the better of the two orientations there
would answer a different one.

Measured at `num_threads=1`. On the three-molecule flexible fixture above,
forward against reversed: residual 0.0 on all four score types. On the
displaced-phenol fixture, all six permutations: residual 0.0, against 0.4538
before the fresh overlay. The `cdist` cell above reads 0.546160012 under all
three of the arrangements that used to disagree. The tests assert 1e-6 rather
than equality, because the toolkit does not promise bit-reproducibility and a
tolerance is what that uncertainty deserves.

Clustering is a separate question and this does not settle it. A reproducible
matrix is necessary for reordering not to change labels, not sufficient:
clustering is categorical, so a tie between two equally close candidates can
still fall either way on the algorithm's own tie-breaking. What changed is the
matrix.

`pdist` costs two overlay searches per pair instead of one: over n molecules
it runs n*(n-1) searches rather than n*(n-1)/2, plus the n self-overlays the
comparison takes when it is built, which are unchanged.

Building an overlay per search costs on top of that doubling, and how much
depends on how big the search is, the construction being fixed while the
search is not. `benchmarks/rocs_overlay_reuse.py` measures the two strategies
against each other in a single process -- warmed up, nine repetitions, the two
arms in randomised order within each repetition -- and prints a ratio per
repetition. On 2026-10-16, over the eight flexible molecules it names, the
median of fresh over shared was **1.20 at one conformer, 1.09 to 1.11 at
twenty, and 1.06 at fifty**, with per-repetition ratios spanning 1.00 to 1.26
across all three. Re-run it rather than trusting those numbers on different
hardware.

Either `OEMol` or `OEGraphMol` is accepted, since the comparison snapshots its
own copies, but the choice changes what is computed rather than only what is
accepted. An `OEGraphMol` carries a single conformer, so `BestOverlay` has one
pose to choose from instead of an ensemble. Pass an `OEMol` whenever conformer
search matters. Every molecule still needs real 3D coordinates either way.

**A list may mix the two types, in any order.** Each molecule is read by its
own type wherever it sits -- an `OEMol` with every conformer, an `OEGraphMol` as
its one conformer -- so no element's type changes how another is read. `cdist`
builds one comparison over `items_a + items_b`, and the same holds across its
two sets:

```python
# 0.0 from both: multi keeps its ensemble whatever set A holds, and
# BestOverlay recovers the pose the reference was taken from.
oecluster.cdist([graph_ref], [multi], "rocs", score_type="shape")
oecluster.cdist([mol_ref], [multi], "rocs", score_type="shape")

# 0.238: multi is the reference here, and only the fit's conformers are
# searched, so multi is overlaid as its active conformer.
oecluster.cdist([multi], [graph_ref], "rocs", score_type="shape")
```

`multi` is a three-conformer `OEMol`, and `mol_ref` and `graph_ref` are the same
non-active conformer of it as an `OEMol` and as an `OEGraphMol`. The 0.238 comes
from the direction described above, not from the input type:
`cdist([multi], [mol_ref])` returns the same number, and `pdist` over either
pair returns 0.0, because it scores both orientations and keeps the better.

Earlier releases let the first element decide how the whole list was read. An
`OEGraphMol` there reduced every later `OEMol` to its active conformer with no
error -- the first call above returned 0.238 -- and the reverse ordering raised
`TypeError`. A mixed list can therefore score differently than it did then.

### Superpose

| Parameter | Values | Default |
|-----------|--------|---------|
| `method` | `global_carbon_alpha`, `global`, `ddm`, `weighted`, `sse`, `sitehopper` | `global_carbon_alpha` |
| `score_type` | `auto`, `rmsd`, `tanimoto`, `patch_score` | `auto` |
| `predicate` | oeselect atom selection expression | empty |
| `ref_predicate` | Reference atom selection override | empty |
| `fit_predicate` | Fit atom selection override | empty |

Accepts molecules directly or design units; design units are converted to their
protein components automatically. Use `method="sitehopper"` for binding-site
patch-score comparison.

### Descriptor

| Parameter | Values | Default |
|-----------|--------|---------|
| `sources` | `openeye`, `mordred`, `rdkit` | `["openeye"]` |
| `columns` | Explicit column names | every numeric column of the selected sources |
| `groups` | Descriptor group names | none |
| `metric` | `euclidean`, `manhattan`, `chebyshev`, `hamming`, `canberra`, `bray_curtis`, `minkowski`, `standardized_euclidean`, `seuclidean`, `mahalanobis` | `standardized_euclidean` |
| `variances` | Explicit per-column variances for `standardized_euclidean` | fitted from the input |
| `inverse_covariance` | Explicit inverse covariance for `mahalanobis` | fitted from the input |
| `missing` | `complete_case`, `propagate`, `ignore` | `complete_case` |
| `p` | Minkowski order, `metric="minkowski"` only | `2.0` |

`variances` and `inverse_covariance` are mutually exclusive, and each is
refused on a metric it does not belong to -- `variances` outside
`standardized_euclidean`/`seuclidean`, `inverse_covariance` outside
`mahalanobis`. Any of `sources`, `columns`, `groups`, `variances` and
`inverse_covariance` passed as an *empty* sequence is refused rather than
silently read as "not supplied", because emptiness is how the native layer
encodes an absent override; omit the keyword to take the default.

`p` belongs to `minkowski` alone and is refused on every other metric,
including the default `standardized_euclidean` and the `seuclidean` alias,
rather than being accepted and ignored:

```python
oecluster.pdist(mols, "descriptor", metric="euclidean", p=3.0)
# TypeError: p does not apply to metric='euclidean'; it belongs to
# 'minkowski'. Drop p, or select metric='minkowski'.
```

The rule covers every Python entry point that builds a descriptor
comparison, not only `pdist()`, `cdist()` and the `DescriptorComparison`
constructor. The clustering, selection and diversity entry points reach the
same descriptor validation through `comparison="descriptor"`, so `butina()`,
`k_medoids()`, `maxmin_select()`, `circles()`, `sphere_exclusion()`,
`knn_graph()`, `jarvis_patrick()`, `leiden()`, `vendi_score()`,
`logdet_diversity()`, `modelability()`, `activity_landscape()`, `dbscan()`,
`hdbscan()`, `agglomerative()` and `cluster_report()` refuse it too. The
list is given rather than a count, which would drift the moment another
entry point takes descriptor options. C++ still speaks first: a metric that is unknown or
unavailable on this surface raises `RuntimeError` before the `p` rule runs,
so the message names the fault that has to be fixed first. No precedence
against the source, column and group checks is promised in either direction,
because supplying `variances` or `inverse_covariance` resolves the schema
earlier and moves them. The rule is this layer's, not the struct's: a
`DescriptorOptions` built through the raw `oecluster.oecluster` bindings
(see [Advanced C++ Binding Access](#advanced-c-binding-access)) reaches the
comparison without it, and `p` is inert there rather than refused, because
`DescriptorOptions::p` is a plain `double` with a default and C++ cannot tell
"not supplied" from "supplied as the default".

`mahalanobis` scores `(A + A.T) / 2` whatever `inverse_covariance` holds, so
an asymmetric matrix is reinterpreted rather than used as given: `[[2, 1],
[0, 2]]`, its transpose and the symmetrization all return bit-identical
distances. That substitution is now reported. The Python layer performs it
and issues a `UserWarning` naming one offending entry pair with both of its
values:

```python
import numpy as np
oecluster.pdist(mols, "descriptor", metric="mahalanobis",
                inverse_covariance=np.array([[2.0, 1.0], [0.0, 2.0]]),
                columns=["MolecularWeight", "XLogP"])
# UserWarning: inverse_covariance is not symmetric: entry [0][1] is 1.0 but
# [1][0] is 0.0. The mahalanobis metric scores (A + A.T) / 2, and that is
# what has been used here in place of the matrix supplied. ...
```

It is a warning rather than a refusal, and the C++ validator does not refuse
for asymmetry at all: no tolerance separates a caller's mistake from the
round-off of a real inverse, because a perturbation below any band can still
move a distance arbitrarily far in relative terms. Pass `(A + A.T) / 2`
yourself if the symmetrization is what you meant, or mirror the entries you
filled if it is not. An entry pair is reported when it differs by more than
`1e-6` of its own Cauchy-Schwarz scale, `sqrt(|Aii|) * sqrt(|Ajj|)`, or when
one side is exactly zero and the other exceeds `1e-6/n` of that scale, which
catches a half-filled triangle that the magnitude rule alone cannot see.
Inverting a well-conditioned covariance stays well under that band; past a
condition number of about `1e11` a legitimate inverse does warn, which is
harmless, since the message reports a substitution rather than an error. A
non-square length or a non-finite entry is left to the refusal that owns it,
and the warning never displaces a refusal about the descriptor options it is
itself describing. It is not ordered against validation that happens later in
the calling entry point: under `-W error` a warning about `inverse_covariance`
will stop a call that would otherwise have failed on, say, `num_threads`,
because that filter makes the first warning fatal by design.

`seuclidean` is an alias of `standardized_euclidean`. A column is dropped for
its variance only where a variance is being fitted -- `standardized_euclidean`,
`seuclidean` and `mahalanobis` -- and only when that fit actually runs: over
`["CCO", "CCC"]` those three metrics lose `HeavyAtomCount`, `FractionCsp3`,
`AromaticRingCount` and `RotatableBondCount` that way, while `euclidean`,
`hamming` and the other raw metrics keep all eleven openeye columns. Supplying
`variances=` or `inverse_covariance=` skips the fit, so the selection is used
exactly as given and nothing is dropped for variance even on a fitted metric.

The reason recorded with a drop says what the layer was able to establish, and
each one asks something different of the caller:

- `insufficient-data` -- the column had a value in fewer than two molecules, so
  no variance was ever measured. Nothing is yet known about the column itself;
  supply more molecules on which the descriptor is defined.
- `non-finite-variance` -- the fitted variance is not finite, and that is the
  whole of what the layer established. The values themselves may be finite: an
  accumulation over values spanning a wide magnitude range can overflow on its
  own. The two cases need different remedies, and telling them apart takes the
  second call below.
- `zero-variance` -- a variance was measured and came out zero or negative. The
  column is constant over these molecules and carries no signal, so there is
  nothing to recover: leave it out, or pass molecules it separates.

That second call runs over the dropped column alone.
`descriptor_excluded_indices` reports the rows `missing="complete_case"` would
drop. The package does not re-export it, so it is reached through the raw
bindings (see [Advanced C++ Binding Access](#advanced-c-binding-access)), and
`columns` on a raw `DescriptorOptions` takes a `StringVector` rather than a
list:

```python
raw = oecluster.oecluster
opts = raw.DescriptorOptions()
opts.sources = raw.StringVector(["rdkit"])
opts.columns = raw.StringVector(["BCUT2D_MWHI"])
rows = list(raw.descriptor_excluded_indices(mols, opts))
```

`sources` has to be the same list, in the same order, as the request the drop
came from. Narrowing without it resolves nothing: a column name is looked up in
the schema those sources build, and `DescriptorOptions` defaults to
`["openeye"]`, so the call above with the default raises `RuntimeError: Unknown
descriptor column: BCUT2D_MWHI`. That is the likely case rather than a corner
one, since `rdkit` is the source that emits present NaNs in practice. Order
matters because OEFP deduplicates canonical-equivalent descriptors first-wins:
openeye's `MolecularWeight` and mordred's `MW` carry the same identity, so
`["openeye", "mordred"]` keeps the first name and `["mordred", "openeye"]` the
second. The surviving column is the same quantity either way, but it is called
something different, and the name the drop was reported under no longer
resolves. A `groups` selection is deliberately not carried -- replacing it
with the one column is the narrowing. Nothing else in `DescriptorOptions`
moves the answer: `metric`, `missing`, `p` and the two overrides can only turn
the call into a refusal.

An empty `rows` settles it: every value in that column was present and finite,
so the accumulation is what overflowed, and the column has to be rescaled or
left out of `columns=`. A non-empty `rows` says less than it looks. It is one
undifferentiated row mask over the columns asked for -- a row enters it for an
absent value exactly as it does for a non-finite one, and the result does not
say which of the two was found. Narrowing `columns` to the dropped column is
what makes the answer about that column at all: over the original selection the
same call also returns rows that some other column is merely missing.

One further reason, `non-numeric`, is reserved and cannot appear in `dropped`
today. oecluster counts Bool, Int and Float columns as numeric, and every
descriptor source it can build -- `openeye`, `mordred` and `rdkit` -- emits
only those kinds. The handling is kept against OEFP adding a source that emits
another.

`descriptor_statistics()` has no metric to key on and fits regardless, so it
reports those same four as `zero-variance` over that pair and leaves them out
of its `columns`. Its `dropped` list and a raw-metric comparison's
`DroppedColumns()` therefore disagree over the same molecules, and the
difference reaches the distances rather than staying in the metadata:
`pdist(mols, "descriptor", metric="hamming")` scores `["CCO", "CCC"]` at
`0.636364` over all eleven columns, and the same call restricted to the
`columns` that `descriptor_statistics()` hands back scores `1.0` over the seven
the fit left.

The drops are readable as `(name, reason)` pairs from `descriptor_statistics()`
under its `dropped` key, and from a prebuilt `DescriptorComparison` through
`DroppedColumns()` and `DroppedReasons()`; `pdist()` does not carry them in
`params`.

Descriptor columns span wildly different scales, so the default metric
standardizes each by the variance fitted over the molecules passed in. That
fit is data-dependent: the same pair of molecules gets a different distance in
a different set. Pass `columns=` and `variances=` from
`descriptor_statistics()` to fix the scaling across runs. Both have to travel
together, because the values are matched to columns by position, and so does
the same `sources=` the statistics were fitted over.

```python
stats = oecluster.descriptor_statistics(mols)
dm = oecluster.pdist(mols, "descriptor",
                     columns=stats["columns"], variances=stats["variance"])
```

`missing` controls what happens to a molecule whose descriptor value is
absent. `complete_case` (the default) drops those molecules before computing
anything and records them in `params["excluded_items"]` as
`[index, "missing-descriptor"]` pairs, indexed against the list as passed. On
the `cdist()` path each side is filtered against its own indices and reported
separately, under `params["excluded_items_a"]` and
`params["excluded_items_b"]`; a side that lost nothing gets no key at all.
`propagate` keeps every molecule and lets the absence flow into the distances
as NaN; it stamps `data_integrity` as `'nan_present'` on the strength of the
policy, whether or not a NaN actually reached the matrix, and the clustering
entry points refuse that with no override available. `ignore` scores each pair
over the features both molecules have, which produces distances that are not
mutually comparable; it stamps `'subset_scored'`, which the clustering entry
points refuse unless `allow_nonmetric=True`. An observed NaN outranks that
stamp: a value that is present but not finite is not skipped, and takes
`data_integrity` to `'nan_present'` under `ignore` too. `ignore` is not
available with `standardized_euclidean` or `mahalanobis` at all, since their
fitted transforms mix columns and a per-pair subset of them is incoherent.

### RMSD

| Parameter | Values | Default |
|-----------|--------|---------|
| `overlay` | Superpose before measuring | `False` |
| `automorph` | Minimize over graph automorphisms | `True` |
| `heavy_only` | Ignore hydrogens | `True` |
| `expand_conformers` | Expand multi-conformer inputs into one item per pose | `True` |

Compares poses of one molecule. Every input must share a topology and carry
coordinates, and a mismatch raises rather than returning the `-1.0` that
`OERMSD` reports for it. Use `rocs` to compare different molecules by shape.
With `expand_conformers` left on, a multi-conformer `OEMol` becomes one item
per conformer, labeled `"<title>:conf<n>"` with `mol_<index>` standing in for
an empty title; the caller's molecules are never modified.
`expand_conformers` is a `pdist()`/`cdist()` keyword only -- the
`RMSDComparison` factory takes the molecules exactly as passed.

### MCS

| Parameter | Values | Default |
|-----------|--------|---------|
| `search_mode` | `"approximate"`, `"exhaustive"` | `"approximate"` |
| `match_level` | `"default"`, `"exact"`, `"loose"` | `"default"` |
| `max_matches` | Matches one directed search may enumerate | `1024` |

Scores the maximum common substructure as Tanimoto over matched bonds:
`c / (|A| + |B| - c)` with `c` the matched-bond count and `|A|`, `|B|` the two
hydrogen-suppressed snapshots' bond counts. The distance is one minus that.
`similarity=True` is supported, unlike `rmsd`.

Coordinates are never read, so molecules parsed from SMILES need no embedding
step and a multi-conformer `OEMol` is scored once rather than once per pose.
Either `OEMol` or `OEGraphMol` is accepted, since the comparison snapshots its
own copies. Hydrogens are always suppressed, isotopic ones included, so a
deuterated analogue scores as identical to its parent. Molecules with no bonds
after suppression -- methane, water, argon -- are refused at construction,
because bond Tanimoto has a zero denominator for them rather than an extreme
value.

Suppression folds a hydrogen into the implicit hydrogen count of the atom it
hangs off, so a hydrogen stays explicit when that fold has nowhere to go: when
it has no single owner, being bonded to two atoms, or when it carries a formal
charge, which an implicit count cannot hold. Diborane keeps both bridging
hydrogens and is scored on its four B-H bonds, having no heavy-atom bonds at
all; it is accepted rather than refused, because the zero-bond check counts the
snapshot's bonds and it has four. `[H-][Li+]` is the charged case: it keeps its
hydride and is accepted, where neutral `[H][Li]` suppresses to nothing and is
refused. Molecular hydrogen is the degenerate case -- with no heavy atom in the
component, one hydrogen absorbs the other and survives as its owner, leaving
`[H][H]` with no bonds and so refused. Isotope is not a survival cause once
`retainIsotope` is false -- perdeuterated benzene suppresses to the same
six-bond ring as benzene, which is why it scores 1.0 against its parent.
Drug-like input has none of these, so the denominator is a heavy-atom bond
count in practice but not by construction.

**Mixing `OEMol` and `OEGraphMol` is accepted in any order**, in one list or
across `cdist`'s two sets, because each molecule is read by its own type, as
`rocs` documents above. MCS never reads coordinates, so the type changes nothing
about the score either:

```python
# 0.143 = 1 - 6/7, benzene against toluene, from both calls.
oecluster.cdist([graph_mol], [oemol], "mcs")
oecluster.cdist([oemol], [graph_mol], "mcs")
```

Earlier releases refused the second call, and `pdist([oemol, graph_mol], "mcs")`
with it, because the first element decided which lists were accepted.

`match_level` chooses how strictly atoms and bonds must correspond: `"loose"` is
atomic number only with bonds unconstrained, so benzene matches cyclohexane
completely; `"default"` is OEChem's own pair of expressions, under which those
two share nothing; `"exact"` adds ring membership, hydrogen count, degree, and
strict rather than lenient formal charge.

`"default"` already constrains bond order, so `"exact"` does not add it: ethane
against ethene scores 1.0 under `"loose"` and 0.0 under `"default"`. Ring
membership is the addition that surprises -- cyclohexane against hexane scores
0.83 under `"default"` and 0.0 under `"exact"`. The exact preset also sets
OEChem's isotope and chirality bits, but neither was observed to change a score:
isotope matching is directional, an unlabelled pattern matching a labelled
target, and the comparison takes the larger of the two directions, so 13C-butane
against butane scores 1.0 at every level. Do not rely on `"exact"` to separate
stereoisomers or labelled analogues.

`search_mode` deliberately inverts the toolkit's own default. Exhaustive search
genuinely finds larger matches on rigid polycyclic and sugar-like input: in a
120-pair scan it won on eleven of the 118 pairs that completed, by one to three
bonds, while the other two exhaustive searches passed four seconds and were
abandoned. But it costs one to three orders of magnitude, and it is not
uniformly better: on erythromycin against azithromycin, a 53-bond against
54-bond macrolide pair, it took 16.2 s and matched 50 bonds where approximate
took 8.5 ms and matched 51. Exhaustive mode also prints `Warning: MCS search
truncated` to OpenEye's process-global error stream, once per truncated
directed search and so up to twice per pair, which at 500,000 pairs is unusable
output; the library does not redirect that stream, because doing so would
silence warnings from the caller's own unrelated OpenEye code.

There is **no metric guarantee**. No triangle-inequality violation appeared in
74,400 ordered triples across three molecule sets, one of them built to stress
transitivity, and the thinnest observed margin was 1.0000 against 1.1444. But
the inclusion-exclusion bound that a genuine set intersection satisfies was
violated 66 times over 59,280 triples, so the Jaccard metric proof is
unavailable rather than merely unattempted. The matrix therefore reports
`triangle` as `"unknown"`, which every entry point accepts without
`allow_nonmetric=True`. To check the property empirically on your own data, use
`SymmetricDistanceMatrix.from_condensed(..., probe_triples=N)`, which samples
triples and stamps `metric_probe`. Five entry points gate on that stamp --
`butina`, `dbscan`, `hdbscan`, `agglomerative` and `cluster_report` -- and
refuse a matrix stamped `violations_found` unless you pass
`allow_nonmetric=True`; `k_medoids`, `activity_landscape` and `modelability`
do not gate on metric facts and accept it either way.

**Cost.** An order-of-magnitude planning estimate, not a measurement. No
`pdist` run at this size has been executed.

| quantity | 1,000 molecules, approximate, drug-like |
|----------|------------------------------------------|
| pairs / searches | 499,500 / 999,000 |
| search time | ~400 s |
| search construction, 0.287 ms each | ~287 s |
| total, single-threaded | ~11.5 min |
| total, 8 threads (thread-safe pool mode) | ~90 s |
| peak memory added by per-clone molecule copies | ~79 MB |

Two caveats travel with those numbers. The per-search figures come from small
drug-like inputs and scale steeply with molecule size -- the erythromycin
against azithromycin pair above is 8.5 ms in approximate mode, about twelve
times the 0.691 ms mean the microbenchmark measured. And the 8-thread row
assumes linear scaling, which was never measured. Use `fingerprint` for large
sets and `mcs` for focused series.

Under a thread-safe pool mode, memory grows as `num_threads x n x 10.4 KB`,
because each worker holds private copies of the molecules rather than sharing
one set. That is the one cost here that grows with thread count instead of
shrinking. Under an unsafe pool mode `mcs` runs one worker with one clone's
copy (see [Concurrency](#concurrency)); no timing for that mode was measured,
so the table above does not cover it.

Every measured number in this section is recorded in
[MCS Comparison Measurements](mcs-measurements.md), together with what was
measured and whether the inputs survive well enough to re-derive it. Several do
not.

## Storage Backends

`pdist()` selects the backend from its keywords: dense by default, sparse when
`cutoff` is set, and memory-mapped when `output` is a path. The backends are
also available directly as `DenseStorage`, `MMapStorage`, and `SparseStorage`
for advanced use through the lower-level API. With no `output`, `pdist()`
raises `ValueError` when `cutoff > 0` is combined with `similarity=True` on a
named comparison, or with a prebuilt comparison object that reports
similarities, because the cutoff would discard the high similarities.

| Backend | Use case | Memory |
|---------|----------|--------|
| `DenseStorage` | Default full pairwise matrix | O(N^2) in memory |
| `MMapStorage` | Full pairwise matrix backed by a file | O(N^2) on disk |
| `SparseStorage` | Cutoff-filtered results | Stored entries only |

All backends use scipy-compatible condensed distance-matrix indexing.

Reached directly, `Get` and `Set` refuse a pair they cannot address: an index
at or beyond `NumSamples()` on either, and the diagonal on `Set`, which owns no
stored slot because `Get` answers `i == j` from a shortcut rather than from
memory. Both surface as `RuntimeError`.

## Advanced C++ Binding Access

Most users do not need this section. The generated SWIG wrapper is available as
`oecluster.oecluster` and the compiled extension as `oecluster._oecluster` for
users who need direct access to the C++ options and classes. The comparison
wrappers -- `DescriptorComparison`, `FingerprintComparison`, `MCSComparison`,
`RMSDComparison`, `ROCSComparison` and `SuperposeComparison` -- are on the
top-level package, and so are many of the option structs, among them
`PDistOptions`, `ButinaOptions` and `FingerprintOptions`. Others are not,
`ClusterReportOptions` and `RMSDOptions` among them. Reach those through
`oecluster.oecluster`, or let the wrapper build them from keywords. Which
structs fall on which side moves as new metrics are added, so read the split
off the installed package rather than off a list here:

```python
import oecluster

raw = oecluster.oecluster
print([n for n in dir(raw)
       if n.endswith("Options") and not hasattr(oecluster, n)])
```

## Exceptions

Invalid arguments raise standard Python exceptions with a descriptive message.
Among the causes: an unknown comparison or representative method name and a
`"highest_neighborhood"` request without a `threshold` raise `ValueError`. A
sparse matrix passed where complete distances are required splits by where the
refusal lives. `hdbscan`, `agglomerative`, `cluster_report`,
`activity_landscape` and `modelability` check the storage
in the Python layer and raise `ValueError`; `rank_representatives` and
`select_representatives` have no such pre-check and refuse from the C++ layer
with `RuntimeError`, which is also how a refusal from that layer usually
surfaces.

`cluster_report` raises `MemoryError` where the C++ layer reports a memory
condition rather than a bad argument: a failed allocation in the pair-rank
stage, and a pair or couple count that would exceed the integer holding it.

`TypeError` covers argument misuse, and is the usual outcome of the
explicitness rules described under [Fingerprint](#fingerprint): an argument
named where the rest of the configuration would ignore it, an argument of the
wrong type, and an unrecognized keyword all raise it.
