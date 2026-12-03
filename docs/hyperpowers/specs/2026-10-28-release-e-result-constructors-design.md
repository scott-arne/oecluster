# Release E (5.30.0): result constructors take integers only

**Status:** design approved in chat on 2026-10-28; revised after Codex spec review rounds 1 and 2 (round 2: SHIP).
**Base:** master `0c9b326` (v5.29.0).
**Proposed branch:** `fix/release-e-result-constructors`.
**Version:** 5.30.0, a minor release. The exported result constructors start refusing values they silently truncate, parse or reinterpret today. 5.23.1 (which shipped 5.23.0's changes; 5.23.0 was never published), 5.28.0 and 5.29.0 set the precedent that turning silent acceptance into an error is a minor change.
**Source:** residual C-R8 in `~/.cache/hyperpowers/triage/oecluster-backlog-2026-10-12/INVENTORY.md` (release D section). The user chose C-R8 alone, widened to every caller-facing coercion in the result constructors. The sites below come from reading every constructor, not from the residual row alone.

## 1. Scope

`ClusteringResult` and its eleven exported subclasses (ten in `python/oecluster/__init__.py`, plus `ConsensusResult`) are public and user-constructible; callers build them by hand to feed `cluster_report`, `isim_report`, `sar_coherence`, `consensus` and `partition_agreement`. Their constructors coerce caller data with `np.asarray(..., dtype=np.intp)`, `int()`, `bool()` and `str()`, and each of those changes a bad value into a plausible one:

- `ClusteringResult([0.9, 1.7, -1.2], [[0.9], [1.7]])` stores labels `[0, 1, -1]` and clusters `((0,), (1,))`.
- `ClusteringResult(['1', '0'], [['1'], ['0']])` parses both into integers.
- `KMedoidsResult([0, 1], [[0], [1]], medoids=[0.5, 1.5], n_iterations=2.9)` stores medoids `(0, 1)` and `n_iterations` 2.
- `KMedoidsResult(..., converged="False")` stores `converged == True`.
- `MurckoResult(..., scaffolds=[None])` stores the scaffold `"None"`.

The library's own bare-label path already refuses all of these: `_agreement_labels` (`python/oecluster/__init__.py:~5304-5333`) coerces each label with `operator.index`. Result objects are the one place that still truncates.

| Class (file `python/oecluster/__init__.py` unless noted) | Field | Today | Release E |
|---|---|---|---|
| `ClusteringResult` (`:~2022-2037`) | `labels` | `np.asarray(list(labels), dtype=np.intp)` | the index rule, stored as an `intp` array |
| `ClusteringResult` | each member of each cluster | `int(member)` | the index rule, stored as Python ints in tuples |
| `DBSCANResult` (`:~2104-2107`) | `core_sample_indices` | `int(i)` | the index rule |
| `AgglomerativeResult` (`:~2155-2165`) | each `children` pair's two entries | `int(left), int(right)` | the index rule |
| `AgglomerativeResult` | `cluster_sizes` | `int(size)` | the index rule |
| `BitBirchResult` (`:~2196-2200`) | `cluster_sizes` | `int(size)` | the index rule |
| `KMedoidsResult` (`:~2226-2232`) | `medoids` | `int(medoid)` | the index rule |
| `KMedoidsResult` | `n_iterations` | `int(n_iterations)` | the index rule (scalar) |
| `KMedoidsResult` | `converged` | `bool(converged)` | `_flag(converged, "converged")` (`:~803`) |
| `SphereExclusionResult` (`:~2275-2279`) | `centers` | `int(center)` | the index rule |
| `JarvisPatrickResult` (`:~2379-2384`) | `k`, `kmin` | `int()` | the index rule (scalar) |
| `LeidenResult` (`:~2415-2424`) | `iterations`, `k` | `int()` | the index rule (scalar) |
| `LeidenResult` | `objective` | `str(objective)` | the string rule |
| `MurckoResult` (`:~2473-2478`) | each entry of `scaffolds` and `cluster_scaffolds` | `str(scaffold)` | the string rule |
| `ConsensusResult` (`python/oecluster/_consensus.py:~263`) | `labels`, members | inherited | inherited from `ClusteringResult` |

Out of scope, unchanged:
- float fields, which keep `float()` or `np.asarray(..., dtype=np.float64)`: `KMedoidsResult.cost`, `LeidenResult.quality` and `resolution`, `HDBSCANResult.probabilities`, `AgglomerativeResult.distances`, `ConsensusResult`'s `agreement`;
- fields with no integer, flag or string coercion: `excluded` (copied as lists), `BitBirchResult.centroids`, `native_owner`, and `ConsensusResult`'s other keyword fields (`records` is materialized as a tuple and `item_consensus` made read-only in place, as today);
- range and structure: no check that labels are at least -1, that members are non-negative or unique, or that labels and clusters describe one partition (user decision, §2). `cluster_report` and `isim_report` keep refusing an inconsistent partition through `validate_report_partition` (`src/clustering/ReportCommon.cpp:~172`);
- `CirclesResult`, `VendiResult` and `LogDetResult`, which store their arguments without coercion;
- `_native_clustering_result` (`:~4645`), which converts an already-constructed result and so receives only integers after this release;
- B-6 and the oefp hand-backs.

## 2. Decisions (user, 2026-10-28)

1. Scope: C-R8 only.
2. Breadth: every caller-facing coercion in the result constructors (the table in §1). Structural checks (ranges, uniqueness, partition agreement) are not added.
3. Version 5.30.0.

## 3. Design

### 3.1 The index rule

One private helper coerces every integer field in §1's table. It follows `_agreement_labels`: each element goes through `operator.index`, one at a time, in iteration order.

- **Accepted:** Python ints, Python bools (`operator.index(True) == 1`), numpy integer scalars, 0-d integer arrays, and any object whose `__index__` returns an int. The stored value is what `operator.index` returned.
- **Refused with `TypeError`:** anything `operator.index` refuses, including Python and numpy floats, `str` (so a numeric string), `bytes`, `None`, `Decimal` and `Fraction`. On NumPy 2.3 and later this includes `numpy.bool_`, and so every element of a boolean array; earlier NumPy reads it as 0 or 1 with a `DeprecationWarning` (NumPy 2.3.0 release notes, gh-28254). The message names the field and the position of the offending element, for example `labels must contain integers; element 2 is float`. For a scalar field it names the field and the type, for example `n_iterations must be an integer, not float`. The `TypeError` is chained from `operator.index`'s.
- **Containers.** The sequence fields are `labels`, `clusters` and each cluster in it, `core_sample_indices`, `children` and each pair in it, both `cluster_sizes`, `medoids`, `centers`, and (under §3.2) `scaffolds` and `cluster_scaffolds`. Each raises `TypeError` naming the field (and, for a cluster or a pair, its position) when given:
  - a `collections.abc.Mapping`, because iterating one yields its keys (`_agreement_labels` refuses a mapping for the same reason);
  - a `str`, `bytes` or `bytearray`, because iterating one yields characters or small ints (`labels=b"\x00\x01"` stores `[0, 1]` today, and `scaffolds="ab"` stores `("a", "b")`);
  - a value that is not iterable.
- **`children` pairs.** Each pair must yield exactly two entries; a pair with any other count raises `ValueError` naming `children` and the pair's position (today the unpacking `ValueError` names no field). Both entries follow the index rule.
- **Nesting.** An element that is itself a sequence or an array is refused by the index rule, so nested or 2-D `labels` (`[[0], [1]]`, or a 2-D integer array, whose rows are 1-D arrays) raise `TypeError`. Today they are stored as a 2-D label array.
- **Object arrays.** An object-dtype array is a sequence like any other: each element goes through `operator.index`, so `np.array([1, np.int64(2), index_only], dtype=object)` is accepted and `np.array([1, 2.5], dtype=object)` is refused at element 1.
- **Refused with `ValueError`:** a label `operator.index` accepts but `intp` cannot hold, naming the field (`labels must contain integers that fit a numpy intp`). Today this escapes as numpy's `OverflowError`. Members, sizes, centers, medoids, indices and scalar fields are stored as Python ints, as today, so they have no width limit and no such refusal.
- Labels are stored as a writable `intp` array, as today (`ConsensusResult`'s documentation relies on writability). Clusters stay a tuple of tuples of Python ints; the other sequence fields stay tuples of Python ints; `children` stays a tuple of 2-tuples.
- Sequences may be any iterable, as today (the constructors accept generators). A sequence field is consumed once.
- No order of refusal across fields is promised; within one field, the first offending element in iteration order is reported.

Cost (measured on the development machine, 2026-10-28): element-by-element `operator.index` over 1,000,000 Python ints measured 25 ms, against 18 ms for today's `np.asarray(list(labels), dtype=np.intp)`; over a 1,000,000-element `int64` array it measured 54 ms. No fast path is added. A vectorized dtype check would disagree with `operator.index` on boolean and object arrays, and the measured cost does not justify a second rule.

### 3.2 The string rule

`LeidenResult.objective` and each entry of `MurckoResult.scaffolds` and `cluster_scaffolds` must be a `str` instance; anything else raises `TypeError` naming the field (and, for the sequences, the position). A `str` subclass is accepted and stored as a plain `str` holding the same characters, so a subclass's overridden `__str__` or other methods never reach the result (for example by storing `str.__str__(value)`, which copies a subclass instance into an exact `str`). The sequence fields refuse a mapping, as in §3.1. `numpy.str_` is a `str` subclass and is accepted.

### 3.3 `converged`

`KMedoidsResult` passes `converged` through the existing `_flag` helper with the argument name `"converged"`, as the entry points do for their boolean options. `_flag` refuses a `str` with `TypeError` and passes every other value through `bool()`, so `0`, `1`, `None` and `numpy.bool_` behave as today.

### 3.4 Library-built results

Every entry point builds its result from native vectors that hold integers and strings, directly or through Python lists of the values it read from them (sphere exclusion, Jarvis-Patrick and Leiden, `:~7900`, `:~8037`, `:~8247`), and `consensus` builds its labels with numpy integer arrays (`python/oecluster/_consensus.py:~236-238`, `:~446-470`). The full suite is the check that none of them passes a value the rules refuse. Library output does not change.

Four existing tests build a `ClusteringResult` with column-shaped labels to reach a downstream refusal: `tests/python/test_stability.py:~564-581` (two tests, "one-dimensional") and `tests/python/test_consensus.py:~394-416` (a member and a method result, "one-dimensional"). Release E refuses those labels at construction. Each test instead builds its result as a test-local subclass of `ClusteringResult` constructed with valid 1-D labels whose `labels` property returns the column-shaped array, so the downstream refusals stay covered. (Setting `labels.shape` in place is deprecated in NumPy 2.5, and the tests must not reach into `_labels`.)

### 3.5 Documentation

- `ClusteringResult.__init__`'s docstring states the index rule for `labels` and `clusters` and gains `:raises TypeError:` and `:raises ValueError:` lines. Each subclass constructor with a field in §1's table documents its own refusals, in a docstring on its `__init__` (adding one where none exists) or in the class docstring, whichever the class already uses for its parameters.
- `docs/python-api.md`, Clustering section (`:~150-170`): one sentence that a result built by hand takes integer labels and members, refused with `TypeError` otherwise, as `partition_agreement` and `sar_coherence` already refuse non-integer bare labels.
- Two statements already contradict the writable-label contract that `docs/python-api.md:~1843-1849` states correctly: `ClusteringResult`'s class docstring ("Results are read-only", `python/oecluster/__init__.py:~2018`) and `README.md:~358-359` ("read-only `labels`"). Correct both to say what is true: the properties cannot be rebound, and `labels` is a writable array.
- Grep `docs/`, `README.md`, `python/oecluster` docstrings and comments for any other statement of the constructors' coercion (for example "normalizes labels") and fix each stale copy.

### 3.6 CHANGELOG and version

- A `## [5.30.0]` section under **Changed**: the constructors of `ClusteringResult` and its subclasses refuse a non-integer label, member or integer field with `TypeError`, where they truncated a float, parsed a numeric string, or (for `converged`) read any non-empty string as true, and refuse a non-`str` objective or scaffold where they converted it with `str()`. Name the fields. Say that results returned by oecluster's own functions are unchanged, that a mapping, a `str` or `bytes` value where a sequence belongs, and nested or 2-D labels are refused, and that a label too wide for `intp` now raises `ValueError` where it raised numpy's `OverflowError`. Give the NumPy 2.3 qualifier for `numpy.bool_`.
- Every "before" claim is checked against master `0c9b326`.
- Bump the version with `vrzn bump minor -y`.

## 4. Release

Each step needs the user's go-ahead:
1. merge as the user chooses (push the branch and run `gh workflow run build-wheels.yml --ref fix/release-e-result-constructors`, or merge locally as in releases C and D);
2. push master and run `gh workflow run build-wheels.yml --ref master` (master CI is dispatch-only; a push does not start it);
3. run a clean-export docs-check;
4. tag `v5.30.0`, and confirm the files on PyPI.

## 5. Tests

Every test below must fail on master `0c9b326` unless the table says it guards existing behaviour. They go in `tests/python/test_clustering_result.py`, which holds the base class's existing construction tests.

| Item | Test | Fails today? |
|---|---|---|
| Index rule, refusals | For each sequence field in §1's table (labels, a cluster member, `core_sample_indices`, a `children` entry, both `cluster_sizes`, `medoids`, `centers`) and each scalar field (`n_iterations`, `k` and `kmin`, Leiden's `iterations` and `k`): a Python float, a `numpy.float64`, a numeric string, numeric `bytes` (`b"1"`), `None`, a `Fraction` and a `Decimal` each raise `TypeError` whose message names the field. | Yes: each is truncated or parsed today (`np.asarray([b"1"], dtype=np.intp)` and `int(b"1")` both give 1), except `None`, which `int()` and numpy already refuse with a message that names no field. Where `int()` already raises for a value, the row still fails today on the message. |
| Index rule, acceptance | For each field above: a Python int, `True`, a `numpy.int32`, a `numpy.uint64` that fits, a 0-d `int64` array and an `_IndexOnly` object (as in `tests/python/test_integer_arguments.py`, whose `__index__` returns a legal value and whose `__int__` raises `AssertionError`) are accepted, and the stored value equals `operator.index` of the input. | Yes for `_IndexOnly` (today `int()` calls `__int__`). The rest guard. |
| Index rule, position | For every sequence field, an invalid element at position 2 is named in the message (for example `labels=[0, 1, 2.5]`); a cluster `[0, "1"]` names the cluster's position and the member's. | Yes. |
| Object arrays | `labels`, a cluster and `medoids` given as `np.array([1, np.int64(0), index_only], dtype=object)` are accepted and store the `operator.index` values; `np.array([1, 2.5], dtype=object)` is refused naming element 1. | Yes for the refusal (truncated today) and for the `_IndexOnly` element. The rest guard, and fail an implementation that refuses every object array. |
| Nesting | `labels=[[0], [1]]` and `labels=np.zeros((2, 1), dtype=np.int64)` raise `TypeError` naming `labels`. | Yes: stored as a 2-D array today. |
| `children` pairs | `children=[(0, 1, 2)]` raises `ValueError` naming `children` and position 0; `children=[(0, 1.5)]` raises `TypeError`. | Yes: today an unpacking `ValueError` that names no field, and a truncation. |
| Index rule, width | `labels=[2**70]` raises `ValueError` naming `labels`; `medoids=[2**70]` is accepted and stored exactly. | Yes for the label (numpy's `OverflowError` today). The medoid guards. |
| Containers | Each of these, accepted on master by iterating keys or characters, raises `TypeError` naming the field: `labels={0: "a", 1: "b"}`, `clusters={(0, 1): "a"}` (a mapping of clusters), `clusters=[{0: "x", 1: "y"}]` (a mapping as one cluster), `medoids={0: "a"}`, `children=[{0: "l", 1: "r"}]`, `scaffolds={"c1ccccc1": 0}`, `labels=b"\x00\x01"`, a cluster `b"\x00"`, `scaffolds="ab"` and `cluster_scaffolds="ab"`. | Yes: each constructs today. |
| `numpy.bool_` | On NumPy 2.3 and later, a boolean array as `labels` raises `TypeError`; earlier NumPy accepts it (skip or branch on `numpy.lib.NumpyVersion`). | Yes on NumPy 2.3 and later. |
| Generators | `labels` and a cluster given as generators construct the same result as the equal lists. | Guards. |
| String rule | A non-`str` `objective`, scaffold and cluster scaffold (`None`, `1`, `b"c1ccccc1"`) raise `TypeError` naming the field; a `str` subclass whose `__str__` returns something else is stored as an exact `str` equal to the original characters; `numpy.str_` is accepted. | Yes for the refusals and the subclass. `numpy.str_` guards. |
| `converged` | `converged="False"` and `converged="yes"` raise `TypeError`; `True`, `False`, `0`, `1`, `None` and `numpy.True_` store `bool()` of the value. | Yes for the strings. The rest guard. |
| Storage | Labels are a writable `intp` array, clusters a tuple of tuples of Python ints, `children` a tuple of 2-tuples, for list, tuple, generator and `int64` array inputs. | Guards. |
| Library results | Every entry point's result is unchanged: the full suite, with the four column-shaped tests rewritten as in §3.4. | Guards. |
| Consensus | `ConsensusResult` refuses a float label through the inherited rule. | Yes. |

Run the C++ suite, the full Python suite under `GITHUB_ACTIONS=true`, ruff, mypy, `docs/swig_reference.py --check` and a clean-export docs-check before the release.

## 6. Residuals

- B-6 stays open as a product question.
- The oefp hand-backs stay open for a release in that repository.
- D-R1 stays a historical record.
- Result constructors still accept labels and clusters that disagree, negative members and labels below -1 (user decision, §2); the report functions refuse those when they read the result.

## Global Constraints

- Python: `/Users/johnss51/Applications/micromamba/envs/main/bin/python`. Never install into a shared environment.
- Never reconfigure `build/`. Build with `cmake --build build --target <oecluster_python|oecluster_tests> -j 8`.
- `ruff check python tests benchmarks` and `mypy --follow-imports=skip python/oecluster` stay clean. Trivial Pyright complaints get a narrow `# pyright: ignore[...]`.
- Python docstrings are reStructuredText. Comments explain why, not what.
- A Python docstring change that reaches `docs/api/swig-classes.rst` requires `tests/python/test_swig_reference_page.py` (or `python docs/swig_reference.py --check`) to pass; regenerate with `--write` when it does not.
- Every commit passes the leak scan (`git diff --cached | python3 ~/.claude/scripts/realval-scan.py` reports `hits: 0`) and carries no attribution lines.
- Version strings change only through vrzn.
- Mutation checks run in the working tree, restored by editing (never `git checkout`), with `git diff --stat` empty afterwards.
- Comments and docs state only what the code does. When a task changes a contract, grep `docs/`, `README.md`, `python/oecluster` docstrings and comments for every other statement of it, and fix each stale copy in the same task.
- Tests run under `GITHUB_ACTIONS=true`. The full suite runs as `pytest tests/python -q`, the order CI uses; a module collected after `tests/python/test_package_imports.py` that fails only in that run is re-run alone to tell import poisoning from a real failure. Any targeted multi-file run that includes `test_package_imports.py` lists it last.
