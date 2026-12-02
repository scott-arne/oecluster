# Release E (5.30.0): Result Constructors Take Integers Only — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Spec:** `docs/hyperpowers/specs/2026-10-28-release-e-result-constructors-design.md`

**Goal:** The constructors of `ClusteringResult` and its exported subclasses refuse non-integer labels, members and integer fields, non-`str` objective and scaffold strings, and a string `converged`, where they truncate, parse or reinterpret them today.

**Architecture:** A small family of private helpers in `python/oecluster/__init__.py`, placed directly above `class ClusteringResult`, coerces each field: `_result_iterable` (container rule), `_result_indices` and `_result_index` (`operator.index` element by element), `_result_pairs` (merge-tree pairs), `_result_strings` and `_result_str` (the string rule). Each constructor calls the helper for its fields; `KMedoidsResult.converged` goes through the existing `_flag`. No native code changes.

**Tech Stack:** Python 3.11+, NumPy (floor 1.20; the dev environment has 2.5.4), pytest.

**Branch:** `fix/release-e-result-constructors` from master `0c9b326` (v5.29.0).

Correction (2026-12-02): Tasks 1 and 2 shipped in PR #4 (merged to master as `a941b9c`), and the original branch is deleted. Tasks 3 and 4 run on `feat/release-e-result-strings` from master `a941b9c`, which is still v5.29.0 but whose `CHANGELOG.md` already has an `## [Unreleased]` section (the OEGraphSim fingerprint types and the k-medoids fixes). Line numbers below cite the `0c9b326` tree; re-locate each by the construct it names. "The full suite passed at `0c9b326`" now reads "at `a941b9c`". Task 4 is rewritten below for this base: the user chose to release everything as 5.30.0 now.

## Global Constraints

- Python: `/Users/johnss51/Applications/micromamba/envs/main/bin/python`. Never install into a shared environment.
- Never reconfigure `build/`. Build with `cmake --build build --target <oecluster_python|oecluster_tests> -j 8`. This release changes no C++ or SWIG source, so no rebuild is needed unless the extension is stale.
- `/Users/johnss51/.local/bin/ruff check python tests benchmarks` and `/Users/johnss51/.local/bin/mypy --follow-imports=skip python/oecluster` stay clean. Trivial Pyright complaints get a narrow `# pyright: ignore[...]`.
- Python docstrings are reStructuredText. Comments explain why, not what.
- A Python docstring change that reaches `docs/api/swig-classes.rst` requires `tests/python/test_swig_reference_page.py` (or `python docs/swig_reference.py --check`) to pass; regenerate with `--write` when it does not.
- Every commit passes the leak scan (`git diff --cached | python3 ~/.claude/scripts/realval-scan.py` reports `hits: 0`) and carries no attribution lines (no `Co-Authored-By`).
- Version strings change only through vrzn: `/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn bump minor -y`.
- Mutation checks run in the working tree, restored by editing (never `git checkout`), with `git diff --stat` empty afterwards.
- Comments and docs state only what the code does. When a task changes a contract, grep `docs/`, `README.md`, `python/oecluster` docstrings and comments for every other statement of it, and fix each stale copy in the same task.
- Tests run under `GITHUB_ACTIONS=true`. The full-suite command is `pytest tests/python -q`, the alphabetical order CI uses (`.github/workflows/build-wheels.yml` runs `pytest tests/python/`); it passed at `0c9b326`. `tests/python/test_package_imports.py` can poison modules collected after it in one process: if a module after it fails only in the full run, re-run that module alone to tell import poisoning from a real failure, and report both runs. Any targeted multi-file run that includes `test_package_imports.py` lists it last.
- No refusal order across fields is promised; within one field, the first offending element in iteration order is reported (spec §3.1).

## Grounding

- Element-by-element `operator.index` with a mapping refusal and a field-naming `TypeError` chained from the original: `python/oecluster/__init__.py:5304-5333` (`_agreement_labels`).
- Refusing a bare `str` before iterating, and requiring `isinstance(value, str)` per element: `python/oecluster/__init__.py:5336-5375` (`_string_vector`).
- The boolean-option helper `KMedoidsResult.converged` will use: `python/oecluster/__init__.py:803-824` (`_flag`; refuses only `str`, returns `bool(value)`).
- The constructors being changed: `ClusteringResult.__init__` `python/oecluster/__init__.py:2022-2037`; `DBSCANResult` `:2104-2107`; `AgglomerativeResult` `:2155-2165`; `BitBirchResult` `:2196-2200`; `KMedoidsResult` `:2226-2232`; `SphereExclusionResult` `:2275-2279`; `JarvisPatrickResult` `:2379-2384`; `LeidenResult` `:2415-2424`; `MurckoResult` `:2473-2478`. `ConsensusResult` (`python/oecluster/_consensus.py:263-275`) calls `super().__init__(labels, clusters)` first.
- Test shape for result construction: `tests/python/test_clustering_result.py:20-31` (module-level `import numpy as np`, plain functions, `oecluster.ClusteringResult(...)`).
- The `_IndexOnly` test double (an integer through `__index__` only, `__int__` raises `AssertionError`): `tests/python/test_integer_arguments.py:46-62`.
- Branching a test on the NumPy version: none in `tests/python`; Task 1 introduces `np.lib.NumpyVersion(np.__version__) >= "2.3.0"`.
- Tests that build column-shaped labels to reach a downstream refusal: `tests/python/test_stability.py:564-581`, `tests/python/test_consensus.py:394-416`. Both modules import `oecluster` at module level.
- CHANGELOG section shape: `CHANGELOG.md:5-84` (the 5.29.0 section: `### Changed`, `### Fixed`, 78-column wrapped bullets).

---

### Task 1: The index rule for labels and members

**Status:** done in PR #4 (`a941b9c`); do not re-run.

**Risk tier:** standard — changes the public base constructor every result inherits, and rewrites four tests in two other modules.

**Files:**
- Modify: `python/oecluster/__init__.py:2015-2037` (add `_result_iterable` and `_result_indices` above `class ClusteringResult`; rewrite `ClusteringResult.__init__`)
- Modify: `tests/python/test_clustering_result.py`
- Modify: `tests/python/test_stability.py:564-581`
- Modify: `tests/python/test_consensus.py:394-416`
- Modify: `python/oecluster/_consensus.py:263-265` (a docstring on `ConsensusResult.__init__`)

**Interfaces:**
- Produces: `_result_iterable(values, field) -> iterator` (raises `TypeError` for a mapping, `str`, `bytes`, `bytearray` or non-iterable, message `f"{field} must be a sequence, not {type(values).__name__}"`); `_result_indices(values, field) -> list[int]` (raises `TypeError` with `f"{field} must contain integers; element {position} is {type(value).__name__}"`). In `tests/python/test_clustering_result.py`: `_IndexOnly`, `_NON_INTEGERS`, `_INTEGERS`, `_type_id`, and the table `_SEQUENCE_FIELDS` of `(field, position, build, read)` tuples, which Task 2 extends.

**Mirror:** `python/oecluster/__init__.py:5304-5333` (`_agreement_labels`): per-element `operator.index`, `TypeError ... from error`.

- [ ] **Step 1: Create the branch**

```bash
git switch -c fix/release-e-result-constructors master
git log --oneline -1   # 0c9b326
```

- [ ] **Step 2: Rewrite the four column-shaped tests so they survive the change**

They build a `ClusteringResult` with nested labels so a downstream check sees 2-D labels. After this task the constructor refuses nested labels, so each builds a test-local subclass with valid 1-D labels whose `labels` property returns the column-shaped view. Do not set `labels.shape` (deprecated in NumPy 2.5) and do not touch `_labels`.

In `tests/python/test_stability.py`, add above `test_column_shaped_resample_labels_are_refused`:

```python
class _ColumnLabels(oecluster.ClusteringResult):
    """A result whose labels read back column-shaped.

    The constructor refuses nested labels, so this is the only way left to
    hand cluster_stability a 2-D label array and reach its own check.
    """

    @property
    def labels(self):
        return super().labels.reshape(-1, 1)
```

and replace the two constructions:

```python
def test_column_shaped_resample_labels_are_refused():
    def columns(items, **options):
        size = items.num_samples
        return _ColumnLabels([p % 2 for p in range(size)], ((0,), (1,)))

    with pytest.raises(ValueError, match="one-dimensional"):
        oecluster.cluster_stability(columns, _blobs20(), resamples=1,
                                    reference=_result(HAND_REFERENCE))


def test_column_shaped_reference_labels_are_refused():
    calls = []
    reference = _ColumnLabels([p % 2 for p in range(20)], ((0,), (1,)))
    with pytest.raises(ValueError, match="one-dimensional"):
        oecluster.cluster_stability(_fixed(_thirds, calls), _blobs20(),
                                    resamples=1, reference=reference)
    assert calls == []
```

In `tests/python/test_consensus.py`, add the same `_ColumnLabels` class (with "consensus" in place of "cluster_stability" in its docstring) above `test_a_member_of_the_wrong_length_or_shape_is_refused`, and replace the two constructions:

```python
def test_a_member_of_the_wrong_length_or_shape_is_refused():
    with pytest.raises(ValueError, match="one-dimensional"):
        oecluster.consensus([_ColumnLabels([0] * 4, ((0,),))], num_items=4)
    with pytest.raises(ValueError, match="labels"):
        oecluster.consensus([(np.array([0, 1]), np.array([0, 0, 1]))],
                            num_items=4)
```

and inside `test_a_method_result_of_the_wrong_size_or_shape_is_refused`:

```python
    def column_shaped(items, **options):
        size = items.num_samples
        return _ColumnLabels([0] * size, (tuple(range(size)),))
```

Run them at the unchanged constructor; all four must pass:

```bash
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_stability.py::test_column_shaped_resample_labels_are_refused tests/python/test_stability.py::test_column_shaped_reference_labels_are_refused tests/python/test_consensus.py::test_a_member_of_the_wrong_length_or_shape_is_refused tests/python/test_consensus.py::test_a_method_result_of_the_wrong_size_or_shape_is_refused -q
```

Expected: 4 passed.

- [ ] **Step 3: Write the failing tests**

Replace the imports at the top of `tests/python/test_clustering_result.py` (keep `_toy_distance_matrix` and every existing test) with:

```python
"""Shared Python clustering result hierarchy behavior."""

import operator
import re
from decimal import Decimal
from fractions import Fraction

import numpy as np
import oecluster
import pytest
```

(This is the order ruff's import sorting accepts in this repository; `tests/python/test_archive_counts.py:6-8` uses it.) Then append:

```python
class _IndexOnly:
    """An integer through ``__index__`` only; ``int()`` must not be reached."""

    def __init__(self, value):
        self._value = value

    def __index__(self):
        return self._value

    def __int__(self):
        raise AssertionError("int() reached a value meant for operator.index")


def _type_id(value):
    return type(value).__name__


# Values operator.index refuses. Before 5.30.0 each was truncated or parsed,
# except None, which int() and numpy refused with a message naming no field.
_NON_INTEGERS = [1.5, np.float64(2.0), "1", b"1", None, Fraction(3, 2),
                 Decimal("1.5")]

# Values operator.index accepts; the stored value is operator.index(value).
_INTEGERS = [7, True, np.int32(3), np.uint64(5), np.array(4), _IndexOnly(6)]

# (field named in the message, position of the value in that field,
#  builder placing the value there, reader returning the stored value)
_SEQUENCE_FIELDS = [
    ("labels", 2,
     lambda value: oecluster.ClusteringResult([0, 0, value], [[0, 1]]),
     lambda result: result.labels[2]),
    ("clusters[0]", 2,
     lambda value: oecluster.ClusteringResult([0, 0, 0], [[0, 1, value]]),
     lambda result: result.clusters[0][2]),
]


def _field_ids(table):
    return [f"{type(entry[2](0)).__name__}.{entry[0]}" for entry in table]


@pytest.mark.parametrize("field, position, build, read", _SEQUENCE_FIELDS,
                         ids=_field_ids(_SEQUENCE_FIELDS))
@pytest.mark.parametrize("value", _NON_INTEGERS, ids=_type_id)
def test_a_sequence_field_refuses_a_non_integer(field, position, build, read,
                                                value):
    with pytest.raises(TypeError,
                       match=rf"^{re.escape(field)} must contain integers; "
                             rf"element {position} is "):
        build(value)


@pytest.mark.parametrize("field, position, build, read", _SEQUENCE_FIELDS,
                         ids=_field_ids(_SEQUENCE_FIELDS))
@pytest.mark.parametrize("value", _INTEGERS, ids=_type_id)
def test_a_sequence_field_stores_what_operator_index_returns(
        field, position, build, read, value):
    assert read(build(value)) == operator.index(value)


def test_a_bad_member_names_its_cluster_and_its_position():
    with pytest.raises(TypeError, match=r"^clusters\[1\] must contain "
                                        r"integers; element 1 is str"):
        oecluster.ClusteringResult([0, 0], [[0], [0, "1"]])


@pytest.mark.parametrize("field, build", [
    ("labels", lambda: oecluster.ClusteringResult({0: "a", 1: "b"}, [[0]])),
    ("clusters", lambda: oecluster.ClusteringResult([0, 0], {(0, 1): "a"})),
    ("clusters[0]",
     lambda: oecluster.ClusteringResult([0, 0], [{0: "x", 1: "y"}])),
    ("labels", lambda: oecluster.ClusteringResult(b"\x00\x01", [[0]])),
    ("clusters[0]", lambda: oecluster.ClusteringResult([0], [b"\x00"])),
    ("labels", lambda: oecluster.ClusteringResult(5, [[0]])),
], ids=["labels mapping", "clusters mapping", "cluster mapping",
        "labels bytes", "cluster bytes", "labels not iterable"])
def test_a_container_that_would_misread_is_refused(field, build):
    with pytest.raises(TypeError,
                       match=rf"^{re.escape(field)} must be a sequence, not "):
        build()


@pytest.mark.parametrize("labels", [[[0], [1]],
                                    np.zeros((2, 1), dtype=np.int64)],
                         ids=["nested list", "2-D array"])
def test_nested_labels_are_refused(labels):
    with pytest.raises(TypeError, match=r"^labels must contain integers; "
                                        r"element 0 is "):
        oecluster.ClusteringResult(labels, [[0, 1]])


def test_an_object_array_is_coerced_element_by_element():
    values = np.array([1, np.int64(0), _IndexOnly(2)], dtype=object)
    result = oecluster.ClusteringResult(values, [values])
    assert result.labels.tolist() == [1, 0, 2]
    assert result.clusters == ((1, 0, 2),)


def test_an_object_array_with_a_float_is_refused_at_that_element():
    with pytest.raises(TypeError, match=r"^labels must contain integers; "
                                        r"element 1 is float"):
        oecluster.ClusteringResult(np.array([1, 2.5], dtype=object), [[0]])


def test_a_label_too_wide_for_intp_is_a_value_error():
    with pytest.raises(ValueError, match=r"^labels must contain integers "
                                         r"that fit a numpy intp"):
        oecluster.ClusteringResult([2**70], [[0]])


def test_a_member_has_no_width_limit():
    result = oecluster.ClusteringResult([0], [[2**70]])
    assert result.clusters == ((2**70,),)


def test_numpy_bool_labels_follow_operator_index():
    labels = np.array([True, False])
    if np.lib.NumpyVersion(np.__version__) >= "2.3.0":
        with pytest.raises(TypeError, match=r"^labels must contain "
                                            r"integers; element 0 is "):
            oecluster.ClusteringResult(labels, [[0]])
    else:
        with pytest.warns(DeprecationWarning):
            result = oecluster.ClusteringResult(labels, [[0]])
        assert result.labels.tolist() == [1, 0]


def test_generators_construct_the_same_result_as_lists():
    from_lists = oecluster.ClusteringResult([0, 1, -1], [[0], [1]])
    from_generators = oecluster.ClusteringResult(
        (label for label in [0, 1, -1]),
        [(member for member in [0]), [1]])
    assert from_generators.labels.tolist() == from_lists.labels.tolist()
    assert from_generators.clusters == from_lists.clusters


@pytest.mark.parametrize("make", [
    list, tuple, lambda values: (value for value in values),
    lambda values: np.asarray(values, dtype=np.int64),
], ids=["list", "tuple", "generator", "int64 array"])
def test_storage_types_are_unchanged(make):
    result = oecluster.ClusteringResult(make([0, -1, 1]),
                                        [make([0]), make([2])])
    assert isinstance(result.labels, np.ndarray)
    assert result.labels.dtype == np.intp
    assert result.labels.flags.writeable
    assert result.labels.tolist() == [0, -1, 1]
    assert result.clusters == ((0,), (2,))
    assert all(type(member) is int
               for cluster in result.clusters for member in cluster)


def test_consensus_result_inherits_the_label_rule():
    with pytest.raises(TypeError, match=r"^labels must contain integers"):
        oecluster.ConsensusResult(
            [0.5], [[0]], matrix=None, threshold=None, spec=None,
            num_partitions=0, unobserved_pairs=0, records=(),
            item_consensus=np.zeros(1), agreement=())
```

- [ ] **Step 4: Run the new tests and record which fail**

```bash
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_clustering_result.py -q
```

Expected per spec §5, failing today: the refusal rows (truncated or parsed, or `None` refused with a message naming no field); the `_IndexOnly` member row (`int()` raises `AssertionError`); the position, container, nesting, object-array (both), width, NumPy-2.3 bool and consensus tests. Passing today (guards): the other acceptance rows, `test_a_member_has_no_width_limit`, the generator test and the storage test. The `_IndexOnly` label row depends on how numpy converts the object today; record what it does. Record the counts in the report.

- [ ] **Step 5: Implement**

In `python/oecluster/__init__.py`, directly above `class ClusteringResult:`, add:

```python
def _result_iterable(values, field):
    """
    Return an iterator over a result constructor's sequence field.

    A mapping iterates its keys, and a str, bytes or bytearray its characters
    or byte values, so each would hand the constructor elements the caller
    never listed. They are refused rather than guessed at, as
    :func:`_agreement_labels` refuses a mapping.

    :param values: The caller's sequence.
    :param field: Field name, for the message.
    :returns: An iterator over ``values``.
    :raises TypeError: If ``values`` is a mapping, a str, bytes or
        bytearray, or is not iterable.
    """
    if isinstance(values, (collections.abc.Mapping, str, bytes, bytearray)):
        raise TypeError(
            f"{field} must be a sequence, not {type(values).__name__}")
    try:
        return iter(values)
    except TypeError as error:
        raise TypeError(
            f"{field} must be a sequence, not {type(values).__name__}"
        ) from error


def _result_indices(values, field):
    """
    Coerce a result constructor's sequence field with ``operator.index``.

    Each element is coerced on its own, as :func:`_agreement_labels` does.
    ``int()`` would truncate a float and parse a numeric string, and a
    vectorized dtype check would disagree with ``operator.index`` on object
    and boolean arrays.

    :param values: The caller's sequence.
    :param field: Field name, for the messages.
    :returns: The elements as Python ints, in order.
    :raises TypeError: If ``values`` is refused by :func:`_result_iterable`,
        or an element has no ``__index__``.
    """
    indices = []
    for position, value in enumerate(_result_iterable(values, field)):
        try:
            indices.append(operator.index(value))
        except TypeError as error:
            raise TypeError(
                f"{field} must contain integers; element {position} is "
                f"{type(value).__name__}") from error
    return indices
```

Replace the body and docstring of `ClusteringResult.__init__` with:

```python
    def __init__(self, labels, clusters, *, native_owner=None):
        """
        Construct a clustering result.

        Every label and member goes through ``operator.index``, so Python
        ints, bools, numpy integers and objects with ``__index__`` are
        accepted and stored as integers.

        :param labels: Per-item integer labels. Noise is labeled -1.
        :param clusters: Iterable of cluster member iterables.
        :param native_owner: Native C++ result object that owns borrowed arrays
            (e.g. BitBirch centroids). Kept alive by this Python reference to
            prevent premature deallocation of zero-copy numpy views.
        :raises TypeError: If a label or member has no ``__index__`` (a float,
            a str, None, or on NumPy 2.3 and later a ``numpy.bool_``), or if
            ``labels``, ``clusters`` or one cluster is a mapping, a str, bytes
            or bytearray, or is not iterable.
        :raises ValueError: If a label does not fit a numpy ``intp``.
        """
        coerced = _result_indices(labels, "labels")
        try:
            self._labels = np.array(coerced, dtype=np.intp)
        except OverflowError as error:
            # operator.index admits any Python int; only the intp array
            # cannot hold one, and that is a bad value, not a bad type.
            raise ValueError(
                "labels must contain integers that fit a numpy intp"
            ) from error
        self._clusters = tuple(
            tuple(_result_indices(cluster, f"clusters[{position}]"))
            for position, cluster in enumerate(
                _result_iterable(clusters, "clusters"))
        )
        # Held only to keep native-owned storage (e.g. BitBirch centroids) alive.
        self._native_owner = native_owner
```

In `python/oecluster/_consensus.py`, give `ConsensusResult.__init__` a docstring (it has none), directly under its `def` line:

```python
        """
        Construct a consensus result.

        :raises TypeError: If ``labels`` or ``clusters`` is refused as
            :class:`~oecluster.ClusteringResult` describes.
        :raises ValueError: If a label does not fit a numpy ``intp``.
        """
```

- [ ] **Step 6: Run the tests**

```bash
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_clustering_result.py tests/python/test_stability.py tests/python/test_consensus.py tests/python/test_cluster_report.py tests/python/test_sar_coherence.py -q
```

Expected: all pass.

- [ ] **Step 7: Mutation checks**

Each must make at least one new test fail; restore by editing and confirm `git diff --stat python/` shows only this task's change afterwards:
1. In `_result_indices`, replace `operator.index(value)` with `int(value)`.
2. In `_result_iterable`, drop `bytes, bytearray` from the `isinstance` tuple.
3. In `ClusteringResult.__init__`, replace the labels block with `self._labels = np.asarray(list(labels), dtype=np.intp)`.

- [ ] **Step 8: Full suite, lint, types**

```bash
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q
/Users/johnss51/.local/bin/ruff check python tests benchmarks
/Users/johnss51/.local/bin/mypy --follow-imports=skip python/oecluster
```

Expected: full suite passes (3 known warnings), ruff and mypy clean. If any library test fails because an entry point passes a value the rule refuses, stop and report it: spec §3.4 says none does.

- [ ] **Step 9: Commit**

```bash
git add python/oecluster/__init__.py python/oecluster/_consensus.py tests/python/test_clustering_result.py tests/python/test_stability.py tests/python/test_consensus.py
git status --short   # nothing else modified
git diff --cached | python3 ~/.claude/scripts/realval-scan.py   # hits: 0
git commit -m "fix: coerce result labels and members with operator.index"
```

---

### Task 2: The index rule for the subclasses' integer fields, and `converged`

**Status:** done in PR #4 (`a941b9c`); do not re-run.

**Risk tier:** standard — changes seven public constructors and adds two helpers.

**Files:**
- Modify: `python/oecluster/__init__.py` (add `_result_index` and `_result_pairs` after `_result_indices`; change `DBSCANResult`, `AgglomerativeResult`, `BitBirchResult`, `KMedoidsResult`, `SphereExclusionResult`, `JarvisPatrickResult`, `LeidenResult`)
- Modify: `tests/python/test_clustering_result.py`

**Interfaces:**
- Consumes: `_result_iterable`, `_result_indices` (Task 1); `_flag(value, argument_name)` (`python/oecluster/__init__.py:803`); in the tests, `_IndexOnly`, `_NON_INTEGERS`, `_INTEGERS`, `_type_id`, `_SEQUENCE_FIELDS`, `_field_ids` (Task 1).
- Produces: `_result_index(value, field) -> int` (message `f"{field} must be an integer, not {type(value).__name__}"`); `_result_pairs(values, field) -> tuple[tuple[int, int], ...]` (`ValueError` `f"{field}[{position}] must hold exactly two entries, not {count}"`).

**Mirror:** Task 1's `_result_indices` and the `_SEQUENCE_FIELDS` test table.

- [ ] **Step 1: Write the failing tests**

Append to `tests/python/test_clustering_result.py`:

```python
_SUBCLASS_SEQUENCE_FIELDS = [
    ("core_sample_indices", 2,
     lambda value: oecluster.DBSCANResult(
         [0], [[0]], core_sample_indices=[0, 0, value]),
     lambda result: result.core_sample_indices[2]),
    ("children[2]", 1,
     lambda value: oecluster.AgglomerativeResult(
         [0], [[0]], children=[(0, 1), (0, 1), (0, value)]),
     lambda result: result.children[2][1]),
    ("cluster_sizes", 2,
     lambda value: oecluster.AgglomerativeResult(
         [0], [[0]], cluster_sizes=[1, 1, value]),
     lambda result: result.cluster_sizes[2]),
    ("cluster_sizes", 2,
     lambda value: oecluster.BitBirchResult(
         [0], [[0]], cluster_sizes=[1, 1, value]),
     lambda result: result.cluster_sizes[2]),
    ("medoids", 2,
     lambda value: oecluster.KMedoidsResult(
         [0], [[0]], medoids=[0, 0, value]),
     lambda result: result.medoids[2]),
    ("centers", 2,
     lambda value: oecluster.SphereExclusionResult(
         [0], [[0]], centers=[0, 0, value]),
     lambda result: result.centers[2]),
]

_SCALAR_FIELDS = [
    ("n_iterations",
     lambda value: oecluster.KMedoidsResult([0], [[0]], n_iterations=value),
     lambda result: result.n_iterations),
    ("k",
     lambda value: oecluster.JarvisPatrickResult([0], [[0]], k=value),
     lambda result: result.k),
    ("kmin",
     lambda value: oecluster.JarvisPatrickResult([0], [[0]], kmin=value),
     lambda result: result.kmin),
    ("iterations",
     lambda value: oecluster.LeidenResult([0], [[0]], iterations=value),
     lambda result: result.iterations),
    ("k",
     lambda value: oecluster.LeidenResult([0], [[0]], k=value),
     lambda result: result.k),
]


def _scalar_ids(table):
    return [f"{type(entry[1](0)).__name__}.{entry[0]}" for entry in table]


@pytest.mark.parametrize("field, position, build, read",
                         _SUBCLASS_SEQUENCE_FIELDS,
                         ids=_field_ids(_SUBCLASS_SEQUENCE_FIELDS))
@pytest.mark.parametrize("value", _NON_INTEGERS, ids=_type_id)
def test_a_subclass_sequence_field_refuses_a_non_integer(
        field, position, build, read, value):
    with pytest.raises(TypeError,
                       match=rf"^{re.escape(field)} must contain integers; "
                             rf"element {position} is "):
        build(value)


@pytest.mark.parametrize("field, position, build, read",
                         _SUBCLASS_SEQUENCE_FIELDS,
                         ids=_field_ids(_SUBCLASS_SEQUENCE_FIELDS))
@pytest.mark.parametrize("value", _INTEGERS, ids=_type_id)
def test_a_subclass_sequence_field_stores_python_ints(
        field, position, build, read, value):
    stored = read(build(value))
    assert type(stored) is int
    assert stored == operator.index(value)


@pytest.mark.parametrize("field, build, read", _SCALAR_FIELDS,
                         ids=_scalar_ids(_SCALAR_FIELDS))
@pytest.mark.parametrize("value", _NON_INTEGERS, ids=_type_id)
def test_a_scalar_field_refuses_a_non_integer(field, build, read, value):
    with pytest.raises(TypeError,
                       match=rf"^{re.escape(field)} must be an integer, "
                             rf"not "):
        build(value)


@pytest.mark.parametrize("field, build, read", _SCALAR_FIELDS,
                         ids=_scalar_ids(_SCALAR_FIELDS))
@pytest.mark.parametrize("value", _INTEGERS, ids=_type_id)
def test_a_scalar_field_stores_a_python_int(field, build, read, value):
    stored = read(build(value))
    assert type(stored) is int
    assert stored == operator.index(value)


@pytest.mark.parametrize("pair, count", [((0, 1, 2), 3), ((0, 1, "x"), 3),
                                         ((0,), 1), ((), 0)],
                         ids=["three ints", "three with a str", "one", "none"])
def test_a_merge_pair_must_hold_two_entries(pair, count):
    with pytest.raises(ValueError, match=rf"^children\[0\] must hold exactly "
                                         rf"two entries, not {count}"):
        oecluster.AgglomerativeResult([0], [[0]], children=[pair])


def test_a_merge_pair_entry_follows_the_index_rule():
    with pytest.raises(TypeError, match=r"^children\[0\] must contain "
                                        r"integers; element 1 is float"):
        oecluster.AgglomerativeResult([0], [[0]], children=[(0, 1.5)])


def test_merge_pair_entries_are_coerced_with_operator_index():
    result = oecluster.AgglomerativeResult(
        [0], [[0]], children=[[0, 1], (np.int64(2), _IndexOnly(3))])
    assert result.children == ((0, 1), (2, 3))


@pytest.mark.parametrize("make", [
    list, tuple, lambda pairs: (pair for pair in pairs),
    lambda pairs: np.asarray(pairs, dtype=np.int64),
], ids=["list", "tuple", "generator", "int64 array"])
def test_merge_pairs_are_stored_as_two_tuples(make):
    result = oecluster.AgglomerativeResult(
        [0], [[0]], children=make([[0, 1], [2, 3]]))
    assert result.children == ((0, 1), (2, 3))
    assert all(type(pair) is tuple and len(pair) == 2
               for pair in result.children)
    assert all(type(entry) is int
               for pair in result.children for entry in pair)


@pytest.mark.parametrize("field, build", [
    ("medoids",
     lambda: oecluster.KMedoidsResult([0], [[0]], medoids={0: "a"})),
    ("children[0]",
     lambda: oecluster.AgglomerativeResult(
         [0], [[0]], children=[{0: "l", 1: "r"}])),
    ("children",
     lambda: oecluster.AgglomerativeResult(
         [0], [[0]], children={(0, 1): "a"})),
    ("centers",
     lambda: oecluster.SphereExclusionResult([0], [[0]], centers=b"\x00")),
], ids=["medoids mapping", "pair mapping", "children mapping",
        "centers bytes"])
def test_a_subclass_container_that_would_misread_is_refused(field, build):
    with pytest.raises(TypeError,
                       match=rf"^{re.escape(field)} must be a sequence, not "):
        build()


def test_medoids_accept_an_object_array():
    values = np.array([1, np.int64(0), _IndexOnly(2)], dtype=object)
    result = oecluster.KMedoidsResult([0], [[0]], medoids=values)
    assert result.medoids == (1, 0, 2)


def test_a_medoid_has_no_width_limit():
    result = oecluster.KMedoidsResult([0], [[0]], medoids=[2**70])
    assert result.medoids == (2**70,)


@pytest.mark.parametrize("value", ["False", "yes"])
def test_converged_refuses_a_string(value):
    with pytest.raises(TypeError, match=r"^converged must be a bool"):
        oecluster.KMedoidsResult([0], [[0]], converged=value)


@pytest.mark.parametrize("value", [True, False, 0, 1, None, np.True_],
                         ids=repr)
def test_converged_keeps_bool_for_everything_else(value):
    result = oecluster.KMedoidsResult([0], [[0]], converged=value)
    assert result.converged is bool(value)
```

- [ ] **Step 2: Run them and record which fail**

```bash
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_clustering_result.py -q
```

Expected per spec §5, failing today: every refusal row (truncated or parsed, or `None` refused with a message naming no field); the `_IndexOnly` rows of both acceptance tests (`int()` raises `AssertionError`); the pair-count, pair-entry and container tests; the string `converged` rows; `test_merge_pair_entries_are_coerced_with_operator_index` and `test_medoids_accept_an_object_array` (each holds an `_IndexOnly`); `test_merge_pairs_are_stored_as_two_tuples` passes today for every input (guard). Passing today (guards): the other acceptance rows, `test_a_medoid_has_no_width_limit` and the non-string `converged` rows. Record the counts.

- [ ] **Step 3: Implement**

After `_result_indices` add:

```python
def _result_index(value, field):
    """
    Coerce a result constructor's scalar integer field with ``operator.index``.

    :param value: The caller's value.
    :param field: Field name, for the message.
    :returns: The value as a Python int.
    :raises TypeError: If ``value`` has no ``__index__``.
    """
    try:
        return operator.index(value)
    except TypeError as error:
        raise TypeError(
            f"{field} must be an integer, not {type(value).__name__}"
        ) from error


def _result_pairs(values, field):
    """
    Coerce a result constructor's sequence of index pairs, such as a merge tree.

    :param values: The caller's sequence of pairs.
    :param field: Field name, for the messages.
    :returns: A tuple of ``(int, int)`` tuples.
    :raises TypeError: If ``values`` or a pair is refused by
        :func:`_result_iterable`, or an entry has no ``__index__``.
    :raises ValueError: If a pair does not hold exactly two entries.
    """
    pairs = []
    for position, pair in enumerate(_result_iterable(values, field)):
        name = f"{field}[{position}]"
        # The count is checked before the entries, so a pair of the wrong
        # length is always the ValueError, whatever its entries hold.
        entries = list(_result_iterable(pair, name))
        if len(entries) != 2:
            raise ValueError(
                f"{name} must hold exactly two entries, not {len(entries)}")
        left, right = _result_indices(entries, name)
        pairs.append((left, right))
    return tuple(pairs)
```

Change each constructor (only the lines shown change; keep every other line), and give each an `__init__` docstring:

```python
# DBSCANResult.__init__
        """
        Construct a DBSCAN result.

        :raises TypeError: If ``core_sample_indices`` is not a sequence of
            integers, or ``labels`` or ``clusters`` is refused as
            :class:`ClusteringResult` describes.
        """
        super().__init__(labels, clusters, native_owner=native_owner)
        self._core_sample_indices = tuple(
            _result_indices(core_sample_indices, "core_sample_indices"))

# AgglomerativeResult.__init__
        """
        Construct an agglomerative result.

        :raises TypeError: If ``children`` is not a sequence of integer
            pairs or ``cluster_sizes`` is not a sequence of integers, or
            ``labels`` or ``clusters`` is refused as
            :class:`ClusteringResult` describes.
        :raises ValueError: If a ``children`` pair does not hold exactly two
            entries, or a label does not fit a numpy ``intp``.
        """
        super().__init__(labels, clusters, native_owner=native_owner)
        self._children = _result_pairs(children, "children")
        self._distances = (
            None if distances is None
            else np.asarray(list(distances), dtype=np.float64)
        )
        self._cluster_sizes = tuple(
            _result_indices(cluster_sizes, "cluster_sizes"))

# BitBirchResult.__init__
        """
        Construct a BitBirch result.

        :raises TypeError: If ``cluster_sizes`` is not a sequence of
            integers, or ``labels`` or ``clusters`` is refused as
            :class:`ClusteringResult` describes.
        """
        super().__init__(labels, clusters, native_owner=native_owner)
        self._centroids = centroids
        self._cluster_sizes = tuple(
            _result_indices(cluster_sizes, "cluster_sizes"))

# KMedoidsResult.__init__
        """
        Construct a k-medoids result.

        :raises TypeError: If ``medoids`` is not a sequence of integers,
            ``n_iterations`` is not an integer, ``converged`` is a str, or
            ``labels`` or ``clusters`` is refused as
            :class:`ClusteringResult` describes.
        """
        super().__init__(labels, clusters, native_owner=native_owner)
        self._medoids = tuple(_result_indices(medoids, "medoids"))
        self._cost = float(cost)
        self._n_iterations = _result_index(n_iterations, "n_iterations")
        self._converged = _flag(converged, "converged")

# SphereExclusionResult.__init__
        """
        Construct a sphere-exclusion result.

        :raises TypeError: If ``centers`` is not a sequence of integers, or
            ``labels`` or ``clusters`` is refused as
            :class:`ClusteringResult` describes.
        """
        super().__init__(labels, clusters, native_owner=native_owner)
        self._centers = tuple(_result_indices(centers, "centers"))
        self._excluded = [list(entry) for entry in excluded]

# JarvisPatrickResult.__init__
        """
        Construct a Jarvis-Patrick result.

        :raises TypeError: If ``k`` or ``kmin`` is not an integer, or
            ``labels`` or ``clusters`` is refused as
            :class:`ClusteringResult` describes.
        """
        super().__init__(labels, clusters, native_owner=native_owner)
        self._k = _result_index(k, "k")
        self._kmin = _result_index(kmin, "kmin")
        self._excluded = [list(entry) for entry in excluded]

# LeidenResult.__init__ (objective is Task 3; leave its line as it is)
        self._quality = float(quality)
        self._iterations = _result_index(iterations, "iterations")
        self._objective = str(objective)
        self._resolution = float(resolution)
        self._k = _result_index(k, "k")
```

`LeidenResult.__init__` gets its docstring in Task 3, which also changes `objective`.

- [ ] **Step 4: Run the tests**

```bash
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_clustering_result.py tests/python/test_kmedoids.py tests/python/test_leiden.py tests/python/test_dbscan.py tests/python/test_agglomerative.py tests/python/test_bitbirch.py tests/python/test_sphere_exclusion.py tests/python/test_jarvis_patrick.py -q
```

Expected: all pass.

- [ ] **Step 5: Mutation checks**

Each must make a new test fail; restore by editing:
1. In `_result_pairs`, remove the `len(entries) != 2` check.
2. In `_result_pairs`, coerce before counting (`entries = _result_indices(pair, name)` in place of the `list(...)` line): the `"three with a str"` row must fail.
3. In `KMedoidsResult.__init__`, restore `self._converged = bool(converged)`.
4. In `JarvisPatrickResult.__init__`, restore `self._kmin = int(kmin)`.

- [ ] **Step 6: Full suite, lint, types**

```bash
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q
/Users/johnss51/.local/bin/ruff check python tests benchmarks
/Users/johnss51/.local/bin/mypy --follow-imports=skip python/oecluster
```

- [ ] **Step 7: Commit**

```bash
git add python/oecluster/__init__.py tests/python/test_clustering_result.py
git status --short
git diff --cached | python3 ~/.claude/scripts/realval-scan.py   # hits: 0
git commit -m "fix: coerce result subclass integer fields with operator.index, and refuse a string converged"
```

---

### Task 3: The string rule for Leiden's objective and Murcko's scaffolds

**Risk tier:** standard — changes two public constructors and adds two helpers.

**Files:**
- Modify: `python/oecluster/__init__.py` (add `_result_str` and `_result_strings` after `_result_pairs`; change `LeidenResult` and `MurckoResult`)
- Modify: `tests/python/test_clustering_result.py`

**Interfaces:**
- Consumes: `_result_iterable` (Task 1); `_result_type_name(value) -> str` (added in Task 2's fix round 1: a type name qualified with its module unless builtin); `_type_id` in the tests (Task 1).
- Produces: `_result_str(value, field) -> str` (message `f"{field} must be a str, not {_result_type_name(value)}"`); `_result_strings(values, field) -> list[str]` (message `f"{field} must contain str; element {position} is {_result_type_name(value)}"`).

**Mirror:** `python/oecluster/__init__.py:5336-5375` (`_string_vector`): `isinstance(value, str)` per element after refusing a bare `str`.

- [ ] **Step 1: Write the failing tests**

Append to `tests/python/test_clustering_result.py`:

```python
class _Shouty(str):
    """A str whose ``__str__`` answers something else."""

    def __str__(self):
        return "something else"


@pytest.mark.parametrize("value", [None, 1, b"cpm"], ids=_type_id)
def test_objective_must_be_a_str(value):
    with pytest.raises(TypeError, match=r"^objective must be a str, not "):
        oecluster.LeidenResult([0], [[0]], objective=value)


@pytest.mark.parametrize("field", ["scaffolds", "cluster_scaffolds"])
@pytest.mark.parametrize("value", [None, 1, b"c1ccccc1"], ids=_type_id)
def test_a_scaffold_must_be_a_str(field, value):
    with pytest.raises(TypeError, match=rf"^{field} must contain str; "
                                        rf"element 1 is "):
        oecluster.MurckoResult([0], [[0]], **{field: ["c1ccccc1", value]})


@pytest.mark.parametrize("field, value", [
    ("scaffolds", "ab"),
    ("cluster_scaffolds", "ab"),
    ("scaffolds", {"c1ccccc1": 0}),
], ids=["scaffolds str", "cluster_scaffolds str", "scaffolds mapping"])
def test_a_scaffold_container_that_would_misread_is_refused(field, value):
    with pytest.raises(TypeError, match=rf"^{field} must be a sequence, "
                                        rf"not "):
        oecluster.MurckoResult([0], [[0]], **{field: value})


def test_a_str_subclass_is_stored_as_an_exact_str():
    murcko = oecluster.MurckoResult(
        [0], [[0]], scaffolds=[_Shouty("c1ccccc1")],
        cluster_scaffolds=[_Shouty("c1ccccc1")])
    leiden = oecluster.LeidenResult([0], [[0]], objective=_Shouty("cpm"))
    for stored, expected in [(murcko.scaffolds[0], "c1ccccc1"),
                             (murcko.cluster_scaffolds[0], "c1ccccc1"),
                             (leiden.objective, "cpm")]:
        assert type(stored) is str
        assert stored == expected


def test_numpy_str_is_accepted():
    result = oecluster.MurckoResult([0], [[0]],
                                    scaffolds=[np.str_("c1ccccc1")])
    assert result.scaffolds == ("c1ccccc1",)
    assert type(result.scaffolds[0]) is str
```

- [ ] **Step 2: Run them and record which fail**

```bash
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_clustering_result.py -q -k "objective or scaffold or str_subclass or numpy_str"
```

Expected per spec §5: the refusals, the container cases and the `str`-subclass test fail today (`str()` converts or iterates); `test_numpy_str_is_accepted` passes (guard).

- [ ] **Step 3: Implement**

After `_result_pairs` add:

```python
def _result_str(value, field):
    """
    Require a result constructor's string field to be a str.

    :param value: The caller's value.
    :param field: Field name, for the message.
    :returns: ``value`` as an exact str.
    :raises TypeError: If ``value`` is not a str.
    """
    if not isinstance(value, str):
        raise TypeError(f"{field} must be a str, not {_result_type_name(value)}")
    # str.__str__ copies a subclass instance into an exact str, so a
    # subclass's overridden methods never reach the stored result.
    return str.__str__(value)


def _result_strings(values, field):
    """
    Require every element of a result constructor's sequence field to be a str.

    :param values: The caller's sequence.
    :param field: Field name, for the messages.
    :returns: The elements as exact strs, in order.
    :raises TypeError: If ``values`` is refused by :func:`_result_iterable`,
        or an element is not a str.
    """
    strings = []
    for position, value in enumerate(_result_iterable(values, field)):
        if not isinstance(value, str):
            raise TypeError(
                f"{field} must contain str; element {position} is "
                f"{_result_type_name(value)}")
        strings.append(str.__str__(value))
    return strings
```

In `LeidenResult.__init__`, add a docstring and change `objective`:

```python
        """
        Construct a Leiden result.

        :raises TypeError: If ``iterations`` or ``k`` is not an integer,
            ``objective`` is not a str, or ``labels`` or ``clusters`` is
            refused as :class:`ClusteringResult` describes.
        """
        super().__init__(labels, clusters, native_owner=native_owner)
        self._quality = float(quality)
        self._iterations = _result_index(iterations, "iterations")
        self._objective = _result_str(objective, "objective")
        self._resolution = float(resolution)
        self._k = _result_index(k, "k")
        self._excluded = [list(entry) for entry in excluded]
```

(Keep the existing `super().__init__` call and parameter list exactly as they are; re-read the method before editing.)

In `MurckoResult.__init__`, add a docstring and change both fields:

```python
        """
        Construct a Murcko result.

        :raises TypeError: If ``scaffolds`` or ``cluster_scaffolds`` is not a
            sequence of str (a bare str is refused rather than read as its
            characters), or ``labels`` or ``clusters`` is refused as
            :class:`ClusteringResult` describes.
        """
        super().__init__(labels, clusters, native_owner=native_owner)
        self._scaffolds = tuple(_result_strings(scaffolds, "scaffolds"))
        self._cluster_scaffolds = tuple(
            _result_strings(cluster_scaffolds, "cluster_scaffolds"))
```

- [ ] **Step 4: Run the tests**

```bash
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_clustering_result.py tests/python/test_leiden.py tests/python/test_murcko.py -q
```

Expected: all pass.

- [ ] **Step 5: Mutation checks**

Each must make a new test fail; restore by editing:
1. In `_result_str`, return `value` instead of `str.__str__(value)`.
2. In `MurckoResult.__init__`, restore `tuple(str(scaffold) for scaffold in cluster_scaffolds)`.

- [ ] **Step 6: Full suite, lint, types**

```bash
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q
/Users/johnss51/.local/bin/ruff check python tests benchmarks
/Users/johnss51/.local/bin/mypy --follow-imports=skip python/oecluster
```

- [ ] **Step 7: Commit**

```bash
git add python/oecluster/__init__.py tests/python/test_clustering_result.py
git status --short
git diff --cached | python3 ~/.claude/scripts/realval-scan.py   # hits: 0
git commit -m "fix: require str for Leiden's objective and Murcko's scaffolds"
```

---

### Task 4: Documentation, CHANGELOG and version

**Risk tier:** standard — behaviour-shaping documentation of a public contract, plus the release version bump.

**Files:**
- Modify: `python/oecluster/__init__.py` (the `ClusteringResult` class docstring, `:~2015-2020` before Tasks 1-3 moved it)
- Modify: `README.md:~358-359`
- Modify: `docs/python-api.md:~150-154`
- Modify: `CHANGELOG.md` (rename `## [Unreleased]` to `## [5.30.0] - 2026-12-02` and add this release's entries to its `### Changed` and `### Fixed` subsections)
- Modify: the files vrzn changes (in release D: `pyproject.toml`, `python/pyproject.toml`, `python/oecluster/__init__.py`, `CMakeLists.txt`, `include/oecluster/oecluster.h`, `swig/oecluster.i`, `tests/python/test_oecluster.py`)

**Interfaces:**
- Consumes: the behaviour Tasks 1-3 committed. Check every sentence against the code at the branch head, and every "before" claim against master `0c9b326` (`git show 0c9b326:python/oecluster/__init__.py`), the last tree before PR #4.

**Mirror:** `CHANGELOG.md:5-84` (the 5.29.0 section).

- [ ] **Step 1: Correct the two read-only claims**

The properties cannot be rebound, but `labels` is a writable array (`docs/python-api.md:~1843-1849` states this correctly). In the `ClusteringResult` class docstring, replace

```
    Results are read-only. ``labels`` is a length-n NumPy ``intp`` array where
    ``-1`` marks noise; ``clusters`` is a tuple of member-index tuples.
```

with

```
    The properties cannot be rebound. ``labels`` is a writable, length-n
    NumPy ``intp`` array where ``-1`` marks noise; ``clusters`` is a tuple of
    member-index tuples.
```

In `README.md`, replace "which exposes read-only `labels` (a length-n, scikit-learn-style assignment array) and `clusters` (a tuple of member-index tuples)" with "which exposes `labels` (a length-n, scikit-learn-style assignment array) and `clusters` (a tuple of member-index tuples)". Re-wrap the paragraph to its existing width.

- [ ] **Step 2: Document the constructor rule in the guide**

In `docs/python-api.md`, after "All of them return a result that subclasses `ClusteringResult`." add:

```
A result can also be built by hand, for example to score an external
partition with `cluster_report`. Its labels and members must be integers:
each goes through `operator.index`, so a float, a numeric string or `None`
raises `TypeError`, as `partition_agreement` and `sar_coherence` already
refuse non-integer bare labels.
```

Re-wrap to the surrounding paragraph's width.

- [ ] **Step 3: Sweep for other statements of the old coercion**

```bash
git grep -n -i -E "read-only|normaliz.*label|int\(label|truncat" -- README.md docs python/oecluster ':!docs/hyperpowers' | grep -i -E "label|result|member"
```

Fix every statement this release makes false (for example a claim that a result normalizes or converts labels). Leave statements about other objects alone. List each hit and what you did with it in the report.

- [ ] **Step 4: Write the CHANGELOG section**

Correction (2026-12-02): `CHANGELOG.md` already opens with `## [Unreleased]`, holding `### Added`, `### Changed` and `### Fixed` subsections for the OEGraphSim fingerprint types and the k-medoids fixes. Do not add a second section. Rename that heading to `## [5.30.0] - 2026-12-02`, append the four `### Changed` bullets below after the last existing bullet of its `### Changed` subsection, and append the `### Fixed` bullet below after the last existing bullet of its `### Fixed` subsection. Leave the existing bullets unchanged. The text to add:

```markdown
### Changed

- **The constructors of `ClusteringResult` and its subclasses refuse a
  value they used to convert.** Labels, cluster members and the subclasses'
  integer fields -- `DBSCANResult.core_sample_indices`,
  `AgglomerativeResult.children` and `cluster_sizes`,
  `BitBirchResult.cluster_sizes`, `KMedoidsResult.medoids` and
  `n_iterations`, `SphereExclusionResult.centers`, `JarvisPatrickResult.k`
  and `kmin`, and `LeidenResult.iterations` and `k` -- go through
  `operator.index`, so a float, a numeric string, numeric bytes, `None`, a
  `Fraction` or a `Decimal` raises `TypeError` naming the field, where a
  float was truncated (`ClusteringResult([0.9, 1.7], ...)` stored labels
  `[0, 1]`) and a numeric string or bytes was parsed. Python bools, numpy
  integers and objects with `__index__` are still accepted. On NumPy 2.3
  and later a `numpy.bool_`, and so a boolean label array, raises
  `TypeError`; earlier NumPy reads it as 0 or 1 with a
  `DeprecationWarning`.
- A mapping, a str or bytes where one of those sequences belongs, and
  nested or 2-D labels raise `TypeError`, where a mapping was read as its
  keys, a str or bytes as its characters or byte values, and nested labels
  were stored as a 2-D array. A merge pair in `children` that does not
  hold exactly two entries raises `ValueError` naming the field. A label
  too wide for a numpy `intp` raises `ValueError` where it raised numpy's
  `OverflowError`.
- `KMedoidsResult` refuses a str `converged` with `TypeError`, where any
  non-empty string, `"False"` included, was stored as `True`.
  `LeidenResult.objective` and each of `MurckoResult.scaffolds` and
  `cluster_scaffolds` must be a str, where any value was converted with
  `str()` (`None` became `"None"`); a str subclass is stored as a plain
  str.
- Results returned by oecluster's own functions are unchanged; only
  results built by hand see these refusals.

### Fixed

- Documentation: `ClusteringResult` and the README called `labels`
  read-only. The properties cannot be rebound, but `labels` is a writable
  array, as the Python guide already said.
```

Check each claim: run the "before" examples against `0c9b326` behaviour (the spec's §1 list), and the "after" against the branch head. Adjust wording to what is true; do not add claims the tests do not cover.

- [ ] **Step 5: Bump the version**

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn bump minor -y
git status --short   # every vrzn-changed file; nothing else besides this task's docs
/Users/johnss51/Applications/micromamba/envs/main/bin/python -c "import oecluster; print(oecluster.__version__)"
```

Expected: `5.30.0` everywhere vrzn manages. If the built extension reports a different version, rebuild with `cmake --build build --target oecluster_python -j 8` and re-check (the built-module version test compares them).

- [ ] **Step 6: Run every check**

```bash
cmake --build build --target oecluster_python oecluster_tests -j 8
./build/tests/oecluster_tests > "$TMPDIR/oecluster-cpp.log" 2>&1; cpp_status=$?
grep -E "^\[  (PASSED|FAILED)" "$TMPDIR/oecluster-cpp.log"
test "$cpp_status" -eq 0 && echo "C++ suite passed"
GITHUB_ACTIONS=true /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q
/Users/johnss51/.local/bin/ruff check python tests benchmarks
/Users/johnss51/.local/bin/mypy --follow-imports=skip python/oecluster
/Users/johnss51/Applications/micromamba/envs/main/bin/python docs/swig_reference.py --check
```

Expected: the C++ binary exits 0 with 1274 passed (this release changes no C++); Python all pass (the known SWIG, OpenEye version-mismatch and bitbirch warnings only); ruff, mypy and the reference check clean.

- [ ] **Step 7: Commit**

```bash
git add CHANGELOG.md README.md docs/python-api.md python/oecluster/__init__.py pyproject.toml python/pyproject.toml CMakeLists.txt include/oecluster/oecluster.h swig/oecluster.i tests/python/test_oecluster.py
git status --short   # nothing left unstaged except untracked working files
git diff --cached | python3 ~/.claude/scripts/realval-scan.py   # hits: 0
git commit -m "docs: record the result constructor refusals; release 5.30.0"
```

(Stage exactly the files `git status --short` showed modified after Steps 1-5; if vrzn touched a file not listed here, stage it too and say so in the report.)

---

## Release (controller, each step user-gated)

1. Merge as the user chooses (since PR #2, changes reach master through a GitHub pull request; the branch is `feat/release-e-result-strings`).
2. Push master and run `gh workflow run build-wheels.yml --ref master` (master CI is dispatch-only).
3. Run a clean-export docs-check (`git archive master` into a scratch directory, then `python -m invoke docs-check` there).
4. Tag `v5.30.0` on master, push the tag, watch the tag run through publish, and confirm the four wheels on PyPI.
