"""Shared Python clustering result hierarchy behavior."""

import operator
import re
from decimal import Decimal
from fractions import Fraction

import numpy as np
import oecluster
import pytest


def _toy_distance_matrix():
    """Build a small DistanceMatrix with two clear clusters of two items."""
    from oecluster import DenseStorage, SymmetricDistanceMatrix

    storage = DenseStorage(4)
    storage.Set(0, 1, 0.1)
    storage.Set(0, 2, 0.9)
    storage.Set(0, 3, 0.9)
    storage.Set(1, 2, 0.9)
    storage.Set(1, 3, 0.9)
    storage.Set(2, 3, 0.1)
    return SymmetricDistanceMatrix(storage, "test", ["a", "b", "c", "d"], {})


def test_base_normalizes_labels_and_clusters():
    import oecluster

    result = oecluster.ClusteringResult(
        labels=[0, -1, 1, 0],
        clusters=((0, 3), (2,)),
    )

    assert isinstance(result.labels, np.ndarray)
    assert result.labels.dtype == np.intp
    assert result.labels.tolist() == [0, -1, 1, 0]
    assert result.clusters == ((0, 3), (2,))


def test_dunders_reflect_clusters():
    import oecluster

    result = oecluster.ClusteringResult(
        labels=[0, 0, 1, 1],
        clusters=((0, 1), (2, 3)),
    )

    assert len(result) == 2
    assert result.num_clusters == 2
    assert result.num_samples == 4
    assert list(iter(result)) == [(0, 1), (2, 3)]
    assert result[0] == (0, 1)
    assert result[1] == (2, 3)
    assert repr(result) == "ClusteringResult(num_clusters=2, num_samples=4)"


def test_butina_returns_butina_result_subclass():
    import oecluster

    dm = _toy_distance_matrix()
    result = oecluster.butina(dm, threshold=0.2)

    assert isinstance(result, oecluster.ButinaResult)
    assert isinstance(result, oecluster.ClusteringResult)
    # Butina carries no algorithm-specific fields.
    assert not hasattr(result, "centroids")
    assert not hasattr(result, "probabilities")
    assert not hasattr(result, "core_sample_indices")
    assert repr(result).startswith("ButinaResult(")


def test_dbscan_returns_dbscan_result_subclass():
    import oecluster

    dm = _toy_distance_matrix()
    result = oecluster.dbscan(dm, eps=0.2, min_samples=2)

    assert isinstance(result, oecluster.DBSCANResult)
    assert isinstance(result, oecluster.ClusteringResult)
    assert isinstance(result.core_sample_indices, tuple)
    # DBSCAN does not carry centroids or probabilities.
    assert not hasattr(result, "centroids")
    assert not hasattr(result, "probabilities")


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
    ("labels",
     lambda: oecluster.ClusteringResult(bytearray(b"\x00\x01"), [[0]])),
    ("clusters", lambda: oecluster.ClusteringResult([0], 5)),
    ("clusters[0]", lambda: oecluster.ClusteringResult([0], [5])),
], ids=["labels mapping", "clusters mapping", "cluster mapping",
        "labels bytes", "cluster bytes", "labels not iterable",
        "labels bytearray", "clusters not iterable",
        "cluster not iterable"])
def test_a_container_that_would_misread_is_refused(field, build):
    with pytest.raises(TypeError,
                       match=rf"^{re.escape(field)} must be a sequence, not "):
        build()


def test_a_generator_error_is_not_reported_as_a_bad_field():
    raised = TypeError("raised by the caller's generator")

    def failing():
        yield 0
        raise raised

    with pytest.raises(TypeError) as labels_error:
        oecluster.ClusteringResult(failing(), [[0]])
    with pytest.raises(TypeError) as cluster_error:
        oecluster.ClusteringResult([0], [failing()])
    assert labels_error.value is raised
    assert cluster_error.value is raised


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


def test_a_numpy_type_is_named_with_its_module():
    with pytest.raises(TypeError, match=r"^k must be an integer, not "
                                        r"numpy\.float64$"):
        oecluster.JarvisPatrickResult([0], [[0]], k=np.float64(1.0))
    with pytest.raises(TypeError, match=r"^labels must contain integers; "
                                        r"element 0 is numpy\.float64$"):
        oecluster.ClusteringResult([np.float64(1.0)], [[0]])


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
