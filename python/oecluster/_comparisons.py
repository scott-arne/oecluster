"""
Comparison construction shared by :func:`oecluster.pdist` and
:func:`oecluster.cdist`.

The module owns two registries keyed on the lowercase comparison name: a
builder that turns items plus keyword options into a C++ comparison object,
and an optional normalizer that rewrites the item list before labels and set
sizes are fixed. Keeping both here lets a comparison add an item-rewriting
step (conformer expansion, complete-case filtering) without ``pdist`` and
``cdist`` growing a branch per comparison.
"""

import contextlib
import math
import re
import sys
import warnings
from collections.abc import Callable
from typing import Any

import numpy as np

from . import oecluster as _oecluster
from .oecluster import DescriptorComparison as _DescriptorComparison
from .oecluster import (
    DescriptorOptions,
    FingerprintOptions,
    MCSOptions,
    RMSDOptions,
    ROCSOptions,
    SuperposeOptions,
)
from .oecluster import FingerprintComparison as _FingerprintComparison
from .oecluster import MCSComparison as _MCSComparison
from .oecluster import RMSDComparison as _RMSDComparison
from .oecluster import ROCSComparison as _ROCSComparison
from .oecluster import SuperposeComparison as _SuperposeComparison

Builder = Callable[[list[Any], bool, dict[str, Any], bool], tuple[Any, str]]
Normalizer = Callable[[list[Any], dict[str, Any]],
                      tuple[list[Any], list[list[Any]]]]
Validator = Callable[[bool, dict[str, Any]], None]

_BUILDERS: dict[str, Builder] = {}
_NORMALIZERS: dict[str, Normalizer] = {}
_VALIDATORS: dict[str, Validator] = {}


def register_comparison(name, builder, normalizer=None, validator=None):
    """
    Register a comparison builder, and optional hooks, under a name.

    :param name: Lowercase comparison name accepted by :func:`oecluster.pdist`
                 and :func:`oecluster.cdist`.
    :param builder: Callable ``(items, similarity, kwargs, symmetric)``
                    returning ``(comparison_obj, comparison_name)``. It must
                    pop every keyword it consumes from ``kwargs`` and raise
                    :class:`TypeError` for anything left over.
    :param normalizer: Optional callable ``(items, kwargs)`` returning
                       ``(kept_items, excluded)``. It must read ``kwargs``
                       without popping, because the builder runs afterwards.
    :param validator: Optional callable ``(similarity, kwargs)`` raising on an
                      argument no input could make valid. It runs before the
                      normalizer and must also read ``kwargs`` without
                      popping. Register one whenever a later guard would
                      otherwise report a different problem first -- a
                      normalizer that empties the input, or the cutoff and
                      arrived-empty checks :func:`oecluster.cdist` makes after
                      validation. The builder remains the enforcing copy.
    """
    _BUILDERS[name] = builder
    if normalizer is not None:
        _NORMALIZERS[name] = normalizer
    if validator is not None:
        _VALIDATORS[name] = validator


def supported_comparisons():
    """
    List the registered comparison names.

    :returns: Sorted list of names accepted by ``pdist`` and ``cdist``.
    """
    return sorted(_BUILDERS)


def _resolve_name(comparison):
    """
    Normalize and validate a comparison name.

    :param comparison: Comparison name in any case.
    :returns: The lowercase registered name.
    :raises ValueError: If no builder is registered under the name.
    """
    name = comparison.lower()
    if name not in _BUILDERS:
        valid = ", ".join(repr(known) for known in supported_comparisons())
        raise ValueError(
            f"Unknown comparison: {comparison!r}. Valid options: {valid}")
    return name


def _set_if_given(opts, key, value):
    """Assign ``value`` to ``opts.key`` unless it is ``None``.

    ``None`` means "not specified". That is already the convention on the
    public comparison constructors -- ``FingerprintComparison.__new__`` and its
    siblings in ``__init__.py`` declare every option as ``None`` and skip the
    assignment rather than pushing ``None`` at a SWIG setter. The registry
    builders have to agree with them, or a config-driven caller who passes
    ``fp_type=None`` to mean "use the default" is met with ``invalid null
    reference in method 'FingerprintOptions_fp_type_set'``.
    """
    if value is not None:
        setattr(opts, key, value)


def _default_selector(value, default, name):
    """Fold a selector to lowercase, defaulting only when it is ``None``.

    ``None`` means unspecified and takes the default. Every other value -- an
    empty string included -- is something the caller chose, and folding it to
    the default would let this module give advice about a selection that was
    never made. See ``_set_if_given``: the real value reaches C++ either way,
    so the two have to agree on what "unspecified" means.

    :param value: The selector as the caller gave it.
    :param default: The selector to use when ``value`` is ``None``.
    :param name: The argument name to blame in the failure message.
    :returns: ``default``, or ``value`` folded to lowercase.
    :raises TypeError: If ``value`` is neither ``None`` nor a string.
    """
    if value is None:
        return default
    # A non-string reaches here from a direct call, and for the mcs options
    # also from pdist and cdist: ``pdist(..., "mcs", search_mode=3)`` arrives
    # with the int intact, because the mcs fold runs before any SWIG setter
    # sees the value. (The fingerprint path assigns first, so its setters
    # refuse a non-string before this fold.) Naming the argument beats the
    # bare "'int' object has no attribute 'lower'" that the fold would
    # otherwise produce, which blames a method the caller never wrote.
    if not isinstance(value, str):
        raise TypeError(
            f"{name} must be a string or None, not "
            f"{type(value).__name__} ({value!r})")
    return value.lower()


def extract_labels(items):
    """
    Extract labels from molecular items.

    :param items: List of molecules or design units.
    :returns: List of labels (molecule titles or indices).
    """
    labels = []

    try:
        # Try to import openeye to check types
        from openeye import oechem

        for idx, item in enumerate(items):
            if isinstance(item, oechem.OEMolBase):
                title = item.GetTitle()
                labels.append(title if title else f"mol_{idx}")
            else:
                labels.append(f"item_{idx}")
    except (ImportError, AttributeError):
        # If openeye not available or not a molecule, use indices
        labels = [f"item_{idx}" for idx in range(len(items))]

    return labels


def validate_request(comparison, similarity, kwargs):
    """
    Run a comparison's pre-normalization argument check, if it has one.

    Called by ``pdist`` and ``cdist`` ahead of :func:`normalize_items` so that
    an argument no input could make valid is reported before a normalizer gets
    the chance to fail on the item list instead. A normalizer that filters can
    empty the list, and the resulting complaint describes a filter the caller
    never asked for rather than the argument they must change.

    :param comparison: Comparison name.
    :param similarity: Whether the caller asked for similarities.
    :param kwargs: Comparison keyword options, read but never consumed.
    :raises ValueError: If the comparison name is unknown, or a validator
                        rejects an argument it owns outright.
    :raises TypeError: If a validator refuses a keyword. Among the reasons: a
                       name it does not know; a value whose type the
                       comparison's options object will not take; and a
                       Python-only option, one that never reaches an options
                       object, given a value of the wrong type.
    :raises RuntimeError: If a validator hands an option value to C++ and C++
                          refuses it.
    """
    validator = _VALIDATORS.get(_resolve_name(comparison))
    if validator is not None:
        validator(similarity, kwargs)


def normalize_items(comparison, items, kwargs):
    """
    Apply a comparison's item-normalization step.

    Called by ``pdist`` and ``cdist`` before labels are extracted and before
    set sizes are fixed, so a comparison may both grow the item list
    (conformer expansion) and shrink it (complete-case filtering).

    :param comparison: Comparison name.
    :param items: Input items.
    :param kwargs: Comparison keyword options, read but never consumed.
    :returns: Tuple of ``(kept_items, excluded)``, where ``excluded`` is a
              list of ``[original_index, reason]`` pairs.
    :raises ValueError: If the comparison name is unknown.
    """
    name = _resolve_name(comparison)
    normalizer = _NORMALIZERS.get(name)
    if normalizer is None:
        return list(items), []
    return normalizer(list(items), kwargs)


# The attribute a conversion's refusal stores the refused item's index under:
# _oecluster_list_item_error in swig/oecluster.i sets it, and so does
# _molecule_item_error here. It marks the TypeError as a conversion's own,
# which is what items_named_by_set requires before renaming one.
_ITEM_INDEX_ATTRIBUTE = "_oecluster_item_index"

# A conversion's refusal message, "<noun> list item <index> is a <rest>",
# where <rest> is the item's type name and why it was refused. Only <rest> is
# read from it; the index comes from the mark.
_LIST_ITEM_ERROR = re.compile(
    r"\A(?:molecule|design unit) list item \d+ is a (.+)\Z", re.DOTALL)


@contextlib.contextmanager
def items_named_by_set(*sets):
    """
    Name the input set in a conversion's refused-item ``TypeError`` raised
    inside.

    ``cdist`` normalizes each input set on its own and then builds one
    comparison over their concatenation, so a refused element's index is
    within one set or within ``items_a + items_b``, depending on the step that
    raised. Given three-item sets, a build's "molecule list item 5 is a int,
    not an OEMolBase" becomes "items_b item 2 is a int, not an OEMolBase".

    Only a plain ``TypeError`` carrying the conversions' index mark, with
    their message, is rewritten, and the original is chained as its cause.
    Anything else is re-raised as it was: an unmarked ``TypeError``, however
    it is worded -- such as one an element's own type check raised -- and a
    mark past the last set.

    :param sets: ``(name, size)`` pairs, one per set the guarded step was
        given, in the order it concatenated them.
    :raises TypeError: The rewritten message, raised from the original.
    """
    try:
        yield
    except TypeError as exc:
        index = (getattr(exc, _ITEM_INDEX_ATTRIBUTE, None)
                 if type(exc) is TypeError else None)
        match = (_LIST_ITEM_ERROR.match(str(exc))
                 if type(index) is int and index >= 0 else None)
        if match is None:
            raise
        # Not defended against: the mark deliberately forged on another error.
        for name, size in sets:
            if index < size:
                raise TypeError(
                    f"{name} item {index} is a {match.group(1)}") from exc
            index -= size
        raise


# The per-molecule failure FingerprintComparison raises for an OpenEye type,
# "Failed to generate the OpenEye '<family>' fingerprint for molecule <i>:
# <detail>" (src/comparisons/FingerprintComparison.cpp). <i> counts across the
# concatenated molecule list.
_FINGERPRINT_MOLECULE_ERROR = re.compile(
    r"\A(Failed to generate the OpenEye '[^']*' fingerprint for molecule )(\d+)(: .*)\Z",
    re.DOTALL)


@contextlib.contextmanager
def molecules_named_by_set(*sets):
    """
    Name the input set in a fingerprint generation failure raised inside.

    ``cdist`` builds one comparison over ``items_a + items_b``, so the C++
    constructor's "for molecule 3" counts across both sets. Given a three
    molecule first set, an empty first molecule of the second set is reported
    as "for molecule 0 of the second set".

    Only a plain ``RuntimeError`` with that constructor message is rewritten,
    and the original is chained as its cause; anything else, and an index past
    the last set, is re-raised as it was.

    :param sets: ``(ordinal, size)`` pairs, one per set the guarded step was
        given, in the order it concatenated them, such as ``("first", 3)``.
    :raises RuntimeError: The rewritten message, raised from the original.
    """
    try:
        yield
    except RuntimeError as exc:
        match = (_FINGERPRINT_MOLECULE_ERROR.match(str(exc))
                 if type(exc) is RuntimeError else None)
        if match is None:
            raise
        index = int(match.group(2))
        for ordinal, size in sets:
            if index < size:
                raise RuntimeError(
                    f"{match.group(1)}{index} of the {ordinal} set"
                    f"{match.group(3)}") from exc
            index -= size
        raise


def build_comparison(items, comparison, similarity, kwargs, *, symmetric):
    """
    Build a C++ comparison object from items and a comparison name.

    :param items: Normalized item list.
    :param comparison: Comparison name.
    :param similarity: Whether to compute similarities instead of distances.
    :param kwargs: Comparison-specific options, consumed by the builder.
    :param symmetric: True when the caller is ``pdist``. Builders use it to
                      reject options that are only valid for a rectangular
                      result.
    :returns: Tuple of ``(comparison_obj, comparison_name, params)``.
    :raises ValueError: If the comparison or an option value is unknown.
    :raises TypeError: If unknown kwargs remain after the builder runs.
    """
    name = _resolve_name(comparison)
    params = {'comparison_type': name, 'similarity': similarity}
    if name == 'descriptor':
        # Recorded before the builder pops it: ``take`` needs the policy to
        # know what a NaN-free subset of a NaN-present matrix may claim.
        missing = kwargs.get('missing')
        params['missing'] = ('complete_case' if missing is None
                             else str(missing).lower())
    comparison_obj, comparison_name = _BUILDERS[name](
        items, similarity, kwargs, symmetric)
    # A correct builder pops all consumed options and raises TypeError for the
    # rest. If kwargs is non-empty here, the builder has a bug.
    if kwargs:
        raise RuntimeError(
            f"the {name!r} builder returned without consuming {list(kwargs)}. "
            f"A builder must pop every option it uses and raise TypeError for "
            f"the rest; reaching here is a bug in the builder, not bad input.")
    return comparison_obj, comparison_name, params


_FINGERPRINT_KEYS = (
    'fp_type',
    'storage',
    'numbits',
    'metric',
    'radius',
    'min_distance',
    'max_distance',
    'torsion_atom_count',
    'use_chirality',
    'atom_type',
    'bond_type',
    'p',
    'tversky_alpha',
    'tversky_beta',
)


_SPARSE_STORAGES = ('sparse', 'sparse_count')

# Mirrors normalize_family in src/comparisons/FingerprintComparison.cpp. The
# C++ constructor folds these spellings onto three OEFP generators and four
# OEGraphSim types; a rule keyed on the raw spelling would let an alias skip
# the family checks.
_FAMILY_ALIASES = {
    'morgan': 'morgan',
    'atom_pair': 'atom_pair',
    'atompair': 'atom_pair',
    'topological_atom_pair': 'atom_pair',
    'topological_torsions': 'topological_torsions',
    'topological_torsion': 'topological_torsions',
    'circular': 'circular',
    'tree': 'tree',
    'path': 'path',
    'maccs': 'maccs',
}

_OEFP_FAMILIES = ('morgan', 'atom_pair', 'topological_torsions')

# The OpenEye types that read a width, a range and atom and bond masks.
_OPENEYE_PARAMETERIZED = ('circular', 'tree', 'path')

_OPENEYE_FAMILIES = _OPENEYE_PARAMETERIZED + ('maccs',)

# Which families read each per-family option, and which option replaces it for
# a family that does not. Keyed on canonical families only.
_FAMILY_ONLY_KEYS = {
    'radius': ('morgan',),
    'min_distance': ('atom_pair',) + _OPENEYE_PARAMETERIZED,
    'max_distance': ('atom_pair',) + _OPENEYE_PARAMETERIZED,
    'torsion_atom_count': ('topological_torsions',),
    'atom_type': _OPENEYE_PARAMETERIZED,
    'bond_type': _OPENEYE_PARAMETERIZED,
}

# None: maccs has no option to offer in place of a refused one.
_FAMILY_REPLACEMENT = {
    'morgan': 'radius',
    'atom_pair': 'min_distance/max_distance',
    'topological_torsions': 'torsion_atom_count',
    'circular': 'min_distance/max_distance',
    'tree': 'min_distance/max_distance',
    'path': 'min_distance/max_distance',
    'maccs': None,
}

# MACCS is a fixed set of 166 structural keys: no width, range or mask.
_MACCS_REFUSED_KEYS = (
    'numbits', 'min_distance', 'max_distance', 'atom_type', 'bond_type')

# Where a named option goes for circular, tree and path. C++ keeps these in
# separate fields because it cannot tell a set numbits from its 2048 default,
# and OpenEye's defaults differ; only this layer knows what the caller named.
_OPENEYE_ROUTED_KEYS = {
    'numbits': 'oe_numbits',
    'min_distance': 'oe_min_distance',
    'max_distance': 'oe_max_distance',
}

_METRIC_ONLY_KEYS = {
    'p': 'minkowski',
    'tversky_alpha': 'tversky',
    'tversky_beta': 'tversky',
}


def refuse_inapplicable_p(kwargs):
    """Refuse ``p`` on a descriptor metric that does not take it.

    The rule is modelled on the fingerprint path's, but only the ownership
    table :data:`_METRIC_ONLY_KEYS` is literally shared with it; the predicate
    and the message are this function's own. They have to be: the fingerprint
    loop keys on whether an option was *named* and runs over every entry in
    that table, while here a ``None`` counts as absent and only ``p`` is in
    scope. What this function does serve is both *descriptor* surfaces, which
    is the duplication that mattered -- a second copy is how those two came to
    disagree about ``p`` in the first place.

    It never predicates on whether the metric is *valid* -- the metric
    table is private (see the comment in :func:`_validate_descriptor`) and
    distinguishes unknown metrics from ones unavailable on this surface, which
    Python cannot reproduce without becoming a second source of truth. Both
    call sites let C++ rule on the metric first.

    A ``None`` value counts as absent: the constructor passes every option key
    with ``None`` for the ones not supplied, where the named path omits them.

    :param kwargs: Descriptor keyword options, read but never consumed.
    :raises TypeError: If ``p`` is supplied and the metric does not take it.
        No precedence against another fault is promised, and none can be:
        where each check runs is data-dependent, because an override resolves
        the schema earlier and so moves the source, column and group checks
        relative to this one. Both call sites place this rule where C++ has
        already ruled on what it can see without molecules.
    """
    if kwargs.get('p') is None:
        return
    # ``str`` because the descriptor options coerce it that way too, so a
    # string-coercible selector reaches C++ as its text and must be judged
    # as its text here. Reading the raw object instead both crashed on one
    # whose ``__str__`` returns 'minkowski' and waved through an asymmetric
    # covariance on one returning 'mahalanobis'.
    # ``_descriptor_options_and_empties`` coerces ``metric`` to text and
    # writes it back, so by here it is the same string C++ was given.
    metric = kwargs.get('metric')
    spelling = 'standardized_euclidean' if metric is None else str(metric)
    owner = _METRIC_ONLY_KEYS['p']
    # Lower-cased to match native resolution (MetricTable.cpp:18), but the
    # caller's own spelling is what the message echoes back.
    if spelling.lower() != owner:
        raise TypeError(
            f"p does not apply to metric={spelling!r}; it belongs to "
            f"{owner!r}. Drop p, or select metric={owner!r}.")


# Relative band on an ``inverse_covariance`` entry pair, measured against the
# pair's own Cauchy-Schwarz scale. Inverting a symmetric matrix does not return
# an exactly symmetric one, and the round-off grows with the conditioning: a
# legitimate inv(cov(X)) over dense correlated samples scores about
# cond * 1e-17.
#
# This band gates a warning, not a refusal, and that is what sets its value.
# While it gated a refusal it had to sit far above the round-off of even a
# badly conditioned inverse, because a false positive broke a legitimate call;
# 1e-3 was the price. The costs have since swapped. A false positive is now one
# line of output, while a false negative is the original defect itself -- a
# matrix silently reinterpreted -- so the band belongs as close to genuine
# round-off as it can sit without becoming noise.
#
# Measured, 30 draws per decade over 3 to 20 variables: the worst legitimate
# asymmetry is 2.7e-7 at condition number 1e10 and 1.8e-6 at 1e11, so 1e-6 is
# the last decade that stays silent on real data. It clears the round-off floor
# -- 1.1e-16 for the well-conditioned inverse whose round-off lands on an exact
# zero -- by ten orders, and catches the 3.3e-4 adversarial case by 300x. Past
# condition number 1e11 it does warn on a legitimate inverse, which is
# acceptable and arguably useful: the message says the matrix was symmetrized,
# not that it was wrong, and an inverse that ill-conditioned is worth a look.
#
# Nothing here is a symmetry proof, and none is possible: a perturbation under
# any band can still move a distance arbitrarily far in relative terms.
_ASYMMETRY_WARNING_BAND = 1e-6


def _first_asymmetric_pair(matrix):
    """Return the first ``(i, j)``, ``i < j``, whose two sides disagree.

    Two signals, either sufficient. The first is magnitude: the pair differs by
    more than :data:`_ASYMMETRY_WARNING_BAND` of ``sqrt(|Aii|) * sqrt(|Ajj|)``,
    the Cauchy-Schwarz bound on ``|Aij|`` for a semidefinite matrix. The two
    square roots are taken separately because their product overflows past
    about 1e154, which would make the scale infinite and the comparison
    vacuous. An inverse's round-off scales with its diagonal, so this is the
    normalization that holds across conditioning where a fixed per-element one
    does not.

    The second is a triangular fill: one side exactly zero and the other large
    enough to be a value rather than noise. The magnitude rule cannot be relied
    on for it -- for a weakly correlated precision matrix every off-diagonal
    sits far below the diagonal that scales it. A one-sided exact zero alone is
    not enough either, since round-off produces them: inverting the
    well-conditioned (13.9) covariance
    ``[[.25,.125,.125],[.125,.25,.125],[.125,.125,.125]]`` yields -8.88e-16
    against an exact 0.0. The nonzero side is therefore banded too, divided by
    the dimension because a fill spreads its error over every pair.

    :param matrix: Square float64 array, finite.
    :returns: The first offending ``(i, j)`` in row-major order, or ``None``.
    """
    dim = matrix.shape[0]
    diagonal = np.abs(np.diag(matrix))
    roots = np.sqrt(diagonal)
    # Where either diagonal entry is zero the Cauchy-Schwarz scale collapses,
    # which for a genuine inverse covariance cannot happen: a semidefinite
    # matrix with a zero diagonal entry has an all-zero row. Judge such a pair
    # against itself rather than against an absolute scale that would excuse it.
    largest = np.maximum(np.abs(matrix), np.abs(matrix.T))
    scale = np.where(np.outer(diagonal > 0.0, diagonal > 0.0),
                     np.outer(roots, roots), largest)

    magnitude = np.abs(matrix - matrix.T) > _ASYMMETRY_WARNING_BAND * scale
    one_side_zero = (matrix == 0.0) != (matrix.T == 0.0)
    fill = one_side_zero & (largest > (_ASYMMETRY_WARNING_BAND / dim) * scale)

    rows, cols = np.nonzero(np.triu(magnitude | fill, 1))
    if rows.size == 0:
        return None
    return int(rows[0]), int(cols[0])


def symmetrize_inverse_covariance(kwargs, *, emit=True):
    """Replace an asymmetric ``inverse_covariance`` with ``(A + A.T) / 2``.

    The metric scores ``(A + A.T) / 2`` whatever is supplied, so an asymmetric
    matrix used to be reinterpreted in silence -- a caller's ``[[2,1],[0,2]]``,
    its transpose, and the symmetrization all returned bit-identical distances.
    Refusing it instead is not available: no tolerance separates a mistake from
    the round-off of a real inverse, because a sub-tolerance perturbation still
    moves a distance arbitrarily far in relative terms along a weakly
    constrained direction. So the substitution is reported and then made here,
    which leaves the caller informed rather than blocked.

    Shared by both descriptor surfaces rather than copied into each, as the
    ``p`` rule is: a second copy is how the two came to disagree before.
    Mutates ``kwargs`` so the symmetrized matrix is what reaches C++, and is
    idempotent, so a surface that validates twice warns once.

    :param kwargs: Descriptor keyword options; ``inverse_covariance`` is
        replaced in place when it is asymmetric.
    :param emit: Whether to issue the warning here. A caller with a refusal
        still ahead of it passes ``False``, warns once the call has succeeded,
        and so keeps this advisory from pre-empting that refusal.
    :returns: The warning message when the matrix was replaced, and ``False``
        when it was not. The message is returned whether or not ``emit`` was
        set, so a deferring caller has something to raise it with later.
    :warns UserWarning: When the supplied matrix is asymmetric beyond
        round-off, naming one offending pair with both of its values, unless
        ``emit`` is ``False``.
    """
    value = kwargs.get('inverse_covariance')
    if value is None:
        return False
    # Mirrors the native rule this replaces: the override belongs to one
    # metric, and on any other the layers below refuse it outright. A metric
    # that is not a string is one of those: C++ owns the name and refuses it,
    # so reading it here would raise AttributeError in front of that refusal
    # -- which is how the constructor came to answer a non-string metric
    # differently from pdist. Stand aside and let the owner speak.
    # ``str`` because the descriptor options coerce it that way too, so a
    # string-coercible selector reaches C++ as its text and must be judged
    # as its text here. Reading the raw object instead both crashed on one
    # whose ``__str__`` returns 'minkowski' and waved through an asymmetric
    # covariance on one returning 'mahalanobis'.
    # ``_descriptor_options_and_empties`` coerces ``metric`` to text and
    # writes it back, so by here it is the same string C++ was given.
    metric = kwargs.get('metric')
    spelling = 'standardized_euclidean' if metric is None else str(metric)
    if not isinstance(spelling, str) or spelling.lower() != 'mahalanobis':
        return False

    flat = np.asarray(value, dtype=np.float64).ravel()
    dim = math.isqrt(flat.size)
    # A non-square length and a non-finite entry are both refused downstream,
    # with a message about the fault the caller has to fix first. Standing
    # aside keeps this advisory out of the way of that refusal.
    if dim < 2 or dim * dim != flat.size or not np.all(np.isfinite(flat)):
        return False

    matrix = flat.reshape(dim, dim)
    pair = _first_asymmetric_pair(matrix)
    if pair is None:
        return False

    row, col = pair
    message = (
        f"inverse_covariance is not symmetric: entry [{row}][{col}] is "
        f"{float(matrix[row, col])!r} but [{col}][{row}] is "
        f"{float(matrix[col, row])!r}. The mahalanobis metric scores "
        f"(A + A.T) / 2, and that is what has been used here in place of the "
        f"matrix supplied. Pass (A + A.T) / 2 yourself if that is what you "
        f"meant, or mirror the entries you filled if it is not.")
    kwargs['inverse_covariance'] = (matrix + matrix.T) / 2.0
    if emit:
        warnings.warn(message, UserWarning)
    return message


def canonical_fingerprint_family(fp_type):
    """Return the canonical family for a spelling, or ``None`` if unrecognized.

    Mirrors ``normalize_family``
    (``src/comparisons/FingerprintComparison.cpp:124``). Callers reach this only
    after the C++ constructor has accepted ``fp_type``, so ``None`` means the
    alias table above is behind C++ rather than that the spelling is invalid.
    The family-keyed rules stand aside in that case: a family this module cannot
    name has no advisory rules to apply.
    """
    return _FAMILY_ALIASES.get(_default_selector(fp_type, 'morgan', 'fp_type'))


def _routing_family(fp_type):
    """Return the canonical family for routing, or ``None``. Never raises.

    Routing runs before the C++ constructor, so unlike
    :func:`canonical_fingerprint_family` it must not refuse a non-string: that
    value has to reach the SWIG setter, which refuses it with its own message.
    An unrecognised spelling is not routed either; the constructor then refuses
    it by name.

    :param fp_type: The family as the caller gave it.
    :returns: The canonical family, or ``None``.
    """
    if not isinstance(fp_type, str):
        return None
    return _FAMILY_ALIASES.get(fp_type.lower())


def _set_openeye_field(opts, key, value):
    """Write a named ``numbits``/``min_distance``/``max_distance`` to its ``oe_*`` field.

    -1 in an ``oe_*`` field means OpenEye's default, so a negative value is
    refused here, as the unsigned shared field's setter would refuse it,
    instead of being read as "use the default".

    :param opts: The ``FingerprintOptions`` being built.
    :param key: The option name the caller used.
    :param value: The value the caller gave.
    :raises OverflowError: If ``value`` is a negative integer.
    """
    if isinstance(value, int) and value < 0:
        raise OverflowError(f"{key} must be a non-negative integer; got {value}")
    setattr(opts, _OPENEYE_ROUTED_KEYS[key], value)


def _quoted_families(families):
    """Join family names as ``'a'``, ``'a' and 'b'`` or ``'a', 'b' and 'c'``."""
    names = [repr(family) for family in families]
    if len(names) == 1:
        return names[0]
    return f"{', '.join(names[:-1])} and {names[-1]}"


def numbits_is_inapplicable(named, storage):
    """Report whether an explicitly named ``numbits`` has no meaning here.

    One predicate serves both call sites in ``_build_fingerprint`` -- the
    pre-construction reset and the post-construction rejection -- and they must
    agree exactly. If the reset could ever fire where the rejection does not, a
    caller-supplied ``numbits`` would be silently discarded on a call that
    succeeds, which is the one outcome the explicitness rules exist to prevent.
    Sharing the predicate makes that drift impossible rather than merely
    unlikely.

    :param named: Option names the caller passed explicitly.
    :param storage: Selected storage, or ``None`` for the default.
    :returns: ``True`` when ``numbits`` was named and the storage is sparse.
    """
    return ('numbits' in named
            and _default_selector(storage, 'binary', 'storage') in _SPARSE_STORAGES)


def reject_inapplicable_fingerprint_kwargs(named, *, fp_type, storage, metric):
    """
    Reject an explicitly named option the rest of the configuration ignores.

    Only the Python surface can apply these rules. C++ receives a fully
    populated struct and cannot tell a deliberate value from a default, so it
    ignores unused fields instead -- a default-constructed ``FingerprintOptions``
    must stay a working Morgan configuration. Every message names the option
    that would have been silently ignored together with the setting that made
    it inert, and offers a way out -- a replacement option to pass, or the
    setting to change.

    ``use_chirality`` applies to the three OEFP families and is refused for
    the four OpenEye types, which take chirality from ``Chiral`` in
    ``atom_type`` and ``bond_type``. ``maccs`` refuses every width, range and
    mask option. Ten spellings fold onto seven families; see
    ``_FAMILY_ALIASES``.

    Every rule here is advisory: it reports an option C++ accepts and silently
    ignores. Callers reach this function only after the C++ constructor has
    accepted the configuration, which is what keeps an advisory message from
    pre-empting an authoritative one. See ``_build_fingerprint``.

    :param named: Option names the caller passed explicitly.
    :param fp_type: Selected fingerprint family.
    :param storage: Selected storage.
    :param metric: Selected metric name.
    :raises TypeError: If a named option does not apply to this configuration.
    """
    named = set(named)
    spelling = _default_selector(fp_type, 'morgan', 'fp_type')
    family = canonical_fingerprint_family(fp_type)
    store = _default_selector(storage, 'binary', 'storage')
    metric_name = _default_selector(metric, 'tanimoto', 'metric')

    if numbits_is_inapplicable(named, storage):
        raise TypeError(
            f"numbits does not apply to storage={store!r}: a sparse "
            f"fingerprint keeps its family's own domain rather than folding to "
            f"a chosen width. Drop numbits, or use storage='binary'. "
            f"storage='count' folds to a width too, but only together with a "
            f"numeric metric such as 'manhattan': the default 'tanimoto' is a "
            f"bit-set metric and counted storage refuses it.")

    if family == 'maccs':
        for key in _MACCS_REFUSED_KEYS:
            if key in named:
                raise TypeError(
                    f"{key} does not apply to fp_type={spelling!r}: maccs is "
                    f"a fixed 166-key fingerprint and takes no parameters. "
                    f"Drop {key}, or select another fp_type.")

    if family in _OPENEYE_FAMILIES and 'use_chirality' in named:
        raise TypeError(
            f"use_chirality does not apply to fp_type={spelling!r}: OpenEye "
            f"fingerprints take chirality from 'Chiral' in atom_type and "
            f"bond_type, and OpenEye's default atom types include it. Drop "
            f"use_chirality, or select one of "
            f"{_quoted_families(_OEFP_FAMILIES)}.")

    # A family C++ accepted but this module does not know yields family=None.
    # Standing aside then makes the alias table's staleness benign in both
    # directions: an unknown family loses its advisory rules and nothing else.
    # Firing instead would reject a key against a family we cannot name.
    for key, families in (() if family is None else _FAMILY_ONLY_KEYS.items()):
        if key in named and family not in families:
            tail = ("or select that family."
                    if len(families) == 1
                    else "or select one of those families.")
            replacement = _FAMILY_REPLACEMENT[family]
            way_out = (f"Use {replacement} instead" if replacement
                       else f"Drop {key}")
            raise TypeError(
                f"{key} does not apply to fp_type={spelling!r}; it belongs "
                f"to {_quoted_families(families)}. {way_out}, {tail}")

    for key, owner in _METRIC_ONLY_KEYS.items():
        if key in named and metric_name != owner:
            raise TypeError(
                f"{key} does not apply to metric={metric_name!r}; it belongs "
                f"to {owner!r}. Drop {key}, or select metric={owner!r}.")


def _build_fingerprint(items, similarity, kwargs, symmetric):
    """Build a :class:`FingerprintComparison` from keyword options."""
    # Captured before the pops: the explicitness rules turn on which options
    # the caller named, which is exactly what the pops destroy. A ``None``
    # value is not a named option -- see _set_if_given -- so a rule keyed on an
    # option the caller declined to set must not fire.
    named = {key for key, value in kwargs.items() if value is not None}

    opts = FingerprintOptions()
    opts.similarity = similarity
    # circular, tree and path read their width and range from the oe_* fields,
    # whose -1 default is OpenEye's own default for the type. Only a named
    # option is routed, so an unnamed one takes OpenEye's value rather than
    # the 2048-bit width and the atom-pair 1-30 range.
    routed = _routing_family(kwargs.get('fp_type')) in _OPENEYE_PARAMETERIZED
    for key in _FINGERPRINT_KEYS:
        if key in kwargs:
            value = kwargs.pop(key)
            if routed and key in _OPENEYE_ROUTED_KEYS and value is not None:
                _set_openeye_field(opts, key, value)
            else:
                _set_if_given(opts, key, value)
    if kwargs:
        raise TypeError(
            f"Unknown kwargs for fingerprint comparison: {list(kwargs)}")

    # Morgan's sparse generators validate a num_bits they do not read: with
    # storage='sparse' and numbits=0 the constructor raises "Morgan num_bits
    # must be greater than zero", which names the one remedy that cannot work
    # -- a positive numbits is rejected below, and only dropping it succeeds.
    # atom_pair and topological_torsions accept numbits=0 under sparse storage,
    # which is what makes this an upstream OEFP inconsistency rather than a
    # rule to mirror here. Reset the field so C++ never validates a value it
    # will not read.
    #
    # No caller-supplied value is silently discarded: numbits_is_inapplicable
    # guards both this reset and the rejection below, so every call that
    # reaches this line goes on to raise by name -- from the constructor if
    # something else is wrong, from the rejector otherwise.
    if numbits_is_inapplicable(named, opts.storage):
        opts.numbits = FingerprintOptions().numbits

    # C++ speaks first, and that ordering is the whole design. The constructor
    # validates every selector and every metric parameter it owns; anything it
    # rejects raises here, so no advisory rule below can pre-empt an
    # authoritative error by naming a remedy that cannot make the call valid.
    # Having Python predict the verdict instead does not work: the advisory
    # rules below cannot enumerate every case the constructor refuses, so one
    # placed ahead of it will eventually answer for a call it cannot judge.
    #
    # Construction is not free -- it computes the fingerprints, and the cost
    # scales with molecule size: roughly 10 ms for 400 molecules of 120 heavy
    # atoms, which is nearly all of what that pdist costs. Ordering it first is
    # still free on the success path, because pdist builds this same object
    # anyway and reuses it. What it costs is one wasted fingerprint pass before
    # an advisory raise, about 17 ms for 2000 small molecules. That is the
    # price of an authoritative message, and it is worth paying.
    comparison = _FingerprintComparison(items, opts)

    reject_inapplicable_fingerprint_kwargs(
        named, fp_type=opts.fp_type, storage=opts.storage, metric=opts.metric)

    # Tversky is symmetric only when alpha == beta, which the condensed pdist
    # form requires. Rejecting here names both parameters; the C++
    # ValidateForPDist message can only report the metric. No precondition is
    # needed any more: an unrecognized metric or an out-of-range weight has
    # already raised at construction above.
    if (symmetric and opts.metric.lower() == 'tversky'
            and opts.tversky_alpha != opts.tversky_beta):
        raise ValueError(
            "pdist requires a symmetric metric, but tversky with "
            f"tversky_alpha={opts.tversky_alpha} and "
            f"tversky_beta={opts.tversky_beta} is asymmetric. Use equal "
            "alpha and beta, or compute a rectangular result with cdist.")

    return comparison, "fingerprint"


def _build_rocs(items, similarity, kwargs, symmetric):
    """Build a :class:`ROCSComparison` from keyword options."""
    opts = ROCSOptions()
    opts.similarity = similarity
    if 'score_type' in kwargs:
        st = kwargs.pop('score_type')
        if st is not None:
            score_map = {
                'combo_norm': _oecluster.ROCSScoreType_ComboNorm,
                'combo': _oecluster.ROCSScoreType_Combo,
                'shape': _oecluster.ROCSScoreType_Shape,
                'color': _oecluster.ROCSScoreType_Color,
            }
            if st not in score_map:
                raise ValueError(f"Unknown ROCS score type: {st}")
            opts.score_type = score_map[st]
    if 'color_ff_type' in kwargs:
        _set_if_given(opts, 'color_ff_type', kwargs.pop('color_ff_type'))
    if kwargs:
        raise TypeError(f"Unknown kwargs for rocs comparison: {list(kwargs)}")
    return _ROCSComparison(items, opts), "rocs"


def _build_superpose(items, similarity, kwargs, symmetric, *, default_method):
    """Build a :class:`SuperposeComparison` from keyword options."""
    opts = SuperposeOptions()
    opts.similarity = similarity
    method = kwargs.pop('method', None)
    if method is None:
        method = default_method
    elif not method and default_method is not None:
        # The sitehopper alias implies its own method, so an unusable value
        # falls back to the one the alias is named for -- the base chain's
        # behavior, preserved deliberately. On plain superpose there is no
        # implied method, so default_method is None and an unusable value
        # falls through to the ValueError below rather than being replaced by
        # a C++ default the caller never asked for.
        method = default_method
    if method is not None:
        method_map = {
            'global_carbon_alpha': _oecluster.SuperposeMethod_GlobalCarbonAlpha,
            'global': _oecluster.SuperposeMethod_Global,
            'ddm': _oecluster.SuperposeMethod_DDM,
            'weighted': _oecluster.SuperposeMethod_Weighted,
            'sse': _oecluster.SuperposeMethod_SSE,
            'sitehopper': _oecluster.SuperposeMethod_SiteHopper,
        }
        if method not in method_map:
            raise ValueError(f"Unknown superpose method: {method}")
        opts.method = method_map[method]
    if 'score_type' in kwargs:
        st = kwargs.pop('score_type')
        if st is not None:
            st_map = {
                'auto': _oecluster.SuperposeScoreType_Auto,
                'rmsd': _oecluster.SuperposeScoreType_RMSD,
                'tanimoto': _oecluster.SuperposeScoreType_Tanimoto,
                'patch_score': _oecluster.SuperposeScoreType_PatchScore,
            }
            if st not in st_map:
                raise ValueError(f"Unknown superpose score type: {st}")
            opts.score_type = st_map[st]
    if 'predicate' in kwargs:
        _set_if_given(opts, 'predicate', kwargs.pop('predicate'))
    if 'ref_predicate' in kwargs:
        _set_if_given(opts, 'ref_predicate', kwargs.pop('ref_predicate'))
    if 'fit_predicate' in kwargs:
        _set_if_given(opts, 'fit_predicate', kwargs.pop('fit_predicate'))
    if kwargs:
        raise TypeError(
            f"Unknown kwargs for superpose comparison: {list(kwargs)}")
    comparison_obj = _SuperposeComparison(items, opts)
    return comparison_obj, comparison_obj.ComparisonName()


def _string_vector(values):
    """Convert a Python sequence into a SWIG ``StringVector``."""
    vector = _oecluster.StringVector()
    for value in values:
        vector.push_back(str(value))
    return vector


def _double_vector(values):
    """Convert a Python sequence into a SWIG ``DoubleVector``."""
    vector = _oecluster.DoubleVector()
    for value in values:
        vector.push_back(float(value))
    return vector


def _empty_option_error(name):
    """
    Build the refusal for a descriptor option supplied as an empty sequence.

    Emptiness is the native layer's own encoding of "no override":
    ``DescriptorComparison.cpp`` keys ``has_override`` and the
    ``variances``/``inverse_covariance`` pairing rules off ``.empty()``, and a
    selection option left empty resolves to the same default schema as one
    never set. An empty sequence therefore arrives in C++ indistinguishable
    from an omitted option, so Python is the only place the two can still be
    told apart.

    Returned rather than raised so the caller chooses *when* it fires. This is
    an advisory rule of this layer's own and it ranks last among the checks
    that need no molecules, so a caller with an authoritative verdict to run
    first has to be able to hold it back.

    :param name: The keyword option name, used in the message.
    :returns: The ``ValueError`` to raise.
    """
    return ValueError(
        f"{name}= was given as an empty sequence, which the descriptor "
        f"layer cannot tell apart from never passing it. Pass the values "
        f"you want, or omit {name}= to take the default.")


_DESCRIPTOR_KEYS = (
    'sources',
    'columns',
    'groups',
    'metric',
    'variances',
    'inverse_covariance',
    'missing',
    'p',
)

# The subset carrying a sequence, which is the subset an empty value can be
# passed to. Each name is also the ``DescriptorOptions`` field name.
_DESCRIPTOR_SEQUENCE_KEYS = (
    'sources',
    'columns',
    'groups',
    'variances',
    'inverse_covariance',
)


def _descriptor_options_and_empties(kwargs):
    """
    Build a :class:`DescriptorOptions` and report its empty sequence options.

    Conversion is separated from the refusal because deciding a sequence is
    empty requires converting it, while the refusal itself must wait: it ranks
    last among the checks that read no molecules, and raising during the
    conversion would put it ahead of every one of them. Callers with a verdict
    to give precedence to run it against the returned options and raise
    afterwards; callers with none use :func:`descriptor_options`.

    An empty vector is assigned rather than skipped. Every sequence field of
    ``DescriptorOptions`` default-constructs empty, so the two leave the object
    in the same state, and the validator therefore rules on exactly the request
    the caller made.

    :param kwargs: Comparison keyword options, read but never consumed.
    :returns: A ``(options, empty)`` pair, where ``empty`` names the sequence
        options that were supplied as empty sequences, in signature order.
    """
    opts = DescriptorOptions()
    if kwargs.get('sources') is not None:
        opts.sources = _string_vector(kwargs['sources'])
    if kwargs.get('columns') is not None:
        opts.columns = _string_vector(kwargs['columns'])
    if kwargs.get('groups') is not None:
        opts.groups = _string_vector(kwargs['groups'])
    if kwargs.get('metric') is not None:
        # Coerced once and written back, so every later reader -- the
        # applicability rules, the asymmetry advisory, a second build on the
        # constructor path -- judges the same text C++ was given. A
        # ``__str__`` answering differently on successive calls would
        # otherwise let them disagree, which is the hazard the cdist cutoff
        # had and is resolved the same way: decide once, reuse the decision.
        opts.metric = str(kwargs['metric'])
        # Read back off the options, not from the str() result: ``str`` may
        # return a *subclass* whose __str__ is overridden, and SWIG stores
        # that object's payload while a later Python reader would call the
        # method again and get something else. The getter hands back the
        # exact built-in string C++ holds.
        kwargs['metric'] = opts.metric
    if kwargs.get('variances') is not None:
        opts.variances = _double_vector(kwargs['variances'])
    if kwargs.get('inverse_covariance') is not None:
        opts.inverse_covariance = _double_vector(
            np.asarray(kwargs['inverse_covariance'], dtype=np.float64).ravel())
    if kwargs.get('missing') is not None:
        opts.missing = str(kwargs['missing']).lower()
    if kwargs.get('p') is not None:
        opts.p = float(kwargs['p'])

    # Read back off the options rather than off kwargs, so that the 2-D
    # inverse_covariance form is judged by what the ravel produced.
    empty = [name for name in _DESCRIPTOR_SEQUENCE_KEYS
             if kwargs.get(name) is not None and len(getattr(opts, name)) == 0]
    return opts, empty


def descriptor_options(kwargs):
    """
    Build a :class:`DescriptorOptions` from keyword options.

    Reads ``kwargs`` without consuming it, because the normalizer runs before
    the builder and both need the same options.

    Refuses an empty sequence option on the spot, which is correct only for a
    caller that has no argument-level verdict of its own left to give. The
    callers that do -- ``_validate_descriptor``, and the prebuilt
    ``DescriptorComparison`` -- use
    :func:`_descriptor_options_and_empties` and raise after that verdict.

    :param kwargs: Comparison keyword options.
    :returns: A populated ``DescriptorOptions``.
    :raises ValueError: If any sequence-valued option was passed as an empty
        sequence, which C++ cannot distinguish from an omitted option.
    """
    opts, empty = _descriptor_options_and_empties(kwargs)
    if empty:
        raise _empty_option_error(empty[0])
    return opts


def _normalize_descriptor(items, kwargs):
    """Drop molecules missing a descriptor value under the complete-case policy."""
    # Only ``None`` is unspecified, as in ``_default_selector``. Folding any
    # other value onto the default would run the complete-case filter for a
    # policy the caller never chose, and that filter can empty the item list
    # and raise before C++ ever reports the value as invalid.
    missing = kwargs.get('missing')
    policy = 'complete_case' if missing is None else str(missing).lower()
    if policy != 'complete_case':
        return items, []

    excluded = sorted(
        int(index) for index in _oecluster.descriptor_excluded_indices(
            items, descriptor_options(kwargs)))
    if not excluded:
        return items, []

    dropped = set(excluded)
    kept = [item for idx, item in enumerate(items) if idx not in dropped]
    return kept, [[idx, "missing-descriptor"] for idx in excluded]


def _validate_descriptor(similarity, kwargs):
    """Reject descriptor arguments before any molecule is read.

    Four of the rules are this layer's own -- no similarity form, no unknown
    keyword, no inapplicable ``p``, no empty sequence option. The option values
    go to ``validate_descriptor_options``, which does not answer for every
    mistake C++ can decide without molecules; the comment on that call says
    which it leaves downstream.

    The rules run in the order the caller has to fix them. The two names come
    first because neither depends on a value being readable at all. The ``p``
    refusal and then the emptiness refusal come last, after the C++ verdicts:
    each is this layer's own advisory rule, and a caller who also misspelled
    the metric must be told about the metric, which neither dropping ``p`` nor
    editing the empty sequence would resolve. What that ordering does not
    reach is a source, column or group name on a request
    with no override, which the validator resolves no schema for and so leaves
    downstream; the guard therefore does precede *that* report.

    Registered as the comparison's validator so the whole band also runs before
    ``_normalize_descriptor``, whose complete-case filter can empty the item
    list and have ``pdist`` refuse the shape instead of the argument. Reads
    ``kwargs`` without popping: the normalizer and then the builder still need
    every key, and ``build_comparison`` treats leftovers as a builder bug.

    :param similarity: Whether the caller asked for similarities.
    :param kwargs: Comparison keyword options, read but never consumed.
    :raises ValueError: If similarities were requested, or if a sequence-valued
        option was passed as an empty sequence.
    :raises TypeError: If any keyword option is not a descriptor option, or if
        ``p`` is supplied with a metric that does not take it. The ``p`` rule
        is the last in the band bar one, so it reports only on a request that
        converted cleanly and that C++ accepted on what it can see without
        molecules. Against the schema-dependent checks it has no fixed
        order -- an override resolves the schema earlier and moves them --
        so a request with two faults may report either.
    :raises RuntimeError: If C++ refuses an option value outright, which
        includes a metric that is unknown or unavailable on this surface --
        that verdict comes before the ``p`` rule, so it is what a caller who
        got both wrong sees.
    """
    if similarity:
        raise ValueError(
            "the descriptor comparison has no similarity form: it measures "
            "distance in descriptor space. Use similarity=False.")

    unknown = [key for key in kwargs if key not in _DESCRIPTOR_KEYS]
    if unknown:
        raise TypeError(
            f"Unknown kwargs for descriptor comparison: {unknown}")

    # Only C++ can rule on a value: the metric table lives in a private header
    # and is not reachable from here, so a Python copy of it would be a second
    # source of truth that drifts. ``validate_descriptor_options`` decides with
    # no molecules in hand, which is what lets it run before the
    # filter -- including the rules matching ``variances`` and
    # ``inverse_covariance`` to the selected columns, since the schema comes
    # from ``sources`` alone. One of those is the semidefinite verdict on an
    # ``inverse_covariance`` override, which costs an eigendecomposition and is
    # paid again by ``descriptor_excluded_indices`` and by the constructor,
    # neither of which reuses this one. It stops short of the source, column
    # and group names on a request with no override: resolving those needs a
    # schema, and with no override nothing on that path asks for one to be
    # built, so C++ reports them further down instead. Everything else left
    # downstream reads the input; among those, the minimum input size, the
    # complete-case row check, the refusal when every selected column is
    # dropped. None of it can be decided here.
    opts, empty = _descriptor_options_and_empties(kwargs)
    _oecluster.validate_descriptor_options(opts)

    # After the C++ verdicts, so a caller who also misspelled the metric is
    # told about the metric; before the emptiness refusal, which keeps the
    # last position its comment below claims.
    refuse_inapplicable_p(kwargs)

    # Last in the band, so none of the verdicts above is pre-empted. Building
    # the options is what discovers the emptiness, which is why the refusal is
    # carried this far rather than raised where it was found.
    #
    # Not a repeat of the builder's copy. ``cdist`` refuses an input set that
    # arrived empty between here and the builder, so deleting this raise makes
    # ``cdist([], b, "descriptor", columns=[])`` report the shape instead.
    if empty:
        raise _empty_option_error(empty[0])


def _build_descriptor(items, similarity, kwargs, symmetric):
    """Build a :class:`DescriptorComparison` from keyword options."""
    # ``build_comparison`` is a module-level entry point, reachable without the
    # ``validate_request`` call ``pdist`` and ``cdist`` make first, so the
    # builder stays the enforcing copy.
    _validate_descriptor(similarity, kwargs)

    # Substitute the matrix here and warn only once the comparison exists,
    # which is the same shape the ``DescriptorComparison`` constructor uses.
    # It lives in the builder rather than in the validator because the
    # validator is not last: the emptiness refusal follows it, normalization
    # can empty the item list after that, and the C++ constructor below gives
    # verdicts of its own. Warning from there put an advisory in front of all
    # three, and under ``-W error`` it replaced them.
    asymmetry = symmetrize_inverse_covariance(kwargs, emit=False)

    opts = descriptor_options(kwargs)
    for key in _DESCRIPTOR_KEYS:
        kwargs.pop(key, None)

    comparison = _DescriptorComparison(items, opts)
    if asymmetry:
        # Four frames out is the caller of pdist, cdist or build_comparison:
        # this function, build_comparison, the entry point, then them.
        warnings.warn(asymmetry, UserWarning, stacklevel=4)
    return comparison, "descriptor"


# expand_conformers is a Python-only normalizer key, never reaching RMSDOptions.
_RMSD_KEYS = ('overlay', 'automorph', 'heavy_only', 'expand_conformers')


def rmsd_options(kwargs):
    """
    Build an :class:`RMSDOptions` from keyword options.

    Reads ``kwargs`` without consuming it.

    :param kwargs: Comparison keyword options.
    :returns: A populated ``RMSDOptions``.
    """
    opts = RMSDOptions()
    _set_if_given(opts, 'overlay', kwargs.get('overlay'))
    _set_if_given(opts, 'automorph', kwargs.get('automorph'))
    _set_if_given(opts, 'heavy_only', kwargs.get('heavy_only'))
    return opts


def _expand_conformers_requested(kwargs):
    """
    Read the ``expand_conformers`` flag, refusing a value that is not boolean.

    ``numpy.bool_`` counts as boolean here, matching
    :func:`oecluster._gate.require_metric`. The three C++ options do not accept
    it, because their SWIG setters take a plain ``bool``.

    :param kwargs: Comparison keyword options, read but never consumed.
    :returns: Whether multi-conformer molecules should be expanded. Omitting
        the flag, or passing ``None``, means yes.
    :raises TypeError: If ``expand_conformers`` is given a value other than
        ``None``, a bool, or a ``numpy.bool_``.
    """
    expand = kwargs.get('expand_conformers')
    if expand is None:
        return True
    if not isinstance(expand, (bool, np.bool_)):
        raise TypeError(
            "expand_conformers must be True or False, "
            f"not {type(expand).__name__} ({expand!r}). "
            "Accepting anything else would let a value like 'false' or 0 "
            "settle the expansion by truthiness rather than by what the "
            "caller wrote.")
    return bool(expand)


def _item_type_name(item):
    """
    Name a refused item's type as the native refusals do.

    As in ``_oecluster_item_type_name`` in swig/oecluster.i, the name is
    ``<unnamed type>`` when reading ``__name__`` raises an ``Exception`` or
    gives something other than a string. Any other ``BaseException``, such as
    ``KeyboardInterrupt`` or ``SystemExit``, propagates unchanged. A ``str``
    subclass contributes its contents rather than its own ``__str__`` or
    ``__format__``.

    :param item: The refused item.
    :returns: The type name, as a plain ``str``.
    """
    name: object = None
    try:
        name = type(item).__name__
    except Exception:  # noqa: BLE001, S110 - a failing name still owes the refusal
        pass
    if not isinstance(name, str):
        return "<unnamed type>"
    return str.__str__(name)


def _molecule_item_error(index, item, tail):
    """
    Build the ``TypeError`` a native molecule list conversion raises for a
    refused item, marked as a conversion's own.

    :param index: The item's position in the list.
    :param item: The refused item.
    :param tail: Why it was refused, such as ``", not an OEMol"``.
    :returns: The marked ``TypeError``, for the caller to raise.
    """
    error = TypeError(
        f"molecule list item {index} is a {_item_type_name(item)}{tail}")
    setattr(error, _ITEM_INDEX_ATTRIBUTE, index)
    return error


def _require_oemol_items(items):
    """
    Refuse an item the strict ``OEMol`` list conversion would refuse, in its
    words, before anything is read from it.

    Conformer expansion calls ``NumConfs`` and ``GetTitle`` on each item
    before the comparison is built, so an item that only claims to be a
    molecule would otherwise reach OEChem's own binding, with an error naming
    a method rather than the item. The check is the conversion's own cast
    check, without the copy the conversion makes of each molecule. Where
    nothing is expanded, the native conversion refuses the item itself.

    The check verifies the object one read of ``this`` gives. An item whose
    ``this`` changes from read to read can still show OEChem's own methods a
    different object afterwards; the native conversion, which pins the
    reference it verified, is what keeps such an item out of oecluster's
    native code.

    :param items: The items given to the RMSD comparison.
    :raises TypeError: For the first item that is not an ``OEMol``, whose
        ``this`` is not an ``OEMol``'s, or that wraps no molecule, as an
        ``OEMol`` made by ``__new__`` without ``__init__`` does.
    :raises RuntimeError: For an item whose SWIG type is in no SWIG runtime
        oecluster can read.
    """
    from openeye import oechem

    for index, item in enumerate(items):
        if not isinstance(item, oechem.OEMol):
            raise _molecule_item_error(index, item, ", not an OEMol")
        # Any exception but AttributeError from reading ``this`` propagates,
        # as the native conversion propagates it; an AttributeError means the
        # item wraps nothing, which the check answers as 2.
        verdict = _oecluster._swig_cast_verdict(
            item, "_p_OEChem__OEMCMolBase")
        if verdict == 1:
            continue
        if verdict == 0:
            raise _molecule_item_error(index, item, ", not an OEMol")
        if verdict == 2:
            raise _molecule_item_error(index, item, " that wraps no molecule")
        # 3: mirrors the native refusal, which carries no item index.
        loaded = ", ".join(sorted(
            name for name in sys.modules
            if isinstance(name, str) and name.startswith("swig_runtime_data"))
        ) or "none"
        raise RuntimeError(
            f"molecule list item is a {_item_type_name(item)} whose SWIG type "
            f"is in no SWIG runtime oecluster can read (loaded: {loaded})")


def _normalize_rmsd(items, kwargs):
    """
    Expand multi-conformer molecules into one molecule per pose.

    ``OERMSD`` compares a single pose against a single pose, so each conformer
    becomes its own item, titled ``"<title>:conf<n>"``. Multi-conformer inputs
    are expanded into copies; single-conformer inputs pass through unchanged.
    Either way the caller's molecules are untouched, because the comparison
    takes its own snapshot.
    """
    if not _expand_conformers_requested(kwargs):
        return items, []

    _require_oemol_items(items)

    from openeye import oechem

    expanded = []
    for idx, item in enumerate(items):
        num_confs = item.NumConfs() if hasattr(item, "NumConfs") else 1
        if num_confs <= 1:
            expanded.append(item)
            continue
        title = item.GetTitle() or f"mol_{idx}"
        for conf_index, conf in enumerate(item.GetConfs()):
            single = oechem.OEMol()
            oechem.OEAddMols(single, oechem.OEGraphMol(item))
            src = oechem.OEFloatArray(conf.GetMaxAtomIdx() * 3)
            conf.GetCoords(src)
            dst = oechem.OEFloatArray(single.GetMaxAtomIdx() * 3)
            # strict=True because a length mismatch would otherwise be silent:
            # OEFloatArray zero-initializes, so the unwritten atoms would sit at
            # the origin and produce a plausible-looking distance.
            for src_atom, dst_atom in zip(
                    conf.GetAtoms(), single.GetAtoms(), strict=True):
                for axis in range(3):
                    dst[dst_atom.GetIdx() * 3 + axis] = src[
                        src_atom.GetIdx() * 3 + axis]
            single.SetCoords(dst)
            single.SetTitle(f"{title}:conf{conf_index}")
            expanded.append(single)
    return expanded, []


def _validate_rmsd(similarity, kwargs):
    """Reject RMSD arguments before any molecule is read.

    Registered as the comparison's validator so it runs ahead of
    ``_normalize_rmsd`` and, in :func:`oecluster.cdist`, ahead of the cutoff
    and arrived-empty guards. Without it,
    ``cdist(a, b, "rmsd", similarity=True, cutoff=0.5)`` would report the
    cutoff and name a remedy that cannot work, instead of naming the argument
    the caller has to fix.

    :param similarity: Whether the caller asked for similarities.
    :param kwargs: Comparison keyword options, read but never consumed.
    :raises ValueError: If similarities were requested.
    :raises TypeError: If any keyword option is not an RMSD option, if
        ``expand_conformers`` is given a value other than ``None``, a bool, or
        a ``numpy.bool_``, or if an option value is of a type ``RMSDOptions``
        will not take.
    """
    if similarity:
        raise ValueError(
            "the rmsd comparison has no similarity form: RMSD is a distance "
            "in angstroms. Use similarity=False.")
    unknown = [key for key in kwargs if key not in _RMSD_KEYS]
    if unknown:
        raise TypeError(f"Unknown kwargs for rmsd comparison: {unknown}")
    _expand_conformers_requested(kwargs)
    # Building the options here is what puts the option-value refusals ahead of
    # cdist's guards too. Without it, cdist([], b, "rmsd", overlay="false")
    # reports the empty input set -- the same misdirection the similarity check
    # above exists to prevent.
    rmsd_options(kwargs)


def _build_rmsd(items, similarity, kwargs, symmetric):
    """Build an :class:`RMSDComparison` from keyword options."""
    # ``build_comparison`` is a module-level entry point, reachable without the
    # ``validate_request`` call ``pdist`` and ``cdist`` make first, so the
    # builder stays the enforcing copy.
    _validate_rmsd(similarity, kwargs)

    opts = rmsd_options(kwargs)
    for key in _RMSD_KEYS:
        kwargs.pop(key, None)

    return _RMSDComparison(items, opts), "rmsd"


# similarity is deliberately absent: it is not a keyword option but its own
# positional argument on the builder, and MCSOptions leaves it False.
_MCS_KEYS = ('search_mode', 'match_level', 'max_matches')

# The scoped C++ enums flatten to module-level names in the generated wrapper,
# the way SuperposeMethod does above.
_MCS_SEARCH_MODES = {
    'approximate': _oecluster.MCSSearchMode_Approximate,
    'exhaustive': _oecluster.MCSSearchMode_Exhaustive,
}

_MCS_MATCH_LEVELS = {
    'default': _oecluster.MCSMatchLevel_Default,
    'exact': _oecluster.MCSMatchLevel_Exact,
    'loose': _oecluster.MCSMatchLevel_Loose,
}


def mcs_options(kwargs):
    """
    Build an :class:`MCSOptions` from keyword options.

    Reads ``kwargs`` without consuming it, so the validator and the builder can
    both call it. ``similarity`` is never set here, because it is not an
    ``_MCS_KEYS`` member: each of the two construction sites assigns it from its
    own argument.

    :param kwargs: Comparison keyword options.
    :returns: A populated ``MCSOptions``.
    :raises TypeError: If ``search_mode`` or ``match_level`` is neither a string
        nor ``None``, if ``max_matches`` is a bool, or if ``max_matches`` is of
        a type ``MCSOptions`` will not take.
    :raises OverflowError: If ``max_matches`` is outside the range of an
        ``unsigned int``, such as ``-1`` or ``2**40``.
    :raises ValueError: If ``search_mode`` or ``match_level`` names a mode the
        comparison does not have. Names are resolved by lookup, never by
        truthiness.
    """
    opts = MCSOptions()
    search_mode = kwargs.get('search_mode')
    if search_mode is not None:
        key = _default_selector(search_mode, 'approximate', 'search_mode')
        if key not in _MCS_SEARCH_MODES:
            raise ValueError(f"Unknown MCS search mode: {search_mode}")
        opts.search_mode = _MCS_SEARCH_MODES[key]
    match_level = kwargs.get('match_level')
    if match_level is not None:
        key = _default_selector(match_level, 'default', 'match_level')
        if key not in _MCS_MATCH_LEVELS:
            raise ValueError(f"Unknown MCS match level: {match_level}")
        opts.match_level = _MCS_MATCH_LEVELS[key]
    # bool is an int subclass, so the SWIG ``unsigned int`` typemap -- the
    # type check every other option here leans on -- reads True as a budget
    # of 1. That is the most destructive value the option has: it moves
    # morphine against penicillin G from 0.717949 to 0.958333. Refuse it
    # explicitly rather than let the typemap wave it through.
    max_matches = kwargs.get('max_matches')
    if isinstance(max_matches, bool):
        raise TypeError(
            "max_matches must be an integer, not a bool: True would be read "
            "as a match budget of 1, which silently corrupts scores")
    _set_if_given(opts, 'max_matches', max_matches)
    return opts


def _validate_mcs(similarity, kwargs):
    """Reject MCS arguments before any molecule is read.

    Registered as the comparison's validator so that, in :func:`oecluster.cdist`,
    an unknown keyword or an unusable ``search_mode`` is reported ahead of the
    cutoff and arrived-empty guards, which would otherwise name a remedy that
    cannot fix it.

    :param similarity: Whether the caller asked for similarities. MCS supports
        both orientations -- bond Tanimoto is natively a similarity and the
        distance is the derived form -- so nothing is refused on it. The
        parameter is here because the validator contract passes it.
    :param kwargs: Comparison keyword options, read but never consumed.
    :raises TypeError: If any keyword option is not an MCS option, if
        ``max_matches`` is a bool, or if an option value is of a type
        ``MCSOptions`` will not take.
    :raises OverflowError: If ``max_matches`` is outside the range of an
        ``unsigned int``, such as ``-1`` or ``2**40``.
    :raises ValueError: If ``search_mode`` or ``match_level`` names a mode the
        comparison does not have.
    """
    unknown = [key for key in kwargs if key not in _MCS_KEYS]
    if unknown:
        raise TypeError(f"Unknown kwargs for mcs comparison: {unknown}")
    # Building the options here is what puts the enum-name and option-value
    # type refusals ahead of cdist's guards too.
    mcs_options(kwargs)


def _build_mcs(items, similarity, kwargs, symmetric):
    """Build an :class:`MCSComparison` from keyword options."""
    # ``build_comparison`` is a module-level entry point, reachable without the
    # ``validate_request`` call ``pdist`` and ``cdist`` make first, so the
    # builder stays the enforcing copy.
    _validate_mcs(similarity, kwargs)

    opts = mcs_options(kwargs)
    # mcs_options never sets this, because similarity is not an _MCS_KEYS
    # member. The top-level MCSComparison wrapper carries its own copy of this
    # line for the same reason. Assigned raw, as every sibling builder does, so
    # the SWIG bool typemap refuses a string the caller meant as false.
    opts.similarity = similarity
    for key in _MCS_KEYS:
        kwargs.pop(key, None)

    return _MCSComparison(items, opts), "mcs"


register_comparison("fingerprint", _build_fingerprint)
register_comparison("rocs", _build_rocs)
register_comparison(
    "superpose",
    lambda items, similarity, kwargs, symmetric: _build_superpose(
        items, similarity, kwargs, symmetric, default_method=None))
register_comparison(
    "sitehopper",
    lambda items, similarity, kwargs, symmetric: _build_superpose(
        items, similarity, kwargs, symmetric, default_method="sitehopper"))
register_comparison("descriptor", _build_descriptor, _normalize_descriptor,
                    _validate_descriptor)
register_comparison("rmsd", _build_rmsd, _normalize_rmsd, _validate_rmsd)
# No normalizer: MCS is topological, so multi-conformer input passes through
# untouched and 3D coordinates are irrelevant.
register_comparison("mcs", _build_mcs, None, _validate_mcs)
