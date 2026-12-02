/**
 * @file DescriptorComparison.h
 * @brief Pairwise comparison over numeric molecular descriptors.
 */

#ifndef OECLUSTER_COMPARISONS_DESCRIPTORCOMPARISON_H
#define OECLUSTER_COMPARISONS_DESCRIPTORCOMPARISON_H

#include <cstddef>
#include <memory>
#include <string>
#include <vector>
#include "oecluster/PairwiseComparison.h"

namespace OEChem { class OEMolBase; }

namespace OECluster {

/**
 * @brief Descriptor source, column selection, metric, and missing-value policy.
 *
 * ``variances`` and ``inverse_covariance`` are mutually exclusive overrides for
 * the two fitted metrics. Supplying one skips fitting and skips the
 * variance drop, so the selection is used exactly as given.
 */
struct DescriptorOptions {
    std::vector<std::string> sources;  ///< Empty selects {"openeye"}.
    std::vector<std::string> columns;  ///< Explicit column names; empty selects all.
    std::vector<std::string> groups;   ///< Group names, unioned with ``columns``.
    std::string metric = "standardized_euclidean";
    std::vector<double> variances;          ///< standardized_euclidean override.
    /// mahalanobis override, row-major square. Scored as (M + M^T) / 2, so an
    /// asymmetric matrix is reinterpreted rather than refused. No tolerance can
    /// separate a caller's mistake from the round-off of a real inverse: a
    /// perturbation below any threshold still moves a distance arbitrarily far
    /// in relative terms, because v^T M v can be arbitrarily small along a
    /// weakly constrained direction. C++ therefore takes the matrix as given;
    /// the Python layer reports the substitution and performs it, warning when
    /// an entry pair differs by more than 1e-6 of its own Cauchy-Schwarz scale,
    /// or has one side zero and the other above 1e-6/n of it. That band gates a
    /// warning rather than a refusal, so it sits close to genuine round-off:
    /// measured, a legitimate inverse stays under it to about condition number
    /// 1e10. A C++ caller who wants the same report must compare against
    /// (M + M^T) / 2 itself.
    std::vector<double> inverse_covariance;
    std::string missing = "complete_case";  ///< complete_case | propagate | ignore.
    double p = 2.0;                         ///< Minkowski order.
};

/**
 * @brief Descriptor-space pairwise comparison backed by OEFP numeric kernels.
 *
 * Descriptors are computed once during construction and shared across clones
 * through ``std::shared_ptr``, matching FingerprintComparison.
 *
 * Under ``missing="complete_case"`` the constructor requires every selected
 * value to be present and finite; call ``descriptor_excluded_indices`` first and
 * pass only the retained molecules. Filtering deliberately lives outside the
 * comparison so that ``Size()`` always equals the input count, which is what the
 * cdist split index is measured against.
 *
 * Rows are checked against the full requested selection *before* any variance
 * drop removes a column from it. A column whose gaps are present-and-NaN
 * rather than absent has a non-finite variance and would be dropped by the fit,
 * so validating afterwards would let the constructor silently score molecules
 * that ``descriptor_excluded_indices`` excludes. The two must not disagree.
 *
 * The integrity stamp escalates to ``NaNPresent`` whenever a non-finite
 * distance is actually produced, whatever the policy -- including under
 * ``ignore``, where the declared stamp would otherwise be ``SubsetScored``.
 */
class DescriptorComparison : public PairwiseComparison {
public:
    using Options = DescriptorOptions;

    /**
     * @brief Construct a DescriptorComparison from a set of molecules.
     *
     * :param mols: Pointers to molecules (not owned). Must not contain nulls.
     * :param opts: Descriptor options.
     * :raises ComparisonError: Among the reasons: a source, column, group,
     *     metric, or missing policy is invalid; an override does not match the
     *     selection; a fitted metric was asked to fit fewer than two molecules;
     *     every selected column is dropped, for whichever causes the refusal
     *     names; or ``complete_case`` is requested and a selected
     *     value is absent or non-finite.
     */
    explicit DescriptorComparison(const std::vector<OEChem::OEMolBase*>& mols,
                                  const Options& opts = Options());

    double Compare(size_t i, size_t j) override;
    bool TryPDist(StorageBackend& storage, const PDistOptions& options) override;
    bool TryCDist(size_t n_a, double* output, const CDistOptions& options) override;
    std::unique_ptr<PairwiseComparison> Clone() const override;
    size_t Size() const override;
    std::string ComparisonName() const override;
    GateFacts Facts() const override;
    /// Certified by ComparisonRepeatabilityTest.Descriptor: a score does not
    /// depend on what the clone scored before, so the comparison-built
    /// clustering paths accept it.
    bool IsRepeatable() const override;
    /// Scoring and the bulk hooks compare precomputed numbers; none runs OpenEye code.
    bool RunsOpenEyeCode() const override;

    /// Surviving column names, in ascending schema order regardless of the
    /// order they were requested in. Values supplied through ``variances`` or
    /// ``inverse_covariance`` are matched to these by position.
    const std::vector<std::string>& Columns() const;
    /// Columns removed before scoring.
    const std::vector<std::string>& DroppedColumns() const;
    /// Parallel to DroppedColumns: "insufficient-data", "non-finite-variance",
    /// or "zero-variance". A column present in fewer than two rows has no
    /// measured variance at all and is "insufficient-data"; a source that
    /// emits a present NaN yields "non-finite-variance"; "zero-variance" is a
    /// variance that was measured and came out zero or negative. A further
    /// reason, "non-numeric", is reserved and cannot appear today: every
    /// descriptor source this layer can build emits only numeric columns.
    const std::vector<std::string>& DroppedReasons() const;
    /// Fitted or supplied variances; empty unless the metric is standardized_euclidean.
    const std::vector<double>& Variances() const;
    /// Fitted or supplied inverse covariance; empty unless the metric is mahalanobis.
    const std::vector<double>& InverseCovariance() const;

private:
    struct Impl;
    std::shared_ptr<const Impl> pimpl_;

    /// Private clone constructor -- shares immutable descriptor data.
    explicit DescriptorComparison(std::shared_ptr<const Impl> impl);
};

/**
 * @brief Indices of molecules that complete-case filtering would drop.
 *
 * A molecule is excluded when any selected descriptor value is absent or not
 * finite. The selection is resolved exactly as ``DescriptorComparison`` would
 * resolve it, before any variance drop, so filtering and scoring agree.
 *
 * The options are validated by ``validate_descriptor_options`` before anything
 * is computed, because the caller who filters here goes on to construct with
 * the same options. Only the source, column, and group fields change *which*
 * indices come back; the rest can only turn the call into a refusal.
 *
 * :param mols: Pointers to molecules (not owned). Must not contain nulls.
 * :param opts: Descriptor options.
 * :returns: Ascending indices into *mols*.
 * :raises ComparisonError: When a molecule pointer is null, or for any reason
 *     ``validate_descriptor_options`` refuses these options.
 */
std::vector<size_t> descriptor_excluded_indices(const std::vector<OEChem::OEMolBase*>& mols,
                                                const DescriptorOptions& opts);

/**
 * @brief Refuse option mistakes before any molecule is read.
 *
 * The boundary is *needs no molecules*, not *needs no schema*: the descriptor
 * schema is resolved from ``opts.sources`` alone, so the rules that match an
 * override against the selected columns belong here too.
 * ``DescriptorComparison``'s constructor calls this first, so the two can
 * never disagree about a rule they share.
 *
 * The constructor still refuses on its own account. Among those reasons: the
 * input is smaller than a fitted metric needs; a ``complete_case`` row check
 * fails; every selected column is dropped over these molecules. Each reads
 * the input, so nothing here can anticipate it. The constructor also
 * keeps the source, column and group name checks on any request with no
 * override, because this function builds no calculator on that path and so
 * resolves no schema.
 *
 * The semidefinite verdict on a ``mahalanobis`` override is OEFP's own,
 * obtained by scoring a two-row probe rather than by keeping a second copy of
 * the rule here. It costs an eigendecomposition of the supplied matrix, so it
 * runs last and is skipped whenever a cheaper rule has already refused.
 *
 * It is exposed because a caller may filter its input before constructing --
 * ``descriptor_excluded_indices`` is the intended route, and calls this itself
 * -- and a filter that empties the input would otherwise report the empty
 * input instead of the option the caller has to change.
 *
 * :param opts: Descriptor options. The source, column, and group fields are
 *     inspected only when an override is supplied; with no override there is
 *     no rule here that reads the schema, and the calculator is not built.
 * :raises ComparisonError: Among the reasons: the metric name or a metric
 *     parameter is invalid for descriptor space; the missing-value policy is
 *     unknown; both overrides are supplied at once; an override does not
 *     belong to the chosen metric; ``missing='ignore'`` is paired with a
 *     fitted metric; or, when an override is supplied, a source, column or
 *     group is unknown, ``columns`` is not in ascending schema order, the
 *     override's length does not match the selection, an override entry is
 *     not finite (variances must also be strictly positive), or a
 *     ``mahalanobis`` inverse covariance is not positive semidefinite.
 */
void validate_descriptor_options(const DescriptorOptions& opts);

}  // namespace OECluster

#endif  // OECLUSTER_COMPARISONS_DESCRIPTORCOMPARISON_H
