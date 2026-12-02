/**
 * @file FingerprintComparison.h
 * @brief Pairwise comparison based on molecular fingerprint similarity.
 */

#ifndef OECLUSTER_COMPARISONS_FINGERPRINTCOMPARISON_H
#define OECLUSTER_COMPARISONS_FINGERPRINTCOMPARISON_H

#include <memory>
#include <string>
#include <vector>
#include "oecluster/PairwiseComparison.h"
#include "oecluster/GateFacts.h"

namespace OEChem { class OEMolBase; }

namespace OECluster {

/**
 * @brief Configuration for fingerprint-based comparison.
 *
 * Fields are grouped by the axis they control. Per-family fields are read only
 * when the matching ``fp_type`` is selected, and per-metric fields only when the
 * matching ``metric`` is selected; an unused field is ignored rather than
 * rejected, so a default-constructed struct is a working Morgan configuration.
 * The Python layer is stricter, because it can see which arguments the caller
 * actually named.
 *
 * The OpenEye types ``circular``, ``tree`` and ``path`` read their width and
 * range from the ``oe_*`` fields rather than from ``numbits``,
 * ``min_distance`` and ``max_distance``: C++ cannot tell a set ``numbits``
 * from its 2048 default, and OpenEye's own defaults differ by type. ``maccs``
 * reads none of them. An ``oe_*`` field left unset takes OpenEye's default
 * for the type.
 */
struct FingerprintOptions {
    /// morgan, atom_pair, topological_atom_pair, topological_torsions (OEFP);
    /// circular, tree, path, maccs (OpenEye OEGraphSim).
    std::string fp_type = "morgan";
    /// binary, count, sparse, sparse_count. The OpenEye types accept binary only.
    std::string storage = "binary";
    /// Folding width. The sparse storages do not fold, so this value does not
    /// shape their output -- but OEFP still validates it for the Morgan family,
    /// which rejects zero even there. Leave it nonzero.
    unsigned int numbits = 2048;
    std::string metric = "tanimoto";  ///< User-facing metric name.
    bool similarity = false;          ///< Return raw similarity instead of distance.

    unsigned int radius = 2;              ///< Morgan only.
    unsigned int min_distance = 1;        ///< Atom-pair family only (OEFP default).
    unsigned int max_distance = 30;       ///< Atom-pair family only (OEFP default).
    unsigned int torsion_atom_count = 4;  ///< Topological torsions only.
    bool use_chirality = false;           ///< morgan, atom_pair and topological_torsions.

    /// Width for circular, tree and path. -1 takes OpenEye's default for the type.
    int oe_numbits = -1;
    /// Circular minimum radius, or tree/path minimum bond count. -1: OpenEye's default.
    int oe_min_distance = -1;
    /// Circular maximum radius, or tree/path maximum bond count. -1: OpenEye's default.
    int oe_max_distance = -1;
    /// OEFPAtomType expression for circular, tree and path, such as
    /// "AtmNum|Arom|Chiral" or "DefaultCircularAtom". Empty: OpenEye's default.
    std::string atom_type;
    /// OEFPBondType expression for circular, tree and path, such as
    /// "Order|Chiral". Empty: OpenEye's default.
    std::string bond_type;

    double p = 2.0;              ///< Minkowski exponent; minkowski only.
    double tversky_alpha = 0.5;  ///< tversky only.
    double tversky_beta = 0.5;   ///< tversky only.
};

/**
 * @brief Fill and validate the OpenEye fields for circular, tree and path.
 *
 * For those three types, returns a copy with ``oe_numbits``,
 * ``oe_min_distance`` and ``oe_max_distance`` taken from OpenEye's defaults
 * where they are -1, and ``atom_type`` and ``bond_type`` replaced by OpenEye's
 * canonical expression for the resolved mask. The defaults come from the
 * installed toolkit, so they track it. For any other ``fp_type``, ``maccs``
 * included, returns *opts* unchanged and validates nothing, because those
 * types do not read these fields. FingerprintComparison and oepdist both call
 * it, so the fingerprints and the oepdist sidecar record the same values.
 *
 * :param opts: Options as the caller set them.
 * :returns: The options with the OpenEye fields resolved.
 * :raises ComparisonError: For an ``oe_numbits`` of 0, an ``oe_*`` value
 *     below -1, a resolved minimum above the resolved maximum, or an
 *     ``atom_type`` or ``bond_type`` OpenEye cannot parse.
 */
FingerprintOptions resolve_openeye_fingerprint_options(const FingerprintOptions& opts);

/**
 * @brief Fingerprint-based pairwise comparison scored with OEFP.
 *
 * Computes all molecular fingerprints upfront during construction -- with
 * OEFP's generators, or with OEGraphSim for the OpenEye types -- then
 * delegates scalar and batch comparisons to OEFP. The fingerprint data is
 * immutable and shared across clones via ``std::shared_ptr``.
 */
class FingerprintComparison : public PairwiseComparison {
public:
    using Options = FingerprintOptions;

    /**
     * @brief Construct a FingerprintComparison from a set of molecules.
     *
     * Generates fingerprints for every molecule in *mols* using the
     * fingerprint type and parameters specified by *opts*.
     *
     * :param mols: Pointers to molecules (not owned).
     * :param opts: Fingerprint options.
     * :raises ComparisonError: If fingerprint generation fails for any molecule.
     */
    explicit FingerprintComparison(const std::vector<OEChem::OEMolBase*>& mols,
                               const Options& opts = Options());

    double Compare(size_t i, size_t j) override;
    bool TryPDist(StorageBackend& storage, const PDistOptions& options) override;
    bool TryCDist(size_t n_a, double* output, const CDistOptions& options) override;
    std::unique_ptr<PairwiseComparison> Clone() const override;
    size_t Size() const override;
    std::string ComparisonName() const override;
    GateFacts Facts() const override;
    /// Certified by ComparisonRepeatabilityTest.Fingerprint: a score does not
    /// depend on what the clone scored before, so the comparison-built
    /// clustering paths accept it.
    bool IsRepeatable() const override;
    /// Scoring and the bulk hooks compare precomputed bits; none runs OpenEye code.
    bool RunsOpenEyeCode() const override;

private:
    struct Impl;
    std::shared_ptr<const Impl> pimpl_;

    /// Private clone constructor -- shares immutable fingerprint data.
    explicit FingerprintComparison(std::shared_ptr<const Impl> impl);
};

}  // namespace OECluster

#endif  // OECLUSTER_COMPARISONS_FINGERPRINTCOMPARISON_H
