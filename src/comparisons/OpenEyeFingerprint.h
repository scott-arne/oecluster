/**
 * @file OpenEyeFingerprint.h
 * @brief OEGraphSim fingerprint generation for FingerprintComparison.
 *
 * Private to the comparison implementations: not installed, not exposed through SWIG.
 * The C++ tests include it by relative path to observe the bits that enter the batch.
 */

#ifndef OECLUSTER_COMPARISONS_OPENEYEFINGERPRINT_H
#define OECLUSTER_COMPARISONS_OPENEYEFINGERPRINT_H

#include <string>

#include <oefp/fingerprint.h>

#include "oecluster/comparisons/FingerprintComparison.h"

namespace OEChem { class OEMolBase; }

namespace OECluster::detail {

/**
 * @brief Return the canonical OpenEye type for a spelling, or an empty string.
 *
 * Case-insensitive. ``lingo`` is not a type here: its width varies by
 * molecule, so it cannot enter a fixed-width batch.
 *
 * :param fp_type: The family as the caller spelled it.
 * :returns: ``circular``, ``tree``, ``path``, ``maccs``, or an empty string.
 */
std::string openeye_family(const std::string& fp_type);

/**
 * @brief Report whether a canonical family reads the ``oe_*``, ``atom_type`` and ``bond_type`` fields.
 *
 * :param family: A canonical family name.
 * :returns: True for ``circular``, ``tree`` and ``path``.
 */
bool is_parameterized_openeye_family(const std::string& family);

/**
 * @brief Generate one OpenEye fingerprint and convert it to OEFP.
 *
 * After generating, reads back the parameters the fingerprint was built with
 * and refuses any that differ from the request: OEGraphSim replaces an
 * out-of-range width or range with a value of its own and only prints a
 * warning, which would leave the fingerprints and the oepdist sidecar
 * disagreeing. Comparing after the fact catches every such case without
 * copying OpenEye's per-type limits into oecluster.
 *
 * :param mol: The molecule.
 * :param family: A canonical OpenEye type from openeye_family().
 * :param resolved: Options already passed through
 *     resolve_openeye_fingerprint_options(); ``maccs`` reads none of them.
 * :returns: ``OEFP::FromOEFingerPrint`` of the generated fingerprint.
 * :raises ComparisonError: If OEGraphSim returns false, which it does for an
 *     empty molecule, or built the fingerprint with a width, range or mask
 *     other than the one requested.
 */
OEFP::OEFP make_openeye_fingerprint(const OEChem::OEMolBase& mol,
                                    const std::string& family,
                                    const FingerprintOptions& resolved);

}  // namespace OECluster::detail

#endif  // OECLUSTER_COMPARISONS_OPENEYEFINGERPRINT_H
