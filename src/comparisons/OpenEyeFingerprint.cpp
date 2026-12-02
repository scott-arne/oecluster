/**
 * @file OpenEyeFingerprint.cpp
 * @brief OEGraphSim fingerprint generation and option resolution.
 */

#include "OpenEyeFingerprint.h"

#include <algorithm>
#include <cctype>
#include <oechem.h>
#include <oefp/openeye.h>
#include <oegraphsim.h>

#include "oecluster/Error.h"

namespace OECluster {

namespace {

std::string lowercase(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return std::tolower(c); });
    return s;
}

unsigned int openeye_type_code(const std::string& family) {
    if (family == "circular") {
        return OEGraphSim::OEFPType::Circular;
    }
    if (family == "tree") {
        return OEGraphSim::OEFPType::Tree;
    }
    if (family == "path") {
        return OEGraphSim::OEFPType::Path;
    }
    return OEGraphSim::OEFPType::MACCS166;
}

void require_positive_or_default(const std::string& family, const char* option,
                                 const char* field, int value) {
    if (value == 0 || value < -1) {
        throw ComparisonError("OpenEye '" + family + "' fingerprint " + option + " (" + field +
                              ") must be positive, or -1 for OpenEye's default; got " +
                              std::to_string(value));
    }
}

void require_non_negative_or_default(const std::string& family, const char* option,
                                     const char* field, int value) {
    if (value < -1) {
        throw ComparisonError("OpenEye '" + family + "' fingerprint " + option + " (" + field +
                              ") must be non-negative, or -1 for OpenEye's default; got " +
                              std::to_string(value));
    }
}

unsigned int parse_atom_type(const std::string& expression) {
    const unsigned int mask = OEGraphSim::OEGetFPAtomType(expression);
    if (mask == 0u) {
        throw ComparisonError("atom_type '" + expression +
                              "' is not an OpenEye atom type expression. Join OpenEye's atom "
                              "type names with '|', for example 'AtmNum|Arom|Chiral', or use a "
                              "preset such as 'DefaultCircularAtom'");
    }
    return mask;
}

unsigned int parse_bond_type(const std::string& expression) {
    const unsigned int mask = OEGraphSim::OEGetFPBondType(expression);
    if (mask == 0u) {
        throw ComparisonError("bond_type '" + expression +
                              "' is not an OpenEye bond type expression. Join OpenEye's bond "
                              "type names with '|', for example 'Order|Chiral', or use a preset "
                              "such as 'DefaultPathBond'");
    }
    return mask;
}

void require_honoured(const std::string& family, const char* option,
                      const std::string& requested, const std::string& used) {
    if (requested != used) {
        throw ComparisonError("OEGraphSim built the '" + family + "' fingerprint with " + option +
                              "=" + used + " instead of the requested " + requested +
                              ". OEGraphSim replaces a value outside the range it supports for "
                              "this type; choose one it accepts");
    }
}

}  // namespace

namespace detail {

std::string openeye_family(const std::string& fp_type) {
    const std::string lower = lowercase(fp_type);
    if (lower == "circular" || lower == "tree" || lower == "path" || lower == "maccs") {
        return lower;
    }
    return "";
}

bool is_parameterized_openeye_family(const std::string& family) {
    return family == "circular" || family == "tree" || family == "path";
}

OEFP::OEFP make_openeye_fingerprint(const OEChem::OEMolBase& mol,
                                    const std::string& family,
                                    const FingerprintOptions& resolved) {
    OEGraphSim::OEFingerPrint fp;
    if (family == "maccs") {
        if (!OEGraphSim::OEMakeMACCS166FP(fp, mol)) {
            throw ComparisonError(
                "OEGraphSim returned no 'maccs' fingerprint, which it does for an empty molecule");
        }
        return OEFP::FromOEFingerPrint(fp);
    }

    // The resolver guarantees non-negative values and parseable expressions.
    const auto numbits = static_cast<unsigned int>(resolved.oe_numbits);
    const auto min_distance = static_cast<unsigned int>(resolved.oe_min_distance);
    const auto max_distance = static_cast<unsigned int>(resolved.oe_max_distance);
    const unsigned int atom_mask = OEGraphSim::OEGetFPAtomType(resolved.atom_type);
    const unsigned int bond_mask = OEGraphSim::OEGetFPBondType(resolved.bond_type);

    bool made = false;
    if (family == "circular") {
        made = OEGraphSim::OEMakeCircularFP(fp, mol, numbits, min_distance, max_distance,
                                            atom_mask, bond_mask);
    } else if (family == "tree") {
        made = OEGraphSim::OEMakeTreeFP(fp, mol, numbits, min_distance, max_distance,
                                        atom_mask, bond_mask);
    } else {
        made = OEGraphSim::OEMakePathFP(fp, mol, numbits, min_distance, max_distance,
                                        atom_mask, bond_mask);
    }
    if (!made) {
        throw ComparisonError("OEGraphSim returned no '" + family +
                              "' fingerprint, which it does for an empty molecule");
    }

    const OEGraphSim::OEFPTypeParams used(fp.GetFPTypeBase());
    require_honoured(family, "numbits", std::to_string(resolved.oe_numbits),
                     std::to_string(used.GetNumBits()));
    require_honoured(family, "min_distance", std::to_string(resolved.oe_min_distance),
                     std::to_string(used.GetMinDistance()));
    require_honoured(family, "max_distance", std::to_string(resolved.oe_max_distance),
                     std::to_string(used.GetMaxDistance()));
    require_honoured(family, "atom_type", resolved.atom_type,
                     OEGraphSim::OEGetFPAtomType(used.GetAtomTypes()));
    require_honoured(family, "bond_type", resolved.bond_type,
                     OEGraphSim::OEGetFPBondType(used.GetBondTypes()));

    return OEFP::FromOEFingerPrint(fp);
}

}  // namespace detail

FingerprintOptions resolve_openeye_fingerprint_options(const FingerprintOptions& opts) {
    const std::string family = detail::openeye_family(opts.fp_type);
    if (!detail::is_parameterized_openeye_family(family)) {
        return opts;
    }

    require_positive_or_default(family, "numbits", "oe_numbits", opts.oe_numbits);
    require_non_negative_or_default(family, "min_distance", "oe_min_distance",
                                    opts.oe_min_distance);
    require_non_negative_or_default(family, "max_distance", "oe_max_distance",
                                    opts.oe_max_distance);

    const OEGraphSim::OEFPTypeParams defaults(OEGraphSim::OEGetFPType(openeye_type_code(family)));
    FingerprintOptions resolved = opts;
    if (resolved.oe_numbits == -1) {
        resolved.oe_numbits = static_cast<int>(defaults.GetNumBits());
    }
    if (resolved.oe_min_distance == -1) {
        resolved.oe_min_distance = static_cast<int>(defaults.GetMinDistance());
    }
    if (resolved.oe_max_distance == -1) {
        resolved.oe_max_distance = static_cast<int>(defaults.GetMaxDistance());
    }
    // Checked on resolved values: OEGraphSim would otherwise quietly raise
    // the minimum to the maximum.
    if (resolved.oe_min_distance > resolved.oe_max_distance) {
        throw ComparisonError("OpenEye '" + family + "' fingerprint min_distance (" +
                              std::to_string(resolved.oe_min_distance) +
                              ") is greater than max_distance (" +
                              std::to_string(resolved.oe_max_distance) + ")");
    }

    const unsigned int atom_mask =
        opts.atom_type.empty() ? defaults.GetAtomTypes() : parse_atom_type(opts.atom_type);
    const unsigned int bond_mask =
        opts.bond_type.empty() ? defaults.GetBondTypes() : parse_bond_type(opts.bond_type);
    resolved.atom_type = OEGraphSim::OEGetFPAtomType(atom_mask);
    resolved.bond_type = OEGraphSim::OEGetFPBondType(bond_mask);
    return resolved;
}

}  // namespace OECluster
