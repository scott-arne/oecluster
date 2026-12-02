#include <CLI/CLI.hpp>
#include "oecluster/oecluster.h"
#include "MolReader.h"
#include "OutputWriter.h"

#include <algorithm>
#include <cctype>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <oesitehopper.h>

#include <atomic>
#include <csignal>
#include <cstdlib>
#include <mutex>
#include <thread>

#include <indicators/cursor_control.hpp>
#include <indicators/progress_bar.hpp>
#include <indicators/progress_spinner.hpp>

// ---------------------------------------------------------------------------
// Signal handler to restore terminal cursor on SIGINT/SIGTERM
// ---------------------------------------------------------------------------
static void signal_handler(int sig) {
    indicators::show_console_cursor(true);
    // Re-raise with default handler so the shell sees the correct exit status.
    std::signal(sig, SIG_DFL);
    std::raise(sig);
}

// ---------------------------------------------------------------------------
// Progress helpers
// ---------------------------------------------------------------------------

// Uniform prefix width so all bars/spinners align.
static constexpr size_t kPrefixWidth = 21;

static std::string PadPrefix(const std::string& label) {
    if (label.size() >= kPrefixWidth) return label;
    return label + std::string(kPrefixWidth - label.size(), ' ');
}

/// RAII spinner with background animation thread.
/// The callback updates atomic counters; a background thread renders
/// the spinner at a steady ~100ms cadence regardless of read rate.
class ReadSpinner {
public:
    explicit ReadSpinner(const std::string& label, bool enabled)
        : enabled_(enabled), label_(PadPrefix(label)) {
        if (!enabled_) return;
        indicators::show_console_cursor(false);
        spinner_ = std::make_unique<indicators::ProgressSpinner>(
            indicators::option::PrefixText{label_},
            indicators::option::PostfixText{"0 read"},
            indicators::option::ShowPercentage{false},
            indicators::option::ShowElapsedTime{true},
            indicators::option::SpinnerStates{std::vector<std::string>{
                "⠋", "⠙", "⠹", "⠸", "⠼", "⠴", "⠦", "⠧", "⠇", "⠏"}},
            indicators::option::MaxProgress{1000000},
            indicators::option::Stream{std::cerr});
        // Launch background animation thread.
        thread_ = std::thread([this] { animate(); });
    }

    /// Returns a ReadProgress callback that updates atomic counters.
    OEPDist::ReadProgress callback() {
        if (!enabled_) return nullptr;
        return [this](size_t count, double fraction) {
            count_.store(count, std::memory_order_relaxed);
            fraction_.store(fraction, std::memory_order_relaxed);
        };
    }

    void stop(const std::string& summary) {
        if (!enabled_ || stopped_) return;
        stopped_ = true;
        running_.store(false, std::memory_order_release);
        if (thread_.joinable()) thread_.join();
        spinner_->set_option(indicators::option::ShowSpinner{false});
        spinner_->set_option(indicators::option::ShowElapsedTime{false});
        spinner_->set_option(indicators::option::PostfixText{summary});
        spinner_->mark_as_completed();
        std::cerr << std::endl;
    }

    ~ReadSpinner() {
        if (enabled_ && !stopped_) {
            running_.store(false, std::memory_order_release);
            if (thread_.joinable()) thread_.join();
            indicators::show_console_cursor(true);
        }
    }

    ReadSpinner(const ReadSpinner&) = delete;
    ReadSpinner& operator=(const ReadSpinner&) = delete;

private:
    bool enabled_;
    bool stopped_ = false;
    std::string label_;
    std::unique_ptr<indicators::ProgressSpinner> spinner_;
    std::thread thread_;
    std::atomic<bool> running_{true};
    std::atomic<size_t> count_{0};
    std::atomic<double> fraction_{-1.0};

    void animate() {
        while (running_.load(std::memory_order_acquire)) {
            size_t n = count_.load(std::memory_order_relaxed);
            double frac = fraction_.load(std::memory_order_relaxed);
            std::string text = std::to_string(n) + " read";
            if (frac >= 0.0 && frac <= 1.0) {
                int pct = static_cast<int>(frac * 100.0);
                if (pct > 100) pct = 100;
                text += " (" + std::to_string(pct) + "%)";
            }
            spinner_->set_option(indicators::option::PostfixText{text});
            spinner_->tick();
            std::this_thread::sleep_for(std::chrono::milliseconds(100));
        }
    }
};

static indicators::ProgressBar MakeProgressBar(const std::string& label,
                                                size_t max_progress) {
    using namespace indicators;
    return ProgressBar{
        option::BarWidth{40},
        option::PrefixText{PadPrefix(label)},
        option::ShowPercentage{true},
        option::ShowElapsedTime{true},
        option::ShowRemainingTime{true},
        option::MaxProgress{max_progress},
        option::Stream{std::cerr},
    };
}

// ---------------------------------------------------------------------------
// Parsers
// ---------------------------------------------------------------------------

static OECluster::ROCSScoreType ParseScoreType(const std::string& s) {
    if (s == "combo_norm") return OECluster::ROCSScoreType::ComboNorm;
    if (s == "combo")      return OECluster::ROCSScoreType::Combo;
    if (s == "shape")      return OECluster::ROCSScoreType::Shape;
    if (s == "color")      return OECluster::ROCSScoreType::Color;
    throw std::runtime_error("Unknown score type: " + s);
}

static unsigned int ParseColorFF(const std::string& s) {
    if (s == "implicit-mills-dean") return 1;
    if (s == "explicit-mills-dean") return 2;
    if (s == "implicit-no-rings")   return 3;
    if (s == "explicit-no-rings")   return 4;
    throw std::runtime_error("Unknown color force field: " + s);
}

static OECluster::SuperposeMethod ParseSuperposeMethod(const std::string& s) {
    if (s == "global_carbon_alpha") return OECluster::SuperposeMethod::GlobalCarbonAlpha;
    if (s == "global")              return OECluster::SuperposeMethod::Global;
    if (s == "ddm")                 return OECluster::SuperposeMethod::DDM;
    if (s == "weighted")            return OECluster::SuperposeMethod::Weighted;
    if (s == "sse")                 return OECluster::SuperposeMethod::SSE;
    if (s == "sitehopper")          return OECluster::SuperposeMethod::SiteHopper;
    throw std::runtime_error("Unknown superpose method: " + s);
}

static OECluster::SuperposeScoreType ParseSuperposeScoreType(const std::string& s) {
    if (s == "auto")        return OECluster::SuperposeScoreType::Auto;
    if (s == "rmsd")        return OECluster::SuperposeScoreType::RMSD;
    if (s == "tanimoto")    return OECluster::SuperposeScoreType::Tanimoto;
    if (s == "patch_score") return OECluster::SuperposeScoreType::PatchScore;
    throw std::runtime_error("Unknown superpose score type: " + s);
}

// ---------------------------------------------------------------------------
// Patch surface generation
// ---------------------------------------------------------------------------

static void AddPatchSurfaces(OEPDist::DesignUnitSet& ds,
                              bool show_progress, bool verbose,
                              size_t num_threads) {
    size_t n = ds.dus.size();
    if (n == 0) return;
    size_t nthreads = num_threads > 0
        ? num_threads
        : std::max(1u, std::thread::hardware_concurrency());
    if (nthreads > n) nthreads = n;

    auto bar = MakeProgressBar("Generating patches", n);
    if (show_progress) bar.set_progress(0);
    std::atomic<size_t> done{0};
    std::mutex warn_mutex;

    auto worker = [&](size_t begin, size_t end) {
        for (size_t i = begin; i < end; ++i) {
            if (!OESiteHopper::OEHasPatchSurface(*ds.dus[i])) {
                if (!OESiteHopper::OEAddPatchSurface(*ds.dus[i])) {
                    std::lock_guard<std::mutex> lock(warn_mutex);
                    if (show_progress) std::cerr << "\n";
                    std::cerr << "Warning: Failed to generate patch surface for "
                              << ds.labels[i] << std::endl;
                } else if (verbose) {
                    std::lock_guard<std::mutex> lock(warn_mutex);
                    if (show_progress) std::cerr << "\n";
                    std::cerr << "Generated patch surface for "
                              << ds.labels[i] << std::endl;
                }
            }
            size_t d = done.fetch_add(1, std::memory_order_relaxed) + 1;
            if (show_progress) bar.set_progress(d);
        }
    };

    if (nthreads == 1) {
        worker(0, n);
    } else {
        std::vector<std::thread> threads;
        threads.reserve(nthreads);
        size_t chunk = n / nthreads;
        size_t remainder = n % nthreads;
        size_t start = 0;
        for (size_t t = 0; t < nthreads; ++t) {
            size_t end = start + chunk + (t < remainder ? 1 : 0);
            threads.emplace_back(worker, start, end);
            start = end;
        }
        for (auto& th : threads) th.join();
    }

    if (show_progress)
        std::cerr << std::endl;
}

// ---------------------------------------------------------------------------
// JSON helpers
// ---------------------------------------------------------------------------

static std::string JsonStr(const std::string& key, const std::string& val) {
    return "\"" + key + "\":\"" + val + "\"";
}

template<typename T>
static std::string JsonNum(const std::string& key, T val) {
    return "\"" + key + "\":" + std::to_string(val);
}

static std::string JsonBool(const std::string& key, bool val) {
    return "\"" + key + "\":" + (val ? "true" : "false");
}

// ---------------------------------------------------------------------------
// Distance computation
// ---------------------------------------------------------------------------

template<typename ComparisonT>
static int run_pdist(ComparisonT& comparison, const std::string& output_path,
                     const OEPDist::OutputMetadata& meta,
                     size_t num_threads, size_t chunk_size,
                     double cutoff, bool progress) {
    size_t n = comparison.Size();
    if (n == 0) {
        std::cerr << "Error: No items loaded" << std::endl;
        return 1;
    }
    size_t n_pairs = n * (n - 1) / 2;
    OECluster::DenseStorage storage(n);
    OECluster::PDistOptions opts;
    opts.num_threads = num_threads;
    opts.chunk_size = chunk_size;
    opts.cutoff = cutoff;
    auto bar = MakeProgressBar("Computing distances", n_pairs);
    if (progress) {
        bar.set_progress(0);
        opts.progress = [&bar](size_t done, size_t /*total*/) {
            bar.set_progress(done);
        };
    }
    OECluster::pdist(comparison, storage, opts);
    if (progress) {
        if (!bar.is_completed())
            bar.mark_as_completed();
        std::cerr << std::endl;
    }

    std::vector<double> data(n_pairs);
    size_t k = 0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = i + 1; j < n; ++j)
            data[k++] = storage.Get(i, j);

    OEPDist::WritePDist(output_path, data.data(), n, meta);
    return 0;
}

template<typename ComparisonT>
static int run_cdist(ComparisonT& comparison, size_t n_a,
                     const std::string& output_path,
                     const OEPDist::OutputMetadata& meta,
                     size_t num_threads, size_t chunk_size,
                     double cutoff, bool progress) {
    size_t n_b = comparison.Size() - n_a;
    if (n_a == 0 || n_b == 0) {
        std::cerr << "Error: Empty input set" << std::endl;
        return 1;
    }
    size_t total_pairs = n_a * n_b;
    std::vector<double> data(total_pairs);
    OECluster::CDistOptions opts;
    opts.num_threads = num_threads;
    opts.chunk_size = chunk_size;
    opts.cutoff = cutoff;
    auto bar = MakeProgressBar("Computing distances", total_pairs);
    if (progress) {
        bar.set_progress(0);
        opts.progress = [&bar](size_t done, size_t /*total*/) {
            bar.set_progress(done);
        };
    }
    OECluster::cdist(comparison, n_a, data.data(), opts);
    if (progress) {
        if (!bar.is_completed())
            bar.mark_as_completed();
        std::cerr << std::endl;
    }

    OEPDist::WriteCDist(output_path, data.data(), n_a, n_b, meta);
    return 0;
}

// ---------------------------------------------------------------------------
// Common CLI options
// ---------------------------------------------------------------------------

struct CommonOpts {
    std::string input1, input2, output;
    size_t num_threads = 0, chunk_size = 256;
    double cutoff = 0.0;
    bool no_progress = false, verbose = false;

    bool progress() const { return !no_progress; }
};

static void AddCommonOpts(CLI::App* cmd, CommonOpts& c) {
    cmd->add_option("input", c.input1, "Input file")->required();
    cmd->add_option("input2", c.input2, "Second input file (NxM mode)");
    cmd->add_option("-o,--output", c.output, "Output file")->required();
    cmd->add_option("-t,--threads", c.num_threads, "Threads (0=auto)");
    cmd->add_option("-c,--cutoff", c.cutoff, "Distance cutoff");
    cmd->add_option("--chunk-size", c.chunk_size, "Pairs per work unit");
    cmd->add_flag("--no-progress", c.no_progress, "Disable progress output");
    cmd->add_flag("-v,--verbose", c.verbose, "Verbose logging");
}

// ---------------------------------------------------------------------------
// Structure readers with progress
// ---------------------------------------------------------------------------

static OEPDist::MolSet ReadMolsProgress(const std::string& path,
                                          const CommonOpts& co) {
    ReadSpinner spin("Reading structures", co.progress());
    auto ms = OEPDist::ReadMolecules(path, co.verbose, spin.callback());
    spin.stop(std::to_string(ms.owned_mols.size()) + " molecules");
    return ms;
}

static OEPDist::MultiConfMolSet ReadMultiConfProgress(const std::string& path,
                                                        const CommonOpts& co) {
    ReadSpinner spin("Reading structures", co.progress());
    auto ms = OEPDist::ReadMultiConfMolecules(path, co.verbose, spin.callback());
    spin.stop(std::to_string(ms.mols.size()) + " molecules");
    return ms;
}

static OEPDist::DesignUnitSet ReadDUsProgress(const std::string& path,
                                                const CommonOpts& co) {
    ReadSpinner spin("Reading structures", co.progress());
    auto ds = OEPDist::ReadDesignUnits(path, co.verbose, spin.callback());
    spin.stop(std::to_string(ds.dus.size()) + " design units");
    return ds;
}

// ---------------------------------------------------------------------------
// fp explicitness rules
// ---------------------------------------------------------------------------

static std::string lowercased(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}

/// Fold user-facing family spellings onto the three OEFP generators and the
/// four OEGraphSim types.
///
/// A third copy of the table in ``normalize_family``
/// (``src/comparisons/FingerprintComparison.cpp``) and ``_FAMILY_ALIASES``
/// (``python/oecluster/_comparisons.py``). Returning an empty string for an
/// unrecognized spelling is what makes the duplication safe: the rules below
/// stand aside on a family this function cannot name, so a spelling the library
/// learns before this table does loses its advisory checks and nothing else,
/// and the constructor's "Unknown OEFP fingerprint type" still speaks.
static std::string canonical_fingerprint_family(const std::string& fp_type) {
    const std::string lower = lowercased(fp_type);
    if (lower == "morgan") {
        return "morgan";
    }
    if (lower == "atom_pair" || lower == "atompair" || lower == "topological_atom_pair") {
        return "atom_pair";
    }
    if (lower == "topological_torsions" || lower == "topological_torsion") {
        return "topological_torsions";
    }
    if (lower == "circular" || lower == "tree" || lower == "path" || lower == "maccs") {
        return lower;
    }
    return "";
}

/// The OpenEye types that read a width, a range and atom and bond masks.
static bool is_parameterized_openeye_family(const std::string& family) {
    return family == "circular" || family == "tree" || family == "path";
}

static bool is_openeye_family(const std::string& family) {
    return family == "maccs" || is_parameterized_openeye_family(family);
}

/// Width of every OEGraphSim MACCS fingerprint, recorded in the sidecar.
static constexpr unsigned int MACCS166_NUM_BITS = 166;

/// Convert an unsigned option value for an ``oe_*`` field.
///
/// Those fields are signed because -1 there means OpenEye's default, so a
/// value that does not fit an int would otherwise wrap to a negative number,
/// and 4294967295 would wrap to exactly that -1.
///
/// :raises std::runtime_error: If the value does not fit an int.
static int openeye_option_value(const char* option, unsigned int value) {
    if (value > static_cast<unsigned int>(std::numeric_limits<int>::max())) {
        throw std::runtime_error(std::string(option) + " " + std::to_string(value) +
                                 " is too large for an OpenEye fingerprint");
    }
    return static_cast<int>(value);
}

/// Join family names as "a", "a and b" or "a, b and c".
static std::string join_families(const std::vector<std::string>& families) {
    std::string joined;
    for (size_t i = 0; i < families.size(); ++i) {
        if (i > 0) {
            joined += (i + 1 == families.size()) ? " and " : ", ";
        }
        joined += families[i];
    }
    return joined;
}

/// Report whether the caller wrote this option on the command line.
///
/// CLI11 counts occurrences per option, which is what distinguishes an
/// explicit request from a default. Comparing the parsed value against the
/// default would also refuse a caller who spelled the default out, and an
/// over-refusal is no better than the silent no-op it replaces.
static bool option_was_given(const CLI::App* cmd, const char* name) {
    const CLI::Option* opt = cmd->get_option_no_throw(name);
    return opt != nullptr && opt->count() > 0;
}

/// Report whether an explicitly named ``--numbits`` has no meaning here.
///
/// One predicate serves both call sites -- the pre-construction reset in the
/// ``fp`` callback and the post-construction rejection below -- and they must
/// agree exactly. If the reset could fire where the rejection does not, a
/// caller's ``--numbits`` would be silently discarded on a run that succeeds,
/// which is the one outcome these rules exist to prevent. Mirrors
/// ``numbits_is_inapplicable`` (``python/oecluster/_comparisons.py``).
static bool numbits_is_inapplicable(const CLI::App* cmd, const std::string& storage) {
    const std::string store = lowercased(storage);
    return option_was_given(cmd, "--numbits") && (store == "sparse" || store == "sparse_count");
}

/// Refuse an explicitly named ``fp`` option the rest of the configuration ignores.
///
/// ``FingerprintOptions`` carries every per-family field at once and a
/// default-constructed struct must stay a working Morgan configuration, so the
/// library cannot tell a deliberate value from a default and ignores the fields
/// the selected family does not read. Before this check, ``--max-distance 4
/// --fp-type morgan`` produced a matrix and a sidecar byte-identical to a run
/// without the flag. The Python surface has applied the same rules in
/// ``reject_inapplicable_fingerprint_kwargs``
/// (``python/oecluster/_comparisons.py``) since they were introduced.
///
/// Every rule here is advisory: it reports an option the library accepts and
/// silently ignores. Standing aside on a family or storage this file cannot
/// name is not what keeps an advisory message from pre-empting an authoritative
/// one -- each rule reads one selector and fires straight past the ones it does
/// not consult, and neither rule consults ``--metric`` at all. Ordering is what
/// settles it: call this only once ``OECluster::FingerprintComparison`` has
/// accepted the configuration, so every invalid spelling has already had its
/// own error.
///
/// :raises std::runtime_error: If a named option does not apply here.
static void reject_inapplicable_fp_options(const CLI::App* cmd, const std::string& fp_type,
                                           const std::string& storage) {
    if (numbits_is_inapplicable(cmd, storage)) {
        throw std::runtime_error(
            "--numbits does not apply to --storage " + storage +
            ": a sparse fingerprint keeps its family's own domain rather than folding to a "
            "chosen width. Drop --numbits, or use --storage binary. --storage count folds to "
            "a width too, but only together with a numeric metric such as --metric manhattan: "
            "the default tanimoto is a bit-set metric and counted storage refuses it.");
    }

    const std::string family = canonical_fingerprint_family(fp_type);
    if (family.empty()) {
        return;
    }

    // MACCS is a fixed set of 166 structural keys: no width, range or mask.
    if (family == "maccs") {
        for (const char* option :
             {"--numbits", "--min-distance", "--max-distance", "--atom-type", "--bond-type"}) {
            if (option_was_given(cmd, option)) {
                throw std::runtime_error(std::string(option) + " does not apply to --fp-type " +
                                         fp_type +
                                         ": maccs is a fixed 166-key fingerprint and takes no "
                                         "parameters. Drop " + option +
                                         ", or select another --fp-type.");
            }
        }
    }

    if (is_openeye_family(family) && option_was_given(cmd, "--use-chirality")) {
        throw std::runtime_error(
            "--use-chirality does not apply to --fp-type " + fp_type +
            ": OpenEye fingerprints take chirality from Chiral in --atom-type and --bond-type, "
            "and OpenEye's default atom types include it. Drop --use-chirality, or select "
            "--fp-type morgan, atom_pair or topological_torsions.");
    }

    struct FamilyRule {
        const char* option;               ///< Flag that only some families read.
        std::vector<std::string> owners;  ///< Canonical families that read it.
    };
    static const FamilyRule FAMILY_RULES[] = {
        {"--radius", {"morgan"}},
        {"--min-distance", {"atom_pair", "circular", "tree", "path"}},
        {"--max-distance", {"atom_pair", "circular", "tree", "path"}},
        {"--torsion-atom-count", {"topological_torsions"}},
        {"--atom-type", {"circular", "tree", "path"}},
        {"--bond-type", {"circular", "tree", "path"}},
    };

    // What the selected family offers in place of the refused option. maccs
    // offers nothing, so its way out is to drop the option.
    std::string replacement;
    if (family == "morgan") {
        replacement = "--radius";
    } else if (family == "atom_pair" || is_parameterized_openeye_family(family)) {
        replacement = "--min-distance/--max-distance";
    } else if (family == "topological_torsions") {
        replacement = "--torsion-atom-count";
    }

    for (const FamilyRule& rule : FAMILY_RULES) {
        if (!option_was_given(cmd, rule.option) ||
            std::find(rule.owners.begin(), rule.owners.end(), family) != rule.owners.end()) {
            continue;
        }
        const std::string way_out = replacement.empty()
                                        ? "Drop " + std::string(rule.option)
                                        : "Use " + replacement + " instead";
        const std::string select = rule.owners.size() == 1
                                       ? "select --fp-type " + rule.owners.front()
                                       : "select one of those families with --fp-type";
        throw std::runtime_error(std::string(rule.option) + " does not apply to --fp-type " +
                                 fp_type + "; it belongs to " + join_families(rule.owners) +
                                 ". " + way_out + ", or " + select + ".");
    }
}

// ---------------------------------------------------------------------------
// main
// ---------------------------------------------------------------------------

int main(int argc, char** argv) {
    std::signal(SIGINT, signal_handler);
    std::signal(SIGTERM, signal_handler);

    CLI::App app{"oepdist — pairwise and cross-distance matrices"};
    app.require_subcommand(1);

    int exit_code = 0;

    CommonOpts fp_co;
    std::string fp_type = "morgan";
    std::string fp_storage = "binary";
    std::string fp_metric = "tanimoto";
    unsigned int fp_numbits = 2048;
    unsigned int fp_radius = 2;
    unsigned int fp_min = 1, fp_max = 30;
    unsigned int fp_torsion_atom_count = 4;
    bool fp_use_chirality = false;
    std::string fp_atom_type;
    std::string fp_bond_type;

    auto* fp_cmd = app.add_subcommand("fp", "Fingerprint distance");
    AddCommonOpts(fp_cmd, fp_co);
    fp_cmd->add_option("--fp-type", fp_type,
        "Fingerprint type: morgan, atom_pair, topological_atom_pair, topological_torsions "
        "(OEFP), or circular, tree, path, maccs (OpenEye OEGraphSim)");
    fp_cmd->add_option("--storage", fp_storage,
        "Fingerprint storage: binary, count, sparse, sparse_count");
    fp_cmd->add_option("--numbits", fp_numbits,
        "Number of bits (default 2048; circular, tree and path take OpenEye's default "
        "when not given)");
    fp_cmd->add_option("--radius", fp_radius, "Morgan radius");
    fp_cmd->add_option("--min-distance", fp_min,
        "Minimum graph distance: atom_pair (default 1), circular radius, or tree/path bonds "
        "(OpenEye's default when not given)");
    fp_cmd->add_option("--max-distance", fp_max,
        "Maximum graph distance: atom_pair (default 30), circular radius, or tree/path bonds "
        "(OpenEye's default when not given)");
    fp_cmd->add_option("--torsion-atom-count", fp_torsion_atom_count,
        "Path length for topological_torsions");
    fp_cmd->add_flag("--use-chirality", fp_use_chirality,
        "Encode CIP stereochemistry in atom invariants (morgan, atom_pair, topological_torsions)");
    fp_cmd->add_option("--atom-type", fp_atom_type,
        "OpenEye atom type expression for circular, tree and path, such as AtmNum|Arom|Chiral "
        "(OpenEye's default when not given)");
    fp_cmd->add_option("--bond-type", fp_bond_type,
        "OpenEye bond type expression for circular, tree and path, such as Order|Chiral "
        "(OpenEye's default when not given)");
    fp_cmd->add_option("--metric", fp_metric,
        "Scalar metric: tanimoto, dice, manhattan, euclidean, canberra, bray_curtis, and others");
    bool fp_sim = false;
    fp_cmd->add_flag("--sim", fp_sim, "Return similarity instead of distance");

    fp_cmd->callback([&]() {
        OECluster::FingerprintOptions opts;
        opts.fp_type = fp_type;
        opts.storage = fp_storage;
        opts.numbits = fp_numbits;
        opts.radius = fp_radius;
        opts.min_distance = fp_min;
        opts.max_distance = fp_max;
        opts.torsion_atom_count = fp_torsion_atom_count;
        opts.use_chirality = fp_use_chirality;
        opts.metric = fp_metric;
        opts.similarity = fp_sim;
        opts.atom_type = fp_atom_type;
        opts.bond_type = fp_bond_type;

        // circular, tree and path read their width and range from the oe_*
        // fields, whose -1 default is OpenEye's own default for the type. Only
        // an option the caller wrote is routed, so an unwritten one takes
        // OpenEye's value rather than the 2048/1/30 meant for morgan and
        // atom_pair.
        if (is_parameterized_openeye_family(canonical_fingerprint_family(fp_type))) {
            if (option_was_given(fp_cmd, "--numbits")) {
                opts.oe_numbits = openeye_option_value("--numbits", fp_numbits);
            }
            if (option_was_given(fp_cmd, "--min-distance")) {
                opts.oe_min_distance = openeye_option_value("--min-distance", fp_min);
            }
            if (option_was_given(fp_cmd, "--max-distance")) {
                opts.oe_max_distance = openeye_option_value("--max-distance", fp_max);
            }
        }

        // Morgan's sparse generators validate a num_bits they never read: with
        // --storage sparse --numbits 0 the constructor raises "Morgan num_bits
        // must be greater than zero", naming the one remedy that cannot work --
        // a positive --numbits is refused below, and only dropping it succeeds.
        // Reset the field so the constructor never judges a value it will not
        // use. Nothing the caller typed is discarded silently: the same
        // predicate guards this reset and the refusal, so every run that
        // reaches here goes on to name --numbits.
        if (numbits_is_inapplicable(fp_cmd, fp_storage)) {
            opts.numbits = OECluster::FingerprintOptions().numbits;
        }

        // Called only after the constructor has accepted opts: the resolver
        // then cannot raise, and the sidecar records the values the
        // fingerprints were built with.
        auto sidecar_params = [&]() {
            const std::string family = canonical_fingerprint_family(fp_type);
            unsigned int numbits = fp_numbits;
            unsigned int min_distance = fp_min;
            unsigned int max_distance = fp_max;
            std::string atom_type;
            std::string bond_type;
            if (is_parameterized_openeye_family(family)) {
                const OECluster::FingerprintOptions resolved =
                    OECluster::resolve_openeye_fingerprint_options(opts);
                numbits = static_cast<unsigned int>(resolved.oe_numbits);
                min_distance = static_cast<unsigned int>(resolved.oe_min_distance);
                max_distance = static_cast<unsigned int>(resolved.oe_max_distance);
                atom_type = resolved.atom_type;
                bond_type = resolved.bond_type;
            } else if (family == "maccs") {
                numbits = MACCS166_NUM_BITS;
            }
            return "{" + JsonStr("fp_type", fp_type) + ","
                + JsonStr("storage", fp_storage) + ","
                + JsonNum("numbits", numbits) + ","
                + JsonNum("radius", fp_radius) + ","
                + JsonNum("min_distance", min_distance) + ","
                + JsonNum("max_distance", max_distance) + ","
                + JsonNum("torsion_atom_count", fp_torsion_atom_count) + ","
                + JsonBool("use_chirality", fp_use_chirality) + ","
                + JsonStr("atom_type", atom_type) + ","
                + JsonStr("bond_type", bond_type) + ","
                + JsonStr("metric", fp_metric) + ","
                + JsonBool("similarity", fp_sim) + "}";
        };

        if (fp_co.input2.empty()) {
            auto ms = ReadMolsProgress(fp_co.input1, fp_co);
            if (ms.ptrs.empty()) {
                std::cerr << "Error: No molecules read from "
                          << fp_co.input1 << std::endl;
                exit_code = 1; return;
            }
            OECluster::FingerprintComparison comparison(ms.ptrs, opts);
            // After the constructor and before any output: the constructor is
            // what validates --fp-type, --storage and --metric, so letting it
            // speak first is what stops an advisory refusal from answering a
            // caller whose real mistake is a misspelled selector. The price is
            // a file read and one fingerprint pass before an advisory raise,
            // which the Python surface pays for the same reason in
            // ``_build_fingerprint``.
            reject_inapplicable_fp_options(fp_cmd, fp_type, fp_storage);
            OEPDist::OutputMetadata meta{
                "pdist", "fingerprint", sidecar_params(), ms.labels, ms.labels};
            exit_code = run_pdist(comparison, fp_co.output, meta,
                fp_co.num_threads, fp_co.chunk_size,
                fp_co.cutoff, fp_co.progress());
        } else {
            auto sa = ReadMolsProgress(fp_co.input1, fp_co);
            auto sb = ReadMolsProgress(fp_co.input2, fp_co);
            if (sa.ptrs.empty()) {
                std::cerr << "Error: No molecules read from "
                          << fp_co.input1 << std::endl;
                exit_code = 1; return;
            }
            if (sb.ptrs.empty()) {
                std::cerr << "Error: No molecules read from "
                          << fp_co.input2 << std::endl;
                exit_code = 1; return;
            }
            std::vector<OEChem::OEMolBase*> all;
            all.insert(all.end(), sa.ptrs.begin(), sa.ptrs.end());
            all.insert(all.end(), sb.ptrs.begin(), sb.ptrs.end());
            OECluster::FingerprintComparison comparison(all, opts);
            // Ordered as in the pdist branch above, and for the same reason.
            reject_inapplicable_fp_options(fp_cmd, fp_type, fp_storage);
            OEPDist::OutputMetadata meta{
                "cdist", "fingerprint", sidecar_params(), sa.labels, sb.labels};
            exit_code = run_cdist(comparison, sa.ptrs.size(), fp_co.output, meta,
                fp_co.num_threads, fp_co.chunk_size,
                fp_co.cutoff, fp_co.progress());
        }
    });

    CommonOpts rocs_co;
    std::string rocs_score = "combo_norm", rocs_color_ff = "implicit-mills-dean";

    auto* rocs_cmd = app.add_subcommand("rocs", "ROCS shape overlay distance");
    AddCommonOpts(rocs_cmd, rocs_co);
    rocs_cmd->add_option("--score", rocs_score,
        "Score: combo_norm, combo, shape, color");
    rocs_cmd->add_option("--color-ff", rocs_color_ff,
        "Color force field");
    bool rocs_sim = false;
    rocs_cmd->add_flag("--sim", rocs_sim, "Return similarity instead of distance");

    rocs_cmd->callback([&]() {
        OECluster::ROCSOptions opts;
        opts.score_type = ParseScoreType(rocs_score);
        opts.color_ff_type = ParseColorFF(rocs_color_ff);
        opts.similarity = rocs_sim;

        std::string params = "{" + JsonStr("score", rocs_score) + ","
            + JsonStr("color_ff", rocs_color_ff) + "}";

        if (rocs_co.input2.empty()) {
            auto ms = ReadMultiConfProgress(rocs_co.input1, rocs_co);
            if (ms.mols.empty()) {
                std::cerr << "Error: No molecules read from "
                          << rocs_co.input1 << std::endl;
                exit_code = 1; return;
            }
            OECluster::ROCSComparison comparison(ms.mols, opts);
            OEPDist::OutputMetadata meta{
                "pdist", "rocs", params, ms.labels, ms.labels};
            exit_code = run_pdist(comparison, rocs_co.output, meta,
                rocs_co.num_threads, rocs_co.chunk_size,
                rocs_co.cutoff, rocs_co.progress());
        } else {
            auto sa = ReadMultiConfProgress(rocs_co.input1, rocs_co);
            auto sb = ReadMultiConfProgress(rocs_co.input2, rocs_co);
            if (sa.mols.empty() || sb.mols.empty()) {
                std::cerr << "Error: No molecules read" << std::endl;
                exit_code = 1; return;
            }
            std::vector<std::shared_ptr<OEChem::OEMol>> all;
            all.insert(all.end(), sa.mols.begin(), sa.mols.end());
            all.insert(all.end(), sb.mols.begin(), sb.mols.end());
            OECluster::ROCSComparison comparison(all, opts);
            OEPDist::OutputMetadata meta{
                "cdist", "rocs", params, sa.labels, sb.labels};
            exit_code = run_cdist(comparison, sa.mols.size(), rocs_co.output,
                meta, rocs_co.num_threads, rocs_co.chunk_size,
                rocs_co.cutoff, rocs_co.progress());
        }
    });

    CommonOpts sup_co;
    std::string sup_method = "global_carbon_alpha";
    std::string sup_score_type = "auto";
    bool sup_sim = false;
    std::string sup_predicate, sup_ref_predicate, sup_fit_predicate;

    auto* sup_cmd = app.add_subcommand("superpose",
        "Protein superposition distance");
    AddCommonOpts(sup_cmd, sup_co);
    sup_cmd->add_option("--method", sup_method,
        "Method: global_carbon_alpha, global, ddm, weighted, sse, sitehopper");
    sup_cmd->add_option("--score-type", sup_score_type,
        "Score: auto, rmsd, tanimoto, patch_score");
    sup_cmd->add_flag("--sim", sup_sim, "Return similarity instead of distance");
    sup_cmd->add_option("--predicate", sup_predicate,
        "oeselect expression for both ref and fit");
    sup_cmd->add_option("--ref-predicate", sup_ref_predicate,
        "Override predicate for ref structures");
    sup_cmd->add_option("--fit-predicate", sup_fit_predicate,
        "Override predicate for fit structures");

    sup_cmd->callback([&]() {
        OECluster::SuperposeOptions opts;
        opts.method = ParseSuperposeMethod(sup_method);
        opts.score_type = ParseSuperposeScoreType(sup_score_type);
        opts.similarity = sup_sim;
        opts.predicate = sup_predicate;
        opts.ref_predicate = sup_ref_predicate;
        opts.fit_predicate = sup_fit_predicate;

        std::string params = "{" + JsonStr("method", sup_method) + ","
            + JsonStr("score_type", sup_score_type) + ","
            + JsonBool("similarity", sup_sim) + "}";

        if (sup_co.input2.empty()) {
            OEPDist::DesignUnitSet ds;
            try {
                ds = ReadDUsProgress(sup_co.input1, sup_co);
            } catch (...) {}
            if (!ds.dus.empty()) {
                if (opts.method == OECluster::SuperposeMethod::SiteHopper)
                    AddPatchSurfaces(ds, sup_co.progress(), sup_co.verbose,
                                     sup_co.num_threads);
                OECluster::SuperposeComparison comparison(ds.dus, opts);
                OEPDist::OutputMetadata meta{
                    "pdist", comparison.ComparisonName(), params, ds.labels, ds.labels};
                exit_code = run_pdist(comparison, sup_co.output, meta,
                    sup_co.num_threads, sup_co.chunk_size,
                    sup_co.cutoff, sup_co.progress());
                return;
            }
            auto ms = ReadMolsProgress(sup_co.input1, sup_co);
            if (ms.ptrs.empty()) {
                std::cerr << "Error: No structures read from "
                          << sup_co.input1 << std::endl;
                exit_code = 1; return;
            }
            OECluster::SuperposeComparison comparison(ms.ptrs, opts);
            OEPDist::OutputMetadata meta{
                "pdist", comparison.ComparisonName(), params, ms.labels, ms.labels};
            exit_code = run_pdist(comparison, sup_co.output, meta,
                sup_co.num_threads, sup_co.chunk_size,
                sup_co.cutoff, sup_co.progress());
        } else {
            // Cross-distance: try design units first
            OEPDist::DesignUnitSet sa_du, sb_du;
            try {
                sa_du = ReadDUsProgress(sup_co.input1, sup_co);
                sb_du = ReadDUsProgress(sup_co.input2, sup_co);
            } catch (...) {}
            if (!sa_du.dus.empty() && !sb_du.dus.empty()) {
                if (opts.method == OECluster::SuperposeMethod::SiteHopper) {
                    AddPatchSurfaces(sa_du, sup_co.progress(), sup_co.verbose,
                                     sup_co.num_threads);
                    AddPatchSurfaces(sb_du, sup_co.progress(), sup_co.verbose,
                                     sup_co.num_threads);
                }
                std::vector<std::shared_ptr<OEBio::OEDesignUnit>> all;
                all.insert(all.end(), sa_du.dus.begin(), sa_du.dus.end());
                all.insert(all.end(), sb_du.dus.begin(), sb_du.dus.end());
                OECluster::SuperposeComparison comparison(all, opts);
                OEPDist::OutputMetadata meta{
                    "cdist", comparison.ComparisonName(), params, sa_du.labels, sb_du.labels};
                exit_code = run_cdist(comparison, sa_du.dus.size(), sup_co.output,
                    meta, sup_co.num_threads, sup_co.chunk_size,
                    sup_co.cutoff, sup_co.progress());
                return;
            }
            auto sa = ReadMolsProgress(sup_co.input1, sup_co);
            auto sb = ReadMolsProgress(sup_co.input2, sup_co);
            if (sa.ptrs.empty() || sb.ptrs.empty()) {
                std::cerr << "Error: No structures read" << std::endl;
                exit_code = 1; return;
            }
            std::vector<OEChem::OEMolBase*> all;
            all.insert(all.end(), sa.ptrs.begin(), sa.ptrs.end());
            all.insert(all.end(), sb.ptrs.begin(), sb.ptrs.end());
            OECluster::SuperposeComparison comparison(all, opts);
            OEPDist::OutputMetadata meta{
                "cdist", comparison.ComparisonName(), params, sa.labels, sb.labels};
            exit_code = run_cdist(comparison, sa.ptrs.size(), sup_co.output,
                meta, sup_co.num_threads, sup_co.chunk_size,
                sup_co.cutoff, sup_co.progress());
        }
    });

    try {
        CLI11_PARSE(app, argc, argv);
    } catch (const std::exception& e) {
        indicators::show_console_cursor(true);
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
    indicators::show_console_cursor(true);
    return exit_code;
}
