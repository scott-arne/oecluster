/**
 * @file KMedoidsBudget.h
 * @brief How much comparison work a streamed k-medoids run costs.
 */

#ifndef OECLUSTER_SRC_CLUSTERING_KMEDOIDSBUDGET_H
#define OECLUSTER_SRC_CLUSTERING_KMEDOIDSBUDGET_H

#include <cstddef>

#include "oecluster/clustering/KMedoids.h"

namespace OECluster::detail {

/// Default ceiling on comparisons for a streamed run: about three hours of
/// single-threaded comparison *work* at the measured rate of 0.0356
/// microseconds per comparison -- which the default chunking runs in well under
/// an hour of wall time at an item count in the tens of thousands, because a
/// sweep is spread over ceil(n / chunk_size) workers. Work, not elapsed time,
/// is what a count can honestly bound: the wall clock also depends on the
/// chunking and on what else the machine is doing, and neither is this limit's
/// to promise.
///
/// The rate is a single-threaded in-kernel Compare() on a 2048-bit
/// fingerprint, measured by two in-kernel routes -- one differencing a single
/// sweep out of two budgeted runs, one dividing a whole run by its closed-form
/// comparison count -- agreeing to 3%. So it is what this limit is calibrated
/// for and not a property of streamed k-medoids. A dearer comparison buys
/// proportionally less time at the same count -- a SiteHopper Compare costs
/// around 0.9 seconds, where this limit is geological -- so a caller whose
/// comparison is far cheaper or far dearer sets max_comparisons rather than
/// living with this number.
///
/// The three hours is the judgement; only the arithmetic under it is measured.
/// An earlier 10'000'000'000 was derived from an assumed microsecond per
/// comparison and bought about six minutes of work, which would have refused
/// runs finishing well inside half an hour on the very problems too large to
/// hold a matrix for. The KMedoidsStreamingTest case named for this constant
/// pins that repair in behaviour rather than in digits.
constexpr size_t KMEDOIDS_DEFAULT_MAX_COMPARISONS = 300'000'000'000;

/**
 * @brief Comparisons in one pass over every pair.
 *
 * Every ordered pair except the diagonal: a candidate's scan reads its whole
 * row, and nothing is retained between candidates, so each unordered pair is
 * read twice per sweep. The diagonal is free.
 *
 * :param n: Item count.
 * :returns: n * (n - 1), saturating rather than wrapping.
 */
inline size_t sweep_comparisons(size_t n) {
    if (n < 2) {
        return 0;
    }
    // Saturate for the same reason unavoidable_comparisons() does, and it has
    // to happen here too: the product passes 2^64 just above n = 2^32, and a
    // wrap there would answer 2^32 -- cheap enough for any budget to accept.
    const size_t limit = static_cast<size_t>(-1);
    return n > limit / (n - 1) ? limit : n * (n - 1);
}

/**
 * @brief Comparisons in one verification pass.
 *
 * The pass scores every (candidate, slot) pair and rescans every item for
 * each, so it costs ``k`` sweeps where the predicted-delta scan costs one.
 * Pricing it as a single sweep is what let a budgeted run overrun its limit
 * by a factor of ``k``.
 *
 * :param n: Item count.
 * :param k: Medoid count.
 * :returns: k sweeps, saturating rather than wrapping.
 */
inline size_t verification_comparisons(size_t n, size_t k) {
    const size_t sweep = sweep_comparisons(n);
    const size_t limit = static_cast<size_t>(-1);
    if (sweep != 0 && k > limit / sweep) {
        return limit;
    }
    return k * sweep;
}

/**
 * @brief Sweeps the initializer makes before the swap loop starts.
 *
 * :param k: Medoid count.
 * :param init: Initialization strategy.
 * :returns: The sweep count.
 */
inline size_t initializer_sweeps(size_t k, KMedoidsInit init) {
    switch (init) {
        case KMedoidsInit::Build:
            // k, not k - 1: build_initialize() opens with a global-medoid
            // pass to pick the first seed and only then loops k - 1 times.
            return k;
        case KMedoidsInit::FarthestFirst:
            return 1;
        case KMedoidsInit::Explicit:
            return 0;
    }
    return 0;
}

/**
 * @brief Whole sweeps plus the medoid column cache fill.
 *
 * Shared by the two prices below, which differ only in how many sweeps they
 * count.
 *
 * :param n: Item count.
 * :param k: Medoid count.
 * :param sweeps: Sweep count.
 * :returns: ``sweeps * n * (n - 1) + n * k``, saturating rather than wrapping.
 */
inline size_t sweeps_and_cache_fill(size_t n, size_t k, size_t sweeps) {
    // Saturate: these products reach 1e10 at n = 100000 and the caller
    // compares against a budget, so a wrap would read as cheap work.
    const size_t sweep = sweep_comparisons(n);
    const size_t limit = static_cast<size_t>(-1);
    if (sweep != 0 && sweeps > limit / sweep) {
        return limit;
    }
    const size_t sweeps_total = sweeps * sweep;
    if (n != 0 && k > (limit - sweeps_total) / n) {
        return limit;
    }
    return sweeps_total + n * k;
}

/**
 * @brief Comparisons spent before the swap loop starts.
 *
 * The initializer and the one-off medoid column cache fill:
 * ``init sweeps * n * (n - 1) + n * k``. The streamed entry point keeps this
 * back from the budget and hands the swap loop the rest, so the loop's own
 * per-pass charges are the only charges its passes incur.
 *
 * :param n: Item count.
 * :param k: Medoid count.
 * :param init: Initialization strategy.
 * :returns: The comparison count, saturating rather than wrapping.
 */
inline size_t setup_comparisons(size_t n, size_t k, KMedoidsInit init) {
    return sweeps_and_cache_fill(n, k, initializer_sweeps(k, init));
}

/**
 * @brief Comparisons a run must make whatever the swap loop does.
 *
 * The least work any run does, which is the work of one that converges at
 * once: the setup above, then one predicted-delta sweep that finds no
 * improving swap, then one verification pass that confirms it --
 * ``(init sweeps + 1 + k) * n * (n - 1) + n * k``. Nothing here depends on
 * the iteration count, which is what makes refusing on it honest, and the
 * two loop passes are reserved for the loop to spend rather than priced
 * beside its own charges: a floor that charged the verification pass twice
 * and left out the sweep ahead of it could never converge at its own value.
 *
 * :param n: Item count.
 * :param k: Medoid count.
 * :param init: Initialization strategy.
 * :returns: The comparison count, saturating rather than wrapping.
 */
inline size_t unavoidable_comparisons(size_t n, size_t k, KMedoidsInit init) {
    // The sweep count is summed before it is multiplied, so it is guarded too
    // -- Build's total is 2k + 1, which wraps from k = 2^63 up, and this
    // fires at exactly that boundary.
    const size_t limit = static_cast<size_t>(-1);
    const size_t init_sweeps = initializer_sweeps(k, init);
    if (k == limit || init_sweeps > limit - (k + 1)) {
        return limit;
    }
    return sweeps_and_cache_fill(n, k, init_sweeps + 1 + k);
}

}  // namespace OECluster::detail

#endif  // OECLUSTER_SRC_CLUSTERING_KMEDOIDSBUDGET_H
