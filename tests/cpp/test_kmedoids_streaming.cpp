/**
 * @file test_kmedoids_streaming.cpp
 * @brief The streaming distance source, the budget arithmetic and the entry point.
 */
#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "oecluster/Error.h"
#include "oecluster/GateFacts.h"
#include "oecluster/StorageBackend.h"
#include "oecluster/clustering/KMedoids.h"

#include "../../src/clustering/KMedoidsBudget.h"
#include "../../src/clustering/KMedoidsDistanceSource.h"
#include "diversity_test_support.h"
#include "mst_test_support.h"
#include "streaming_test_support.h"

using namespace OECluster;
using namespace diversity_test;
using namespace mst_test;
using namespace streaming_test;

// diversity_test::Line(n) is the fixture here: items on a line with
// d(i, j) = j - i, condensed for pairs i < j.

TEST(KMedoidsBudgetTest, ASweepIsEveryOrderedPairExceptTheDiagonal) {
    EXPECT_EQ(detail::sweep_comparisons(1), 0u);
    EXPECT_EQ(detail::sweep_comparisons(2), 2u);
    EXPECT_EQ(detail::sweep_comparisons(100), 9900u);
}

// A verification candidate is rescored against every item, for every slot, so
// the pass is k sweeps and not one. Pricing it as one is what let a budgeted
// run overrun its limit by a factor of k.
TEST(KMedoidsBudgetTest, AVerificationPassCostsOneSweepPerMedoid) {
    EXPECT_EQ(detail::verification_comparisons(100, 5),
              5 * detail::sweep_comparisons(100));
    EXPECT_EQ(detail::verification_comparisons(100, 0), 0u);
    // Saturates for the reason the counts below do: a wrapped cost would read
    // as a pass cheap enough to start.
    const size_t widest = size_t{1} << 32;
    EXPECT_EQ(detail::verification_comparisons(widest, 2),
              std::numeric_limits<size_t>::max());
}

// The floor is the least work a run that converges at once can do: the
// initializer, the cache fill, the predicted-delta scan that finds no
// improving swap, and the verification pass that confirms it. Pricing only
// the verification pass behind the initializer left no room for the scan that
// has to come first, so a budget exactly at the floor could never converge.
TEST(KMedoidsBudgetTest, UnavoidableWorkCountsInitTheCacheAndTheCheapestLoop) {
    const size_t n = 100;
    const size_t k = 5;
    const size_t sweep = detail::sweep_comparisons(n);
    // Build: k init sweeps -- the global-medoid pass that picks the first
    // seed, then k - 1 gain passes -- plus one predicted sweep, k verification
    // sweeps and one cache fill.
    EXPECT_EQ(detail::unavoidable_comparisons(n, k, KMedoidsInit::Build),
              k * sweep + sweep + k * sweep + n * k);
    // FarthestFirst: about one init sweep.
    EXPECT_EQ(detail::unavoidable_comparisons(n, k, KMedoidsInit::FarthestFirst),
              sweep + sweep + k * sweep + n * k);
    // Explicit: no init sweep at all, so the loop's two passes are the whole
    // of it beside the cache.
    EXPECT_EQ(detail::unavoidable_comparisons(n, k, KMedoidsInit::Explicit),
              sweep + k * sweep + n * k);
}

// What the entry point spends before the swap loop starts, and so what it
// keeps back from the loop's allowance. The rest of the floor is the two
// passes the loop must be able to afford, handed to the loop to spend rather
// than charged to it a second time.
TEST(KMedoidsBudgetTest, SetupWorkIsTheFloorLessTheLoopsCheapestRun) {
    const size_t n = 100;
    const size_t k = 5;
    const size_t sweep = detail::sweep_comparisons(n);
    EXPECT_EQ(detail::setup_comparisons(n, k, KMedoidsInit::Build),
              k * sweep + n * k);
    EXPECT_EQ(detail::setup_comparisons(n, k, KMedoidsInit::FarthestFirst),
              sweep + n * k);
    EXPECT_EQ(detail::setup_comparisons(n, k, KMedoidsInit::Explicit), n * k);
    for (const KMedoidsInit init : {KMedoidsInit::Build, KMedoidsInit::FarthestFirst,
                                    KMedoidsInit::Explicit}) {
        EXPECT_EQ(detail::unavoidable_comparisons(n, k, init) -
                      detail::setup_comparisons(n, k, init),
                  sweep + detail::verification_comparisons(n, k));
    }
    // Saturates as the floor does, so a wrapped setup cost can never leave
    // the loop an allowance the budget did not contain.
    const size_t widest = size_t{1} << 32;
    EXPECT_EQ(detail::setup_comparisons(widest + 1, 1, KMedoidsInit::FarthestFirst),
              std::numeric_limits<size_t>::max());
}

// The products below are the whole reason both budget functions saturate: a
// wrapped count reads as *cheap* work, so the ceiling it feeds would wave
// through exactly the runs it exists to refuse. Each case names what the
// unguarded arithmetic would have answered instead.
TEST(KMedoidsBudgetTest, ASweepSaturatesRatherThanWrapping) {
    constexpr size_t LIMIT = std::numeric_limits<size_t>::max();
    // The widest item count whose sweep still fits: n * (n - 1) is one 2^32
    // short of 2^64.
    const size_t widest = size_t{1} << 32;
    EXPECT_EQ(detail::sweep_comparisons(widest), widest * (widest - 1));
    // One more item and the product passes 2^64, wrapping to a mere 2^32.
    EXPECT_EQ(detail::sweep_comparisons(widest + 1), LIMIT);
}

TEST(KMedoidsBudgetTest, UnavoidableWorkSaturatesOnEitherProduct) {
    constexpr size_t LIMIT = std::numeric_limits<size_t>::max();
    const size_t widest = size_t{1} << 32;

    // Sweeps product: Explicit's one predicted sweep plus one verification
    // sweep is twice a sweep that already fills most of the range. Unguarded
    // it would wrap to roughly 2^64 - 2^33, which is still far past any
    // budget and so would still be refused -- but on a figure the refusal
    // message would quote wrongly.
    EXPECT_EQ(detail::unavoidable_comparisons(widest, 1, KMedoidsInit::Explicit),
              LIMIT);

    // Cache-fill product: two items make a sweep of 2, so 2^62 medoids buy
    // 2^62 + 1 sweeps that still fit, and the n * k cache fill is what tips
    // the sum over. Unguarded it lands on 2^64 + 2 and wraps to 2 -- free
    // work. One medoid fewer and the sum is 2^64 - 2, which fits, so the
    // guard fires where the arithmetic breaks and not a step early.
    const size_t quarter = size_t{1} << 62;
    EXPECT_EQ(detail::unavoidable_comparisons(2, quarter, KMedoidsInit::Explicit),
              LIMIT);
    EXPECT_EQ(detail::unavoidable_comparisons(2, quarter - 1, KMedoidsInit::Explicit),
              LIMIT - 1);

    // The sweep count is a sum before it is a product, so it is guarded in
    // its own right: Build's k init sweeps, one predicted sweep and k
    // verification sweeps are 2k + 1, which wraps from k = 2^63 up. At
    // exactly that boundary the wrapped sum is one, and with a single item no
    // later guard would notice -- the answer would be a plain 2^63 rather
    // than a refusal.
    const size_t half = size_t{1} << 63;
    EXPECT_EQ(detail::unavoidable_comparisons(1, half, KMedoidsInit::Build),
              LIMIT);
    // One medoid below the boundary 2k + 1 is exactly the limit and still
    // fits, so this guard too fires where the arithmetic breaks.
    EXPECT_EQ(detail::unavoidable_comparisons(1, half - 1, KMedoidsInit::Build),
              half - 1);

    // A control on the same scale: still saturating would make the cases
    // above prove nothing, so check the guard is not simply always firing.
    // Zero medoids buys no verification and Explicit no init sweep, leaving
    // the lone predicted sweep.
    EXPECT_EQ(detail::unavoidable_comparisons(widest, 0, KMedoidsInit::Explicit),
              widest * (widest - 1));
}

TEST(KMedoidsStreamingSourceTest, TheDiagonalIsZeroAndCostsNoComparison) {
    CountingComparison comparison(4, GateFacts());
    detail::StreamingDistanceRunner distances(comparison, "k_medoids",
                                              /*num_threads=*/1, /*chunk_size=*/1);
    distances.WithAccessor([](const auto& local) {
        EXPECT_EQ(local(2, 2), 0.0);
    });
    EXPECT_EQ(comparison.Count(), 0u);
}

TEST(KMedoidsStreamingSourceTest, ReadsTheSamePairInBothDirections) {
    // PairCountingComparison throws on any read with i >= j, so reaching the
    // second assertion at all is the proof that the source canonicalises.
    PairCountingComparison comparison(4, Line(4));
    detail::StreamingDistanceRunner distances(comparison, "k_medoids",
                                              /*num_threads=*/1, /*chunk_size=*/1);
    distances.WithAccessor([](const auto& local) {
        EXPECT_EQ(local(1, 3), 2.0);
        EXPECT_EQ(local(3, 1), 2.0);
    });
    EXPECT_EQ(comparison.Total(), 2u);
}

TEST(KMedoidsStreamingSourceTest, RefusesANonFiniteValueNamingThePair) {
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    ScriptedPairComparison comparison(4, Line(4), 1, 2, {nan_value});
    detail::StreamingDistanceRunner distances(comparison, "k_medoids",
                                              /*num_threads=*/1, /*chunk_size=*/1);
    distances.WithAccessor([](const auto& local) {
        try {
            local(1, 2);
            FAIL() << "a non-finite distance must be refused";
        } catch (const std::runtime_error& error) {
            const std::string message = error.what();
            EXPECT_NE(message.find("1"), std::string::npos);
            EXPECT_NE(message.find("2"), std::string::npos);
        }
    });
}

TEST(KMedoidsStreamingSourceTest, RefusesAnotherPassAfterOneFailed) {
    ConstantComparison comparison(8, 1.0);
    detail::StreamingDistanceRunner distances(comparison, "k_medoids",
                                              /*num_threads=*/2, /*chunk_size=*/2);
    EXPECT_THROW(distances.Run(8,
                               [](const auto&, size_t, size_t) {
                                   throw std::runtime_error("the body failed");
                               }),
                 std::runtime_error);

    // The pool is owned for the runner's lifetime and its cancelled flag is
    // sticky, so without the guard this pass would run no chunk at all and the
    // kernel would read its untouched output as a converged answer.
    bool ran = false;
    EXPECT_THROW(distances.Run(8, [&](const auto&, size_t, size_t) { ran = true; }),
                 std::logic_error);
    EXPECT_FALSE(ran);
}

// A chunk size of zero is rejected by validate_options today, so this is not a
// reachable input -- but the matrix runner hands its accessor straight to the
// body whatever the chunk size, and a serial pass on the calling thread has no
// chunks to size anyway. Leaving the streaming runner to answer differently
// would make a silent no-op wait for the next entry point to reach it, and a
// skipped body is the one failure RunGuarded cannot catch: nothing throws.
TEST(KMedoidsStreamingSourceTest, RunsSerialWorkEvenWithoutAUsableChunkSize) {
    ConstantComparison comparison(4, 1.0);
    detail::StreamingDistanceRunner distances(comparison, "k_medoids",
                                              /*num_threads=*/1, /*chunk_size=*/0);
    bool ran = false;
    distances.WithAccessor([&](const auto& local) {
        ran = true;
        EXPECT_EQ(local(0, 1), 1.0);
    });
    EXPECT_TRUE(ran);
}

// Bit-identical results across num_threads and chunk_size is the guarantee the
// streaming path exists to keep, and it rests entirely on the two runners
// splitting a pass the same way: a kernel sums a candidate's row within one
// chunk, so a different chunk boundary is a different summation order. Nothing
// else in the suite would notice that, because every other test asks whether a
// run is correct, not whether it is partitioned identically to the other input.
TEST(KMedoidsStreamingSourceTest, PartitionsAPassExactlyAsTheMatrixRunnerDoes) {
    const std::vector<size_t> sizes = {1, 2, 3, 5, 8, 13, 40};
    const std::vector<size_t> threads = {0, 1, 2, 3, 8};
    const std::vector<size_t> chunks = {1, 2, 3, 7, 4096,
                                        std::numeric_limits<size_t>::max()};
    size_t configs = 0;
    for (const size_t n : sizes) {
        const std::vector<double> condensed = Line(n);
        for (const size_t num_threads : threads) {
            for (const size_t chunk_size : chunks) {
                for (const size_t range : {n, n / 2 + 1}) {
                    SCOPED_TRACE(testing::Message()
                                 << "n=" << n << " num_threads=" << num_threads
                                 << " chunk_size=" << chunk_size
                                 << " range=" << range);
                    std::mutex chunk_mutex;
                    std::vector<std::pair<size_t, size_t>> matrix_chunks;
                    std::vector<std::pair<size_t, size_t>> stream_chunks;

                    detail::MatrixDistanceRunner matrix(
                        condensed.empty() ? nullptr : condensed.data(), n,
                        num_threads, chunk_size);
                    matrix.Run(range, [&](const auto&, size_t begin, size_t end) {
                        std::lock_guard<std::mutex> lock(chunk_mutex);
                        matrix_chunks.emplace_back(begin, end);
                    });

                    ConstantComparison comparison(n, 1.0);
                    detail::StreamingDistanceRunner stream(comparison, "probe",
                                                           num_threads, chunk_size);
                    stream.Run(range, [&](const auto&, size_t begin, size_t end) {
                        std::lock_guard<std::mutex> lock(chunk_mutex);
                        stream_chunks.emplace_back(begin, end);
                    });

                    std::sort(matrix_chunks.begin(), matrix_chunks.end());
                    std::sort(stream_chunks.begin(), stream_chunks.end());
                    EXPECT_EQ(matrix_chunks, stream_chunks);
                    EXPECT_EQ(matrix.ChunkSize(range), stream.ChunkSize(range));
                    ++configs;
                }
            }
        }
    }
    // A mistyped loop bound would make every assertion above vacuous.
    EXPECT_EQ(configs, 420u);
}

// The central claim: streamed equals the matrix filled through the same
// Compare, bit for bit, at every thread count and chunk size.
TEST(KMedoidsStreamingTest, MatchesTheMatrixPathBitwise) {
    for (size_t n : {size_t{6}, size_t{17}, size_t{40}}) {
        // PairCountingComparison additionally throws on any i >= j read, so
        // this sweep doubles as the orientation proof.
        PairCountingComparison comparison(n, Line(n));
        const DenseStorage storage = CompareFilled(comparison);
        for (size_t k : {size_t{1}, size_t{2}, size_t{5}}) {
            if (k >= n) {
                continue;
            }
            for (auto init : {KMedoidsInit::Build, KMedoidsInit::FarthestFirst}) {
                for (size_t threads : {size_t{1}, size_t{4}}) {
                    for (size_t chunk : {size_t{1}, size_t{4096}}) {
                        SCOPED_TRACE(testing::Message()
                                     << "n=" << n << " k=" << k << " init="
                                     << static_cast<int>(init)
                                     << " threads=" << threads
                                     << " chunk=" << chunk);
                        KMedoidsOptions options;
                        options.n_clusters = k;
                        options.init = init;
                        options.num_threads = threads;
                        options.chunk_size = chunk;

                        const KMedoidsResult expected =
                            k_medoids_cluster(storage, options);
                        const KMedoidsResult actual =
                            k_medoids_cluster(comparison, options);

                        EXPECT_EQ(actual.Labels(), expected.Labels());
                        EXPECT_EQ(actual.Medoids(), expected.Medoids());
                        EXPECT_EQ(actual.Cost(), expected.Cost());
                        EXPECT_EQ(actual.NumIterations(), expected.NumIterations());
                        EXPECT_EQ(actual.Converged(), expected.Converged());
                    }
                }
            }
        }
    }
}

TEST(KMedoidsStreamingTest, EveryItemItsOwnMedoidCostsNoComparison) {
    CountingComparison comparison(5, GateFacts());
    KMedoidsOptions options;
    options.n_clusters = 5;
    const KMedoidsResult result = k_medoids_cluster(comparison, options);
    EXPECT_EQ(result.NumClusters(), 5u);
    EXPECT_EQ(comparison.Count(), 0u);
}

TEST(KMedoidsStreamingTest, RefusesWhenUnavoidableWorkExceedsTheBudget) {
    ConstantComparison comparison(50, 1.0);
    KMedoidsOptions options;
    options.n_clusters = 4;
    options.init = KMedoidsInit::Build;
    // Unavoidable work is (2k + 1) sweeps + n * k; one below that refuses.
    options.max_comparisons =
        detail::unavoidable_comparisons(50, 4, KMedoidsInit::Build) - 1;
    EXPECT_THROW(k_medoids_cluster(comparison, options), std::invalid_argument);

    options.max_comparisons =
        detail::unavoidable_comparisons(50, 4, KMedoidsInit::Build);
    EXPECT_NO_THROW(k_medoids_cluster(comparison, options));
}

// Every other budget test supplies its own limit, so until this one existed
// nothing anywhere pinned the default: it could be rewritten, or lose a digit,
// with the whole suite still green. What is pinned is the property rather than
// the digits -- the item counts the default is meant to admit and refuse --
// because the digits are an arithmetic consequence of a measured comparison
// rate, and re-measuring on faster hardware should be free to move them.
//
// The bracket is also the regression that motivated the current value. The
// default was once 10'000'000'000, derived from an assumed microsecond per
// comparison; at the measured 0.0356 microseconds that bought six minutes of
// work rather than the three hours it claimed, and it refused N = 45000 --
// squarely inside the range this feature exists for, since a 45000-item matrix
// is 8 GB. The first expectation below is that refusal, inverted.
TEST(KMedoidsStreamingTest, TheDefaultBudgetAdmitsTheSizesItIsCalibratedFor) {
    // 8.3e10 comparisons: admitted now, refused under the old default.
    EXPECT_LE(detail::unavoidable_comparisons(45000, 20, KMedoidsInit::Build),
              detail::KMEDOIDS_DEFAULT_MAX_COMPARISONS);
    // 4.1e11: still refused, so the repair did not simply remove the brake.
    EXPECT_GT(detail::unavoidable_comparisons(100000, 20, KMedoidsInit::Build),
              detail::KMEDOIDS_DEFAULT_MAX_COMPARISONS);

    // Through the entry point rather than the arithmetic alone, and at the
    // one size where both halves of the bracket are observable in a single
    // call: Build's 4.1e11 floor is refused while the advice reports
    // farthest-first's 2.2e11 as fitting. Under the old default the same call
    // ended "still over it", so this wording is what distinguishes the two
    // constants. Costs nothing despite the item count -- the floor is priced
    // and refused before any pair is scored.
    ConstantComparison huge(100000, 1.0);
    KMedoidsOptions defaulted;
    defaulted.n_clusters = 20;
    defaulted.init = KMedoidsInit::Build;
    ASSERT_EQ(defaulted.max_comparisons, 0u) << "0 must still mean the default";
    try {
        k_medoids_cluster(huge, defaulted);
        FAIL() << "the default budget admitted a 4.1e11-comparison floor";
    } catch (const std::invalid_argument& error) {
        const size_t farthest_first =
            detail::unavoidable_comparisons(100000, 20, KMedoidsInit::FarthestFirst);
        EXPECT_NE(std::string(error.what()).find(
                      "init=farthest_first would need " +
                      std::to_string(farthest_first) +
                      " instead, which fits within this limit."),
                  std::string::npos)
            << error.what();
    }
}

// The refusal's advice is release-note text, and no rule of thumb about it is
// true across the range: Build's floor is 2k + 1 passes over every pair
// against farthest-first's k + 2, so switching saves nothing at k = 1, a fifth
// at k = 2, and under half however large k grows. Pricing both floors for the
// k actually asked for is what makes the advice answerable; suppressing it
// where it saves nothing is what stops it sending a caller in a circle.
TEST(KMedoidsStreamingTest, ARefusalPricesTheAlternativeForTheMedoidCountAsked) {
    const size_t n = 50;
    auto refusal = [n](size_t k, size_t limit) {
        ConstantComparison comparison(n, 1.0);
        KMedoidsOptions options;
        options.n_clusters = k;
        options.init = KMedoidsInit::Build;
        options.max_comparisons = limit;
        try {
            k_medoids_cluster(comparison, options);
            return std::string("no refusal");
        } catch (const std::invalid_argument& error) {
            return std::string(error.what());
        }
    };

    // One medoid: the two floors are equal, so the switch would return this
    // very message unchanged and is not offered.
    const std::string single = refusal(1, 100);
    EXPECT_NE(single.find(std::to_string(detail::unavoidable_comparisons(
                  n, 1, KMedoidsInit::Build))),
              std::string::npos);
    EXPECT_EQ(single.find("farthest_first"), std::string::npos);

    // Four medoids, and a limit neither floor clears: the alternative is
    // named with its own number and reported as still out of reach.
    const size_t cheaper =
        detail::unavoidable_comparisons(n, 4, KMedoidsInit::FarthestFirst);
    const std::string unreachable = refusal(4, 100);
    EXPECT_NE(unreachable.find(std::to_string(cheaper)), std::string::npos);
    EXPECT_NE(unreachable.find("still over it"), std::string::npos);

    // The same four medoids against a limit the alternative does clear, which
    // is the one case where the advice is worth acting on.
    const std::string reachable = refusal(4, cheaper + 1);
    EXPECT_NE(reachable.find(std::to_string(cheaper)), std::string::npos);
    EXPECT_NE(reachable.find("fits within this limit"), std::string::npos);
}

TEST(KMedoidsStreamingTest, AnExhaustedBudgetStopsTheSameWayAtEveryThreadCount) {
    KMedoidsResult first;
    for (size_t threads : {size_t{1}, size_t{4}}) {
        PairCountingComparison comparison(40, Line(40));
        KMedoidsOptions options;
        options.n_clusters = 3;
        options.init = KMedoidsInit::FarthestFirst;
        options.num_threads = threads;
        // One sweep past the floor. The line fixture accepts two swaps before
        // it verifies, so the third scan leaves too little for the
        // verification pass and the run stops ahead of it.
        options.max_comparisons =
            detail::unavoidable_comparisons(40, 3, KMedoidsInit::FarthestFirst) +
            detail::sweep_comparisons(40);
        const KMedoidsResult result = k_medoids_cluster(comparison, options);
        EXPECT_FALSE(result.Converged());
        EXPECT_LT(result.NumIterations(), options.max_iterations);
        if (threads == 1) {
            first = result;
        } else {
            EXPECT_EQ(result.Labels(), first.Labels());
            EXPECT_EQ(result.Medoids(), first.Medoids());
            EXPECT_EQ(result.Cost(), first.Cost());
        }
    }
}

// Two groups far apart, with the explicit start at the centre of each: no
// swap improves it, so the cheapest run there is -- fill the cache, scan once
// for a predicted swap, find none, verify -- is the whole run. The floor
// prices exactly that, so a budget at the floor must converge. It used to
// charge the verification pass twice, once in the floor and again from the
// loop's allowance, and price no scan ahead of it, so a run at the floor
// stopped before the scan and could never converge however good its start.
TEST(KMedoidsStreamingTest, AnOptimalExplicitStartConvergesAtItsFloor) {
    const std::vector<double> groups = Positions({0, 1, 2, 100, 101, 102});
    const size_t n = 6;
    const size_t k = 2;
    PairCountingComparison comparison(n, groups);
    KMedoidsOptions options;
    options.n_clusters = k;
    options.init = KMedoidsInit::Explicit;
    options.initial_medoids = {1, 4};
    options.max_comparisons =
        detail::unavoidable_comparisons(n, k, KMedoidsInit::Explicit);

    const KMedoidsResult result = k_medoids_cluster(comparison, options);
    EXPECT_TRUE(result.Converged());
    EXPECT_EQ(result.NumIterations(), 0u);
    EXPECT_EQ(result.Medoids(), (std::vector<size_t>{1, 4}));
    // The other direction matters as much: a floor priced below what the run
    // spends would wave through runs it exists to refuse.
    EXPECT_LE(comparison.Total(), options.max_comparisons);
}

TEST(KMedoidsStreamingTest, OneComparisonBelowTheFloorIsRefused) {
    const size_t n = 6;
    const size_t k = 2;
    PairCountingComparison comparison(n, Positions({0, 1, 2, 100, 101, 102}));
    KMedoidsOptions options;
    options.n_clusters = k;
    options.init = KMedoidsInit::Explicit;
    options.initial_medoids = {1, 4};
    options.max_comparisons =
        detail::unavoidable_comparisons(n, k, KMedoidsInit::Explicit) - 1;

    EXPECT_THROW(k_medoids_cluster(comparison, options), std::invalid_argument);
    EXPECT_EQ(comparison.Total(), 0u);
}

// The reason the loop checks twice: the verification pass rescans every item
// for each of the k slots, so it costs k sweeps. Charged as one, a budget that
// admitted it was overrun by a factor of k -- 11466 comparisons spent against
// a limit of 5100 at n = 50, k = 4. Priced properly the pass does not start
// unless all k sweeps fit.
//
// Both explicit medoids start in one group, so the run accepts one swap, to
// the optimum, and must then scan again and verify. At the floor the first
// scan spends the sweep the floor reserves, the second fits inside the
// verification reservation, and what is left cannot pay for the k-sweep pass:
// the run stops between the two rather than starting a pass it cannot finish.
TEST(KMedoidsStreamingTest, TheVerificationPassOnlyRunsWhenItsKSweepsFit) {
    const std::vector<double> groups = Positions({0, 1, 2, 100, 101, 102});
    const size_t n = 6;
    const size_t k = 2;
    const size_t floor =
        detail::unavoidable_comparisons(n, k, KMedoidsInit::Explicit);
    const size_t sweep = detail::sweep_comparisons(n);

    KMedoidsOptions options;
    options.n_clusters = k;
    options.init = KMedoidsInit::Explicit;
    options.initial_medoids = {0, 1};

    PairCountingComparison stopped(n, groups);
    options.max_comparisons = floor;
    const KMedoidsResult early = k_medoids_cluster(stopped, options);
    EXPECT_FALSE(early.Converged());
    EXPECT_EQ(early.NumIterations(), 1u);
    EXPECT_EQ(early.Medoids(), (std::vector<size_t>{1, 4}));
    EXPECT_LE(stopped.Total(), options.max_comparisons);

    // One sweep more and the pass runs. Convergence is the witness that it
    // did: only verification_pass can set it.
    PairCountingComparison verified(n, groups);
    options.max_comparisons = floor + sweep;
    const KMedoidsResult full = k_medoids_cluster(verified, options);
    EXPECT_TRUE(full.Converged());
    EXPECT_EQ(full.NumIterations(), 1u);
    EXPECT_LE(verified.Total(), options.max_comparisons);
    EXPECT_GT(verified.Total(), stopped.Total());
}

// Both halves of what the floor does and does not pay for, at k == 1 with
// BUILD, where the verification pass is a single sweep and so leaves the least
// over-pricing to absorb a mistake. The floor covers the init passes -- it
// prices k of them, and BUILD really makes k, the global-medoid pass
// included. What it leaves out is the O(n * k) row bookkeeping around those
// passes: BUILD refreshes its nearest-distance table once per step. That
// remainder is deliberately unpriced, so it is pinned at its exact size rather
// than left to drift. An explicit run from the medoid BUILD picks shares
// everything else -- the cache fill, the scan, the verification -- so the
// difference between the two is BUILD's initializer alone.
TEST(KMedoidsStreamingTest, ABuildFloorCoversItsInitPassesButNotItsRowBookkeeping) {
    const size_t n = 50;
    const size_t k = 1;
    CountingComparison built(n, GateFacts());
    KMedoidsOptions options;
    options.n_clusters = k;
    options.init = KMedoidsInit::Build;
    options.max_comparisons =
        detail::unavoidable_comparisons(n, k, KMedoidsInit::Build);
    const KMedoidsResult from_build = k_medoids_cluster(built, options);
    EXPECT_TRUE(from_build.Converged());
    // Covered, where an init priced at k - 1 passes left it 48 over.
    EXPECT_LE(built.Count(), options.max_comparisons);

    CountingComparison explicit_start(n, GateFacts());
    options.init = KMedoidsInit::Explicit;
    options.initial_medoids = from_build.Medoids();
    options.max_comparisons =
        detail::unavoidable_comparisons(n, k, KMedoidsInit::Explicit);
    const KMedoidsResult from_explicit = k_medoids_cluster(explicit_start, options);
    EXPECT_TRUE(from_explicit.Converged());

    // The global-medoid pass is the one sweep the formula prices for BUILD;
    // the nearest-table fill, one row with the diagonal answered free, is
    // the unpriced remainder.
    const size_t init_priced = detail::setup_comparisons(n, k, KMedoidsInit::Build) -
                               detail::setup_comparisons(n, k, KMedoidsInit::Explicit);
    EXPECT_EQ(init_priced, detail::sweep_comparisons(n));
    EXPECT_EQ(built.Count() - explicit_start.Count() - init_priced, n - 1);
}

// The ledger on the path it actually has to hold on. Every other counting
// test here scores zero for every pair, which converges without accepting a
// single swap, so the accepted-swap branch -- the one that refreshes a medoid
// column, rebuilds the assignment cache and comes round for another sweep --
// has never had its spend checked. On a line fixture the run accepts two
// swaps before it verifies, and the spend stays inside the limit at every
// budget from the floor up.
TEST(KMedoidsStreamingTest, AnAcceptedSwapRunStaysWithinEveryBudget) {
    const size_t n = 40;
    const size_t k = 3;
    const size_t floor =
        detail::unavoidable_comparisons(n, k, KMedoidsInit::FarthestFirst);
    const size_t sweep = detail::sweep_comparisons(n);

    size_t swapping_runs = 0;
    size_t stopped_after_swapping = 0;
    size_t converged_runs = 0;
    for (size_t passes = 0; passes <= 8; ++passes) {
        SCOPED_TRACE(testing::Message() << "extra passes=" << passes);
        // Throws on any i >= j read, so the whole sweep is also the
        // orientation proof on a multi-iteration run.
        PairCountingComparison comparison(n, Line(n));
        KMedoidsOptions options;
        options.n_clusters = k;
        options.init = KMedoidsInit::FarthestFirst;
        options.max_comparisons = floor + passes * sweep;

        const KMedoidsResult result = k_medoids_cluster(comparison, options);
        EXPECT_LE(comparison.Total(), options.max_comparisons);
        if (result.NumIterations() > 0) {
            ++swapping_runs;
            if (!result.Converged()) {
                ++stopped_after_swapping;
            }
        }
        if (result.Converged()) {
            ++converged_runs;
        }
    }

    // Without these the assertions above could all be covering runs that
    // stopped at the floor, which is what the zero-distance tests already
    // cover. The middle count is the case this test exists for: swaps were
    // accepted and the budget then stopped the run anyway.
    EXPECT_GT(swapping_runs, 0u);
    EXPECT_GT(stopped_after_swapping, 0u);
    EXPECT_GT(converged_runs, 0u);
}

TEST(KMedoidsStreamingTest, RefusesAnUnrepeatableComparison) {
    NamedRocsComparison rocs(6, Line(6));
    KMedoidsOptions options;
    options.n_clusters = 2;
    EXPECT_THROW(k_medoids_cluster(rocs, options), ComparisonError);
    // Refused on its missing IsRepeatable() declaration, before any pair is
    // scored.
    EXPECT_EQ(rocs.Total(), 0u);
}

TEST(KMedoidsStreamingTest, RefusesAnExplicitMedoidOutsideTheItems) {
    PairCountingComparison comparison(6, Line(6));
    KMedoidsOptions options;
    options.n_clusters = 2;
    options.init = KMedoidsInit::Explicit;
    options.initial_medoids = {0, 99};
    EXPECT_THROW(k_medoids_cluster(comparison, options), std::out_of_range);
}
