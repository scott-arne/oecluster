/**
 * @file diversity_test_support.h
 * @brief Fixtures shared by the maxmin_select and circles tests.
 */

#ifndef OECLUSTER_TESTS_CPP_DIVERSITY_TEST_SUPPORT_H
#define OECLUSTER_TESTS_CPP_DIVERSITY_TEST_SUPPORT_H

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "oecluster/GateFacts.h"
#include "oecluster/PairwiseComparison.h"
#include "oecluster/StorageBackend.h"

namespace diversity_test {

// The condensed upper triangle of distance(i, j) for i < j, in the order
// StorageBackend::Data() lays it out.
inline std::vector<double> Condensed(
    size_t n, const std::function<double(size_t, size_t)>& distance) {
    std::vector<double> condensed;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            condensed.push_back(distance(i, j));
        }
    }
    return condensed;
}

inline OECluster::DenseStorage MakeStorage(size_t n,
                                           const std::vector<double>& condensed) {
    OECluster::DenseStorage storage(n);
    size_t k = 0;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            storage.Set(i, j, condensed[k++]);
        }
    }
    return storage;
}

// Items on a line at their own index, d(i, j) = j - i. Integer distances keep
// every comparison, sum and pick distance exact.
inline std::vector<double> Line(size_t n) {
    return Condensed(n, [](size_t i, size_t j) {
        return static_cast<double>(j - i);
    });
}

// Items at arbitrary positions on a line, d(i, j) = |x_i - x_j|.
inline std::vector<double> Positions(const std::vector<double>& x) {
    return Condensed(x.size(), [&](size_t i, size_t j) {
        return std::abs(x[i] - x[j]);
    });
}

// A deterministic non-metric fixture with plenty of ties: integer distances in
// [1, 6], so brute-force oracles exercise the smallest-index rule often.
inline std::vector<double> Scrambled(size_t n) {
    return Condensed(n, [](size_t i, size_t j) {
        return static_cast<double>((i * 7 + j * 13) % 6 + 1);
    });
}

// Scrambled's integer pattern scaled to sixths, so thresholds such as 2/6
// and 0.5 fall between levels and the neighbor counts tie often.
inline std::vector<double> ScrambledSixths(size_t n) {
    return Condensed(n, [](size_t i, size_t j) {
        return static_cast<double>((i * 7 + j * 13) % 6 + 1) / 6.0;
    });
}

// A second tie-heavy pattern whose rows differ in neighbor count, so Butina
// under reordering meets candidates that are already claimed and whose counts
// are stale.
inline std::vector<double> Hashed(size_t n) {
    return Condensed(n, [](size_t i, size_t j) {
        return static_cast<double>((i * 31 + j * 17 + i * j * 5) % 10) / 10.0 +
               0.05;
    });
}

// Seeded random distances on the levels 0, 1/levels, ..., 1: exact ties
// without a visible pattern.
inline std::vector<double> Quantized(size_t n, unsigned seed, int levels) {
    std::mt19937 generator(seed);
    std::uniform_int_distribution<int> level(0, levels);
    return Condensed(n, [&](size_t, size_t) {
        return static_cast<double>(level(generator)) / levels;
    });
}

/**
 * @brief A comparison over a fixed condensed table that enforces the lazy
 * path's reading contract.
 *
 * A reversed pair (i > j) always throws, which pins the Compare(min, max)
 * rule. A self-pair throws unless a self-distance is configured, in which case
 * it returns that value; a large one would change the Farthest seed if the
 * diagonal were ever read. Clones share a counter so a test can bound them.
 */
class TableComparison : public OECluster::PairwiseComparison {
public:
    TableComparison(size_t n, std::vector<double> condensed,
                    OECluster::GateFacts facts = OECluster::GateFacts(),
                    double self_distance = std::numeric_limits<double>::quiet_NaN())
        : n_(n),
          condensed_(std::make_shared<const std::vector<double>>(std::move(condensed))),
          facts_(facts),
          self_distance_(self_distance),
          clones_(std::make_shared<std::atomic<size_t>>(0)) {}

    double Compare(size_t i, size_t j) override {
        if (i == j) {
            if (std::isnan(self_distance_)) {
                throw std::logic_error("TableComparison read the diagonal at " +
                                       std::to_string(i));
            }
            return self_distance_;
        }
        if (i > j) {
            throw std::logic_error("TableComparison read the reversed pair (" +
                                   std::to_string(i) + ", " +
                                   std::to_string(j) + ")");
        }
        return (*condensed_)[n_ * i - i * (i + 1) / 2 + j - i - 1];
    }

    OECluster::GateFacts Facts() const override { return facts_; }

    std::unique_ptr<OECluster::PairwiseComparison> Clone() const override {
        clones_->fetch_add(1);
        return std::make_unique<TableComparison>(*this);
    }

    size_t Size() const override { return n_; }
    std::string ComparisonName() const override { return "table"; }
    // A fixed table, read the same way on every call and every clone: what
    // the comparison-built clustering paths require before they score.
    bool IsRepeatable() const override { return true; }

    size_t NumClones() const { return clones_->load(); }

private:
    size_t n_;
    std::shared_ptr<const std::vector<double>> condensed_;
    OECluster::GateFacts facts_;
    double self_distance_;
    std::shared_ptr<std::atomic<size_t>> clones_;
};

/**
 * @brief A comparison that counts how many times Compare is called.
 *
 * Used to prove that facts-based refusals happen before any pair is scored.
 */
class CountingComparison : public OECluster::PairwiseComparison {
public:
    CountingComparison(size_t n, OECluster::GateFacts facts)
        : n_(n), facts_(facts), count_(std::make_shared<std::atomic<size_t>>(0)) {}

    double Compare(size_t, size_t) override {
        count_->fetch_add(1);
        return 0.0;
    }

    OECluster::GateFacts Facts() const override { return facts_; }

    std::unique_ptr<OECluster::PairwiseComparison> Clone() const override {
        return std::make_unique<CountingComparison>(*this);
    }

    size_t Size() const override { return n_; }
    std::string ComparisonName() const override { return "counting"; }
    // Zero for every pair, whatever came before.
    bool IsRepeatable() const override { return true; }

    size_t Count() const { return count_->load(); }

private:
    size_t n_;
    OECluster::GateFacts facts_;
    std::shared_ptr<std::atomic<size_t>> count_;
};

/**
 * @brief A comparison that detects concurrent use of one instance, prototype
 * use, or clone sharing.
 *
 * Each instance has an atomic in-use guard; Compare records a violation if it
 * finds the guard already set. The prototype records a violation if its own
 * Compare is ever called. All instances share a violations counter and an
 * overlap witness. Compare spins (bounded) until at least two instances are
 * inside Compare at once, proving real concurrency.
 */
class IsolationComparison : public OECluster::PairwiseComparison {
public:
    explicit IsolationComparison(size_t n, const std::vector<double>& condensed)
        : n_(n),
          condensed_(std::make_shared<const std::vector<double>>(condensed)),
          is_prototype_(true),
          in_use_(std::make_shared<std::atomic<bool>>(false)),
          shared_state_(std::make_shared<SharedState>()) {}

    double Compare(size_t i, size_t j) override {
        if (is_prototype_) {
            shared_state_->violations.fetch_add(1);
        }

        bool already_in_use = in_use_->exchange(true);
        if (already_in_use) {
            shared_state_->violations.fetch_add(1);
        }

        // Wait until at least two instances are inside Compare concurrently.
        // Bounded spin to avoid deadlock. Only spin if overlap hasn't been
        // observed yet to avoid slowing down the entire test.
        shared_state_->active_count.fetch_add(1);
        if (!shared_state_->overlap_observed.load()) {
            const auto start = std::chrono::steady_clock::now();
            while (shared_state_->active_count.load() < 2) {
                auto elapsed = std::chrono::steady_clock::now() - start;
                if (elapsed > std::chrono::milliseconds(5)) {
                    break;
                }
                std::this_thread::yield();
            }
        }
        if (shared_state_->active_count.load() >= 2) {
            shared_state_->overlap_observed.store(true);
        }

        // Actually compute the distance.
        const size_t min_idx = std::min(i, j);
        const size_t max_idx = std::max(i, j);
        const double distance =
            (*condensed_)[n_ * min_idx - min_idx * (min_idx + 1) / 2 + max_idx - min_idx - 1];

        shared_state_->active_count.fetch_sub(1);
        in_use_->store(false);
        return distance;
    }

    OECluster::GateFacts Facts() const override { return OECluster::GateFacts(); }

    std::unique_ptr<OECluster::PairwiseComparison> Clone() const override {
        auto clone = std::make_unique<IsolationComparison>(*this);
        clone->is_prototype_ = false;
        clone->in_use_ = std::make_shared<std::atomic<bool>>(false);
        return clone;
    }

    size_t Size() const override { return n_; }
    std::string ComparisonName() const override { return "isolation"; }
    // The spin changes when a call returns, never what it returns.
    bool IsRepeatable() const override { return true; }

    size_t Violations() const { return shared_state_->violations.load(); }
    bool OverlapObserved() const { return shared_state_->overlap_observed.load(); }

private:
    struct SharedState {
        std::atomic<size_t> violations{0};
        std::atomic<size_t> active_count{0};
        std::atomic<bool> overlap_observed{false};
    };

    size_t n_;
    std::shared_ptr<const std::vector<double>> condensed_;
    bool is_prototype_;
    std::shared_ptr<std::atomic<bool>> in_use_;
    std::shared_ptr<SharedState> shared_state_;
};

// Storage whose Data() is null while pairs exist, which every diversity entry
// point must refuse rather than dereference.
class NullDataStorage : public OECluster::StorageBackend {
public:
    explicit NullDataStorage(size_t n) : n_(n) {}

    void Set(size_t, size_t, double) override {}
    double Get(size_t, size_t) const override { return 0.0; }
    size_t NumSamples() const override { return n_; }
    size_t NumPairs() const override { return n_ * (n_ - 1) / 2; }
    double* Data() override { return nullptr; }
    const double* Data() const override { return nullptr; }

private:
    size_t n_;
};

}  // namespace diversity_test

#endif  // OECLUSTER_TESTS_CPP_DIVERSITY_TEST_SUPPORT_H
