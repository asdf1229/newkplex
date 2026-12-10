#pragma once

#include "matrix_graph.hpp"
#include "graph.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

namespace unified {
namespace {

class TargetDomainWorkspace {
public:
    [[nodiscard]] std::optional<std::size_t> reduce(const MatrixGraph& graph, const std::vector<ui>& S,
                                                   std::vector<ui>& C, int k, std::size_t target)
    {
        // The caller handles terminal states before asking for a branch.
        assert(S.size() < target && target - S.size() <= C.size());
        const int need = static_cast<int>(target - S.size());
        if (!reduceCandidates(graph, S, C, k, need)) return std::nullopt;
        return branchCandidateIndex(C, need);
    }

private:
    bool reduceCandidates(const MatrixGraph& graph, const std::vector<ui>& S, std::vector<ui>& C,
                          int k, int need)
    {
        startNode(graph.vertex_count());
        const int initial_slack = k - 1 - static_cast<int>(S.size());
        for (int u : C) vertices_[u] = {generation_ | q_side, initial_slack, 0, 0};
        for (int u : S) vertices_[u] = {generation_ | selected_side, initial_slack + 1, 0, 0};
        for (int u : S) {
            int neighbors_in_candidates = 0;
            graph.eachNeighbor(u, [&](int v) {
                auto& state = vertices_[v];
                if (!active(state)) return;
                ++state.slack;
                neighbors_in_candidates += side(state) == q_side;
            });
            vertices_[u].degree_q = neighbors_in_candidates;
        }
        for (int u : S) if (vertices_[u].slack < 0) return false;

        if (S.size() >= static_cast<std::size_t>(k)) {
            screenCandidates(graph, S, C);
            if (C.size() < static_cast<std::size_t>(need)) return false;
        }

        const int candidate_count = static_cast<int>(C.size());
        int pivot = -1;
        int count_p = 0;
        for (int u : S) {
            const auto& state = vertices_[u];
            if (state.slack == 0 || (pivot >= 0 && state.slack > vertices_[pivot].slack)) continue;
            const int nonneighbors = candidate_count - state.degree_q;
            if (nonneighbors <= state.slack || nonneighbors == candidate_count) continue;
            if (pivot < 0 || state.slack < vertices_[pivot].slack || nonneighbors > count_p) {
                pivot = u;
                count_p = nonneighbors;
            }
        }
        const int cap_p = pivot >= 0 ? vertices_[pivot].slack : 0;
        const int low = std::max(0, need - (candidate_count - count_p));
        const int high = std::min(need, cap_p);
        if (low > high) return false;

        partitionCandidates(graph, C, pivot);
        if (pivot >= 0) {
            for (int u : S) initializeDegrees(graph, u);
        }
        quota_low_ = low;
        const auto width = static_cast<std::size_t>(high - low) + 1;
        domain_.assign(width, 1);
        events_p_.resize(width + 1);
        events_q_.resize(width + 1);
        prefix_.resize(width + 1);
        prefix_[0] = 0;
        if (intervals_.size() < C.size()) intervals_.resize(C.size());

        bool first_round = true;
        while (true) {
            int mandatory_low = low, mandatory_high = high;
            for (int u : S) {
                const auto [first, last] = support(vertices_[u], need, low, high);
                mandatory_low = std::max(mandatory_low, first);
                mandatory_high = std::min(mandatory_high, last);
                if (mandatory_low > mandatory_high) return false;
            }

            std::fill(events_p_.begin(), events_p_.end(), 0);
            std::fill(events_q_.begin(), events_q_.end(), 0);
            for (std::size_t i = 0; i < C.size(); ++i) {
                const int u = C[i];
                const auto& state = vertices_[u];
                if (first_round && state.slack >= 0) initializeDegrees(graph, u);
                const auto [first, last] = intervals_[i] = support(state, need, low, high);
                if (first > last) continue;
                auto& events = side(state) == p_side ? events_p_ : events_q_;
                ++events[first - low];
                --events[static_cast<std::size_t>(last - low) + 1];
            }
            first_round = false;

            int available_p = 0, available_q = 0;
            for (std::size_t i = 0; i < width; ++i) {
                available_p += events_p_[i];
                available_q += events_q_[i];
                const int quota_p = low + static_cast<int>(i);
                const bool valid = quota_p >= mandatory_low && quota_p <= mandatory_high &&
                                   available_p >= quota_p && available_q >= need - quota_p;
                domain_[i] = domain_[i] && valid;
                prefix_[i + 1] = prefix_[i] + domain_[i];
            }
            if (prefix_.back() == 0) return false;

            removeUnsupported(C);
            if (removed_.empty()) {
                if (!pruneJointQuotas(graph, S, C, pivot, need)) return true;
                if (prefix_.back() == 0) return false;
                removeUnsupported(C);
                if (removed_.empty()) return true;
            }
            if (C.size() < static_cast<std::size_t>(need)) return false;

            for (int u : removed_) {
                const bool from_p = side(vertices_[u]) == p_side;
                graph.eachNeighbor(u, [&](int v) {
                    auto& state = vertices_[v];
                    if (!active(state)) return;
                    if (from_p) --state.degree_p;
                    else --state.degree_q;
                });
            }
        }
    }

    // Compare the surviving quotas of the include and exclude branches.
    std::size_t branchCandidateIndex(const std::vector<ui>& C, int need)
    {
        saturated_p_.resize(prefix_.size());
        saturated_q_.resize(prefix_.size());
        saturated_p_[0] = saturated_q_[0] = 0;
        int available_p = 0, available_q = 0;
        for (std::size_t i = 0; i < domain_.size(); ++i) {
            available_p += events_p_[i];
            available_q += events_q_[i];
            const int p = quota_low_ + static_cast<int>(i);
            const int q = need - p;
            saturated_p_[i + 1] = saturated_p_[i] + (domain_[i] && p > 0 && p == available_p);
            saturated_q_[i + 1] = saturated_q_[i] + (domain_[i] && q > 0 && q == available_q);
        }

        const auto score = [&](std::size_t i) {
            const int u = C[i];
            const auto& saturated = side(vertices_[u]) == p_side ? saturated_p_ : saturated_q_;
            const auto [first, last] = intervals_[i];
            const auto lo = static_cast<std::size_t>(first - quota_low_);
            const auto hi = static_cast<std::size_t>(last - quota_low_) + 1;
            const int include = prefix_[hi] - prefix_[lo];
            const int exclude = prefix_.back() - (saturated[hi] - saturated[lo]);
            return std::tuple{std::max(include, exclude), 1LL * include + exclude, slack(u), candidateDegree(u)};
        };
        auto best_index = C.size() - 1;
        auto best_score = score(best_index);
        for (std::size_t i = best_index; i > 0;) {
            const auto current = score(--i);
            if (current < best_score) {
                best_index = i;
                best_score = current;
            }
        }
        return best_index;
    }

    static constexpr std::uint32_t side_mask = 3;
    static constexpr std::uint32_t generation_step = side_mask + 1;
    static constexpr std::uint32_t selected_side = 1, p_side = 2, q_side = 3;

    struct VertexState {
        std::uint32_t tag = 0;
        int slack = 0;
        int degree_p = 0;
        int degree_q = 0;
    };

    std::uint32_t generation_ = 0;
    std::vector<VertexState> vertices_;
    std::vector<unsigned char> domain_;
    std::vector<int> events_p_, events_q_, prefix_, saturated_p_, saturated_q_;
    int quota_low_ = 0;
    std::vector<std::pair<int, int>> intervals_;
    std::vector<ui> removed_;
    std::vector<MatrixGraph::Word> p_mask_, q_mask_;

    int slack(int u) const { return vertices_[u].slack; }
    int candidateDegree(int u) const { return vertices_[u].degree_p + vertices_[u].degree_q; }

    void removeUnsupported(std::vector<ui>& C)
    {
        removed_.clear();
        std::size_t kept = 0;
        for (std::size_t i = 0; i < C.size(); ++i) {
            const auto [first, last] = intervals_[i];
            const int u = C[i];
            if (first <= last && prefix_[static_cast<std::size_t>(last - quota_low_) + 1] >
                                 prefix_[first - quota_low_]) {
                C[kept++] = u;
            } else {
                vertices_[u].tag &= side_mask;
                removed_.push_back(u);
            }
        }
        C.resize(kept);
    }

    static long long minimumMissCost(const std::array<int, 3>& counts, int quota)
    {
        const int paid = std::max(0, quota - counts[0]);
        return 1LL * paid + std::max(0, paid - counts[1]);
    }

    bool pruneJointQuotas(const MatrixGraph& graph, const std::vector<ui>& S,
                          const std::vector<ui>& C, int pivot, int need)
    {
        int first = -1, second = -1;
        const auto rank = [&](int u) { return std::pair{slack(u), candidateDegree(u)}; };
        for (int u : S) {
            if (u == pivot || candidateDegree(u) == static_cast<int>(C.size())) continue;
            if (first < 0 || rank(u) < rank(first)) {
                second = first;
                first = u;
            } else if (second < 0 || rank(u) < rank(second)) {
                second = u;
            }
        }
        if (second < 0) return false;

        // A candidate spends zero, one or two units of the two selected vertices' combined budget.
        std::array<int, 3> miss_p{}, miss_q{};
        for (int u : C) {
            const int cost = !graph.adjacent(u, first) + !graph.adjacent(u, second);
            auto& counts = side(vertices_[u]) == p_side ? miss_p : miss_q;
            ++counts[cost];
        }

        bool changed = false;
        const long long budget = 1LL * slack(first) + slack(second);
        for (std::size_t i = 0; i < domain_.size(); ++i) {
            const int p = quota_low_ + static_cast<int>(i);
            if (domain_[i] && minimumMissCost(miss_p, p) + minimumMissCost(miss_q, need - p) > budget) {
                domain_[i] = 0;
                changed = true;
            }
            prefix_[i + 1] = prefix_[i] + domain_[i];
        }
        return changed;
    }

    void startNode(std::size_t vertex_count)
    {
        if (vertices_.size() < vertex_count) vertices_.resize(vertex_count);
        generation_ += generation_step;
        if (generation_ == 0) {
            for (auto& state : vertices_) state.tag = 0;
            generation_ = generation_step;
        }
    }

    bool active(const VertexState& state) const { return (state.tag & ~side_mask) == generation_; }
    static std::uint32_t side(const VertexState& state) { return state.tag & side_mask; }

    void partitionCandidates(const MatrixGraph& graph, const std::vector<ui>& C, int pivot)
    {
        const auto words = graph.word_count();
        // These masks initialize the degrees. Later rounds update the degrees directly.
        q_mask_.assign(words, 0);
        for (int u : C) q_mask_[MatrixGraph::wordIndex(u)] |= MatrixGraph::vertexBit(u);
        if (pivot < 0) {
            p_mask_.clear();
            return;
        }
        p_mask_.resize(words);
        graph.splitNeighbors(pivot, q_mask_.data(), p_mask_.data());
        for (int u : C) {
            if (p_mask_[MatrixGraph::wordIndex(u)] & MatrixGraph::vertexBit(u))
                vertices_[u].tag = generation_ | p_side;
        }
    }

    void screenCandidates(const MatrixGraph& graph, const std::vector<ui>& S, std::vector<ui>& C)
    {
        const auto candidate_tag = generation_ | q_side;
        const auto selected_tag = generation_ | selected_side;
        int saturated = 0;
        for (int u : S) {
            if (vertices_[u].slack != 0) continue;
            ++saturated;
            graph.eachNeighbor(u, [&](int v) {
                auto& state = vertices_[v];
                // Use the as-yet unused P-side degree until each surviving row is initialized.
                if (state.tag == candidate_tag) ++state.degree_p;
            });
        }

        removed_.clear();
        std::size_t kept = 0, remove_work = 0;
        for (int u : C) {
            auto& state = vertices_[u];
            if (state.slack >= 0 && state.degree_p == saturated) {
                C[kept++] = u;
            } else {
                state.tag &= side_mask;
                removed_.push_back(u);
                remove_work += graph.degree(u);
            }
        }
        if (removed_.empty()) return;
        C.resize(kept);

        std::size_t rebuild_work = 0;
        for (int u : S) rebuild_work += graph.degree(u);
        if (remove_work <= rebuild_work) {
            for (int u : removed_) {
                graph.eachNeighbor(u, [&](int v) {
                    if (vertices_[v].tag == selected_tag) --vertices_[v].degree_q;
                });
            }
        } else {
            for (int u : S) vertices_[u].degree_q = countTaggedCandidateNeighbors(graph, u);
        }
    }

    int countTaggedCandidateNeighbors(const MatrixGraph& graph, int u) const
    {
        int degree = 0;
        graph.eachNeighbor(u, [&](int v) {
            degree += vertices_[v].tag == (generation_ | q_side);
        });
        return degree;
    }

    void initializeDegrees(const MatrixGraph& graph, int u)
    {
        const auto* p = p_mask_.empty() ? nullptr : p_mask_.data();
        const auto [degree_p, degree_q] = graph.countNeighbors(u, p, q_mask_.data());
        vertices_[u].degree_p = degree_p;
        vertices_[u].degree_q = degree_q;
    }

    static std::pair<int, int> support(const VertexState& state, int need, int low, int high)
    {
        if (state.slack < 0) return {1, 0};
        const int own_p = side(state) == p_side;
        const int own_q = side(state) == q_side;
        if (need - own_p - own_q - state.slack > state.degree_p + state.degree_q) return {1, 0};
        const auto first = std::max<long long>(std::max(low, own_p),
                                               1LL * need - own_q - state.degree_q - state.slack);
        const auto last = std::min<long long>(std::min(high, need - own_q),
                                              1LL * own_p + state.degree_p + state.slack);
        return {static_cast<int>(first), static_cast<int>(last)};
    }
};

} // namespace
} // namespace unified
