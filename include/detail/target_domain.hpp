#pragma once

#include "search_graph.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace unified {
namespace {

class TargetDomainWorkspace {
public:
    bool reduce(const SearchGraph& graph, const VertexList& selected, VertexList& candidates,
                int k, std::size_t target)
    {
        if (target < selected.size() || target - selected.size() > candidates.size()) return false;
        const int need = static_cast<int>(target - selected.size());

        startNode(graph.vertex_count());
        const int initial_slack = k - 1 - static_cast<int>(selected.size());
        for (int u : candidates) vertices_[u] = {generation_ | q_side, initial_slack, 0, 0};
        for (int u : selected) vertices_[u] = {generation_ | selected_side, initial_slack + 1, 0, 0};
        for (int u : selected) {
            int neighbors_in_candidates = 0;
            graph.eachNeighbor(u, [&](int v) {
                auto& state = vertices_[v];
                if (!active(state)) return;
                ++state.slack;
                neighbors_in_candidates += side(state) == q_side;
            });
            vertices_[u].degree_q = neighbors_in_candidates;
        }
        for (int u : selected) if (vertices_[u].slack < 0) return false;
        if (need == 0) return true;

        if (selected.size() >= static_cast<std::size_t>(k)) {
            screenCandidates(graph, selected, candidates);
            if (candidates.size() < static_cast<std::size_t>(need)) return false;
        }

        const int candidate_count = static_cast<int>(candidates.size());
        int pivot = -1;
        int count_p = 0;
        for (int u : selected) {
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

        partitionCandidates(graph, candidates, pivot);
        if (pivot >= 0) {
            for (int u : selected) initializeDegrees(graph, u);
        }
        const auto width = static_cast<std::size_t>(high - low) + 1;
        domain_.assign(width, 1);
        events_p_.resize(width + 1);
        events_q_.resize(width + 1);
        prefix_.resize(width + 1);
        prefix_[0] = 0;
        if (intervals_.size() < candidates.size()) intervals_.resize(candidates.size());

        bool first_round = true;
        while (true) {
            int mandatory_low = low, mandatory_high = high;
            for (int u : selected) {
                const auto [first, last] = support(vertices_[u], need, low, high);
                mandatory_low = std::max(mandatory_low, first);
                mandatory_high = std::min(mandatory_high, last);
                if (mandatory_low > mandatory_high) return false;
            }

            std::fill(events_p_.begin(), events_p_.end(), 0);
            std::fill(events_q_.begin(), events_q_.end(), 0);
            for (std::size_t i = 0; i < candidates.size(); ++i) {
                const int u = candidates[i];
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

            removed_.clear();
            std::size_t kept = 0;
            for (std::size_t i = 0; i < candidates.size(); ++i) {
                const auto [first, last] = intervals_[i];
                const int u = candidates[i];
                if (first <= last && prefix_[static_cast<std::size_t>(last - low) + 1] > prefix_[first - low]) {
                    candidates[kept++] = u;
                } else {
                    vertices_[u].tag &= side_mask;
                    removed_.push_back(u);
                }
            }
            if (removed_.empty()) return true;
            candidates.resize(kept);
            if (kept < static_cast<std::size_t>(need)) return false;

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

private:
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
    std::vector<int> events_p_, events_q_, prefix_;
    std::vector<std::pair<int, int>> intervals_;
    VertexList removed_;
    std::vector<SearchGraph::Word> p_mask_, q_mask_;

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

    void partitionCandidates(const SearchGraph& graph, const VertexList& candidates, int pivot)
    {
        if (const auto words = graph.word_count(); words != 0) {
            // These masks initialize the degrees. Later rounds update the degrees directly.
            q_mask_.assign(words, 0);
            for (int u : candidates) q_mask_[SearchGraph::wordIndex(u)] |= SearchGraph::vertexBit(u);
            if (pivot < 0) {
                p_mask_.clear();
                return;
            }
            p_mask_.resize(words);
            graph.splitNeighbors(pivot, q_mask_, p_mask_);
            for (int u : candidates) {
                if (p_mask_[SearchGraph::wordIndex(u)] & SearchGraph::vertexBit(u))
                    vertices_[u].tag = generation_ | p_side;
            }
            return;
        }

        if (pivot < 0) return;
        for (int u : candidates) vertices_[u].tag = generation_ | p_side;
        graph.eachNeighbor(pivot, [&](int v) {
            auto& state = vertices_[v];
            if (state.tag == (generation_ | p_side)) state.tag = generation_ | q_side;
        });
    }

    void screenCandidates(const SearchGraph& graph, const VertexList& selected, VertexList& candidates)
    {
        const auto candidate_tag = generation_ | q_side;
        const auto selected_tag = generation_ | selected_side;
        int saturated = 0;
        for (int u : selected) {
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
        for (int u : candidates) {
            auto& state = vertices_[u];
            if (state.slack >= 0 && state.degree_p == saturated) {
                candidates[kept++] = u;
            } else {
                state.tag &= side_mask;
                removed_.push_back(u);
                remove_work += graph.degree(u);
            }
        }
        if (removed_.empty()) return;
        candidates.resize(kept);

        std::size_t rebuild_work = 0;
        for (int u : selected) rebuild_work += graph.degree(u);
        if (remove_work <= rebuild_work) {
            for (int u : removed_) {
                graph.eachNeighbor(u, [&](int v) {
                    if (vertices_[v].tag == selected_tag) --vertices_[v].degree_q;
                });
            }
        } else {
            for (int u : selected) vertices_[u].degree_q = countTaggedNeighbors(graph, u).second;
        }
    }

    std::pair<int, int> countTaggedNeighbors(const SearchGraph& graph, int u) const
    {
        int degree_p = 0, degree_q = 0;
        graph.eachNeighbor(u, [&](int v) {
            const auto& state = vertices_[v];
            degree_p += state.tag == (generation_ | p_side);
            degree_q += state.tag == (generation_ | q_side);
        });
        return {degree_p, degree_q};
    }

    void initializeDegrees(const SearchGraph& graph, int u)
    {
        const auto [degree_p, degree_q] = graph.word_count() != 0
            ? graph.countNeighbors(u, p_mask_, q_mask_)
            : countTaggedNeighbors(graph, u);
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
