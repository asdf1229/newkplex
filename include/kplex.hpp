#pragma once

#include "graph.hpp"

#include <chrono>
#include <cstdint>

namespace unified {

struct BnbStats {
    std::uint64_t nodes = 0;
    std::chrono::nanoseconds reduction{}, branching{}, backtracking{};
};

struct PreprocessStats {
    std::chrono::nanoseconds max_degree{}, core{}, core_rebuild{}, degeneracy{}, one_hop{};
    std::chrono::nanoseconds ctcp_first{}, rebuild_first{}, heuristic_two_hop{}, ctcp_second{}, rebuild_second{};
    std::chrono::nanoseconds ctcp_third{}, rebuild_third{};
    int initial_lb = 0, two_hop_lb = 0;
    int core_vertices = 0, first_ctcp_vertices = 0, second_ctcp_vertices = 0, third_ctcp_vertices = 0;
    std::uint64_t one_hop_candidates = 0, one_hop_subgraphs = 0, two_hop_candidates = 0, two_hop_subgraphs = 0;
    std::uint64_t ctcp_binary_intersections = 0;
};

struct Stats {
    int degen_lb = 0, ego_lb = 0, global_ub = 0;
    std::uint64_t anchors = 0;
    std::uint64_t bnb_calls = 0;
    std::chrono::nanoseconds solve_time{}, preprocess_time{}, ctcp_time{};
    std::chrono::nanoseconds two_hop_time{}, bnb_time{};
    PreprocessStats prep;
    BnbStats bnb;
};

struct Result {
    std::vector<ui> best;  // Zero-based vertex IDs in the input graph.
    Stats stats;
    bool meets_threshold = false;  // The witness reaches the exact search threshold of 2k - 1.
};

// On successful return, graph is empty and the result uses its original vertex IDs.
Result solve(Graph& graph, int k);

} // namespace unified
