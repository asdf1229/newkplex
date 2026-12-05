#pragma once

#include "graph.hpp"

#include <chrono>
#include <cstdint>

namespace unified {

struct BnbStats {
    std::uint64_t nodes = 0;
    std::chrono::nanoseconds reduction{}, branching{}, backtracking{};
};

struct Stats {
    int degen_lb = 0, ego_lb = 0, global_ub = 0;
    std::uint64_t anchors = 0, two_hop = 0, full_residual = 0;
    std::uint64_t bnb_calls = 0;
    std::chrono::nanoseconds solve_time{}, preprocess_time{}, ctcp_time{};
    std::chrono::nanoseconds two_hop_time{}, full_residual_time{}, bnb_time{};
    BnbStats bnb;
};

struct Result {
    VertexList best;  // 输入图编号，从 0 开始。
    Stats stats;
};

Result solve(const Graph& graph, int k);

} // namespace unified
