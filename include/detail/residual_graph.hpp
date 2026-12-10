#pragma once

#include "core_truss_graph.hpp"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>

namespace unified {

class ResidualGraph {
public:
    explicit ResidualGraph(Graph graph) : graph_(std::move(graph)) {}

    int count() const { return graph_.count(); }
    std::size_t arcCount() const { return graph_.arcCount(); }

    template<class F>
    void eachNeighbor(int u, F visit) const { graph_.eachNeighbor(u, visit); }

    void stabilize(int lb, int k, const std::vector<int>& rank)
    {
        const int min_degree = std::max(0, lb + 1 - k);
        const int min_support = static_cast<int>(std::max(0LL, lb + 1LL - 2LL * k));
        graph_.reduce(min_degree, min_support, rank);
    }
    std::vector<int> rebuild() { return graph_.rebuild(); }
    std::uint64_t binaryIntersectionCount() const { return graph_.binaryIntersectionCount(); }

    struct RootHopWorkspace {
        explicit RootHopWorkspace(std::size_t vertex_count) : common_neighbor_count(vertex_count) {}

        std::vector<ui> vertices;
        std::vector<int> common_neighbor_count;
    };

    std::vector<ui>& rootedVertices(int root, const std::vector<int>& rank, std::size_t target,
                                     int k, RootHopWorkspace& work) const;

private:
    CoreTrussGraph graph_;
};

inline std::vector<ui>& ResidualGraph::rootedVertices(int root, const std::vector<int>& rank,
                                                      std::size_t target, int k, RootHopWorkspace& work) const
{
    assert(static_cast<long long>(target) >= 2LL * k - 1);
    const int root_rank = rank[root];
    const auto min_degree = target - static_cast<std::size_t>(k);
    auto& vertices = work.vertices;
    vertices.assign(1, root);
    eachNeighbor(root, [&](int v) {
        if (rank[v] > root_rank) vertices.push_back(v);
    });
    if (vertices.size() - 1 < min_degree) {
        vertices.clear();
        return vertices;
    }

    auto& counts = work.common_neighbor_count;
    const auto first_hop_end = vertices.size();
    // Start first-hop counts at one to distinguish them from unseen vertices.
    for (std::size_t i = 1; i < first_hop_end; ++i) counts[vertices[i]] = 1;

    // Count common neighbors in the live suffix during the two-hop scan.
    for (std::size_t i = 1; i < first_hop_end; ++i) {
        eachNeighbor(vertices[i], [&](int v) {
            if (rank[v] > root_rank && counts[v]++ == 0) vertices.push_back(v);
        });
    }

    const int min_adjacent_support = static_cast<int>(min_degree) - k;
    const int min_nonadjacent_support = min_adjacent_support + 2;
    std::size_t kept = 1;
    for (std::size_t i = 1; i < first_hop_end; ++i) {
        const int v = vertices[i];
        const int support = std::exchange(counts[v], 0) - 1;
        if (support >= min_adjacent_support) vertices[kept++] = v;
    }
    const auto kept_first_hop = kept - 1;
    for (std::size_t i = first_hop_end; i < vertices.size(); ++i) {
        const int v = vertices[i];
        const int support = std::exchange(counts[v], 0);
        if (support >= min_nonadjacent_support) vertices[kept++] = v;
    }

    vertices.resize(kept_first_hop < min_degree ? 0 : kept);
    return vertices;
}

} // namespace unified
