#pragma once

#include <algorithm>
#include <cstddef>
#include <iosfwd>
#include <string>
#include <utility>
#include <vector>

namespace unified {

using VertexList = std::vector<int>;

class Graph {
public:
    using AdjacencyLists = std::vector<std::vector<int>>;

    // Adjacency lists must be sorted by vertex ID.
    explicit Graph(AdjacencyLists adjacency) noexcept : adjacency_(std::move(adjacency)) {}

    [[nodiscard]] std::size_t vertex_count() const noexcept { return adjacency_.size(); }

    [[nodiscard]] const std::vector<int>& neighbors(int vertex) const noexcept {
        return adjacency_[static_cast<std::size_t>(vertex)];
    }

    [[nodiscard]] std::size_t degree(int vertex) const noexcept { return neighbors(vertex).size(); }

    [[nodiscard]] bool has_edge(int u, int v) const noexcept {
        const auto& adjacent = neighbors(u);
        return std::binary_search(adjacent.begin(), adjacent.end(), v);
    }

private:
    AdjacencyLists adjacency_;
};

// DIMACS vertex IDs are converted to zero-based IDs.
Graph read_dimacs(std::istream& input);
Graph read_binary(const std::string& path);
bool verify_kplex(const Graph& graph, int k, const VertexList& vertices);

} // namespace unified
