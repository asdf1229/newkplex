#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <string>
#include <utility>
#include <vector>

namespace unified {

using ui = std::uint32_t;  // Vertex ID.
using ept = std::uint32_t; // Adjacency entry position.

class Graph {
    friend class CoreTrussGraph;

public:
    struct Neighbors {
        const ui* first;
        const ui* last;

        const ui* begin() const noexcept { return first; }
        const ui* end() const noexcept { return last; }
        bool empty() const noexcept { return first == last; }
        std::size_t size() const noexcept { return empty() ? 0 : last - first; }
    };

    Graph() = default;
    Graph(std::vector<ept> offsets, std::vector<ui> adjacency) noexcept
        : offsets_(std::move(offsets)), adjacency_(std::move(adjacency)) {}
    explicit Graph(const std::vector<std::vector<ui>>& rows);

    std::size_t vertex_count() const noexcept { return offsets_.empty() ? 0 : offsets_.size() - 1; }
    std::size_t degree(ui u) const noexcept { return offsets_[u + 1] - offsets_[u]; }

    Neighbors neighbors(ui u) const noexcept
    {
        const ui* data = adjacency_.data();
        return {data + offsets_[u], data + offsets_[u + 1]};
    }

    bool has_edge(ui u, ui v) const noexcept
    {
        const auto row = neighbors(u);
        return !row.empty() && std::binary_search(row.begin(), row.end(), v);
    }

    // Kept vertices are renumbered in input order. Removed vertices map to -1.
    void compact(const std::vector<int>& new_id);

private:
    std::vector<ept> offsets_; // Start of each CSR row, followed by the total entry count.
    std::vector<ui> adjacency_; // Neighbor IDs, sorted within each vertex's row.
};

// DIMACS vertex IDs are converted to zero-based IDs.
Graph read_dimacs(std::istream& input);
Graph read_binary(const std::string& path);
bool verify_kplex(const Graph& graph, int k, const std::vector<ui>& vertices);
bool verify_binary_kplex(const std::string& path, int k, const std::vector<ui>& vertices);

} // namespace unified
