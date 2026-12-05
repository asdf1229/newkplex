#pragma once

#include "graph.hpp"

#include <cstdint>
#include <utility>
#include <vector>

namespace unified {

class LocalGraph {
public:
    explicit LocalGraph(Graph graph) : sparse_(std::move(graph))
    {
        const auto count = vertex_count();
        if (count == 0 || count > matrix_vertex_limit) return;

        words_ = (count + word_bits - 1) / word_bits;
        matrix_.resize(count * words_);
        for (std::size_t u = 0; u < count; ++u) {
            auto* row = matrix_.data() + u * words_;
            for (int v : neighbors(static_cast<int>(u))) {
                const auto index = static_cast<std::size_t>(v);
                row[index / word_bits] |= Word{1} << (index % word_bits);
            }
        }
    }

    [[nodiscard]] std::size_t vertex_count() const noexcept { return sparse_.vertex_count(); }
    [[nodiscard]] const VertexList& neighbors(int vertex) const noexcept { return sparse_.neighbors(vertex); }
    [[nodiscard]] std::size_t degree(int vertex) const noexcept { return sparse_.degree(vertex); }

    [[nodiscard]] bool has_edge(int u, int v) const noexcept
    {
        if (matrix_.empty()) return sparse_.has_edge(u, v);
        const auto index = static_cast<std::size_t>(v);
        const auto* row = matrix_.data() + static_cast<std::size_t>(u) * words_;
        return (row[index / word_bits] & (Word{1} << (index % word_bits))) != 0;
    }

private:
    using Word = std::uint64_t;
    static constexpr std::size_t word_bits = 64;
    static constexpr std::size_t matrix_vertex_limit = 10'000;

    Graph sparse_;
    std::vector<Word> matrix_;
    std::size_t words_ = 0;
};

} // namespace unified
