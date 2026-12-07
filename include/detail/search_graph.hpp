#pragma once

#include "graph.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace unified {

class SearchGraph {
    struct Span {
        std::size_t first, last, degree;
    };

public:
    using Word = std::uint64_t;
    static constexpr std::size_t word_bits = 64;

    class Workspace {
        friend class SearchGraph;
        std::vector<Word> rows_;
        std::vector<Span> spans_;
    };

    // The workspace is reused after this graph's search is complete.
    SearchGraph(Graph graph, Workspace& workspace)
        : vertex_count_(graph.vertex_count()),
          word_count_(vertex_count_ <= packed_vertex_limit ? (vertex_count_ + word_bits - 1) / word_bits : 0),
          packed_(workspace)
    {
        if (!word_count_) {
            sparse_ = std::move(graph);
            return;
        }

        workspace.rows_.assign(vertex_count_ * word_count_, 0);
        workspace.spans_.resize(vertex_count_);
        for (std::size_t u = 0; u < vertex_count_; ++u) {
            const auto& neighbors = graph.neighbors(static_cast<int>(u));
            if (neighbors.empty()) {
                workspace.spans_[u] = {0, 0, 0};
                continue;
            }
            workspace.spans_[u] = {wordIndex(neighbors.front()), wordIndex(neighbors.back()) + 1, neighbors.size()};
            Word* row = workspace.rows_.data() + u * word_count_;
            for (int v : neighbors) row[wordIndex(v)] |= vertexBit(v);
        }
    }

    [[nodiscard]] std::size_t vertex_count() const noexcept { return vertex_count_; }
    [[nodiscard]] std::size_t word_count() const noexcept { return word_count_; }
    [[nodiscard]] std::size_t degree(int u) const noexcept
    {
        return word_count_ ? packed_.spans_[u].degree : sparse_.degree(u);
    }

    static constexpr std::size_t wordIndex(int v) noexcept
    {
        return static_cast<std::size_t>(v) / word_bits;
    }

    static constexpr Word vertexBit(int v) noexcept
    {
        return Word{1} << (static_cast<std::size_t>(v) % word_bits);
    }

    template<class F>
    void eachNeighbor(int u, F visit) const
    {
        if (!word_count_) {
            for (int v : sparse_.neighbors(u)) visit(v);
            return;
        }

        const auto& span = packed_.spans_[u];
        const Word* row = packedRow(u);
        for (std::size_t i = span.first; i < span.last; ++i) {
            for (Word bits = row[i]; bits; bits &= bits - 1) {
                visit(static_cast<int>(i * word_bits + __builtin_ctzll(bits)));
            }
        }
    }

    void splitNeighbors(int u, std::vector<Word>& neighbors, std::vector<Word>& nonneighbors) const
    {
        const Word* row = packedRow(u);
        for (std::size_t i = 0; i < word_count_; ++i) {
            const Word candidates = neighbors[i];
            neighbors[i] = candidates & row[i];
            nonneighbors[i] = candidates & ~row[i];
        }
    }

#if defined(__linux__) && defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
    // Select hardware POPCNT when available without requiring it in the executable.
    __attribute__((target_clones("default", "popcnt")))
#endif
    [[nodiscard]] std::pair<int, int> countNeighbors(int u, const std::vector<Word>& p,
                                                    const std::vector<Word>& q) const
    {
        const auto& span = packed_.spans_[u];
        const Word* row = packedRow(u);
        int degree_p = 0, degree_q = 0;
        if (p.empty()) {
            for (std::size_t i = span.first; i < span.last; ++i)
                degree_q += __builtin_popcountll(row[i] & q[i]);
            return {0, degree_q};
        }
        for (std::size_t i = span.first; i < span.last; ++i) {
            degree_p += __builtin_popcountll(row[i] & p[i]);
            degree_q += __builtin_popcountll(row[i] & q[i]);
        }
        return {degree_p, degree_q};
    }

private:
    // The packed rows occupy at most about 12 MiB.
    static constexpr std::size_t packed_vertex_limit = 10'000;
    const std::size_t vertex_count_, word_count_;
    const Workspace& packed_;
    Graph sparse_{Graph::AdjacencyLists{}};

    const Word* packedRow(int u) const noexcept
    {
        return packed_.rows_.data() + static_cast<std::size_t>(u) * word_count_;
    }
};

} // namespace unified
