#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace unified {

class MatrixGraph {
public:
    using Word = std::uint64_t;
    static constexpr std::size_t word_bits = 64;

    class Workspace {
        friend class MatrixGraph;
        std::unique_ptr<Word[]> rows_;
        std::size_t capacity_ = 0;
        std::vector<std::size_t> degrees_;
    };

    // The workspace is reused after this graph's search is complete.
    template<class EachNeighbor>
    MatrixGraph(std::size_t vertices, Workspace& workspace, EachNeighbor each_neighbor)
        : vertex_count_(vertices),
          word_count_(vertices / word_bits + (vertices % word_bits != 0)),
          workspace_(workspace)
    {
        if (vertices == 0) return;
        if (vertices > std::numeric_limits<std::size_t>::max() / sizeof(Word) / word_count_)
            throw std::length_error("local adjacency matrix is too large");

        const std::size_t words = vertices * word_count_;
        if (words > workspace.capacity_) {
            workspace.rows_.reset(new Word[words]);
            workspace.capacity_ = words;
        }
        workspace.degrees_.resize(vertices);
        Word* rows = workspace.rows_.get();
        std::fill_n(rows, words, Word{0});

        for (int u = 0; u < static_cast<int>(vertices); ++u) {
            Word* row = rows + static_cast<std::size_t>(u) * word_count_;
            std::size_t degree = 0;
            each_neighbor(u, [&](int v) {
                row[wordIndex(v)] |= vertexBit(v);
                ++degree;
            });
            workspace.degrees_[u] = degree;
        }
    }

    [[nodiscard]] std::size_t vertex_count() const noexcept { return vertex_count_; }
    [[nodiscard]] std::size_t word_count() const noexcept { return word_count_; }
    [[nodiscard]] std::size_t degree(int u) const noexcept { return workspace_.degrees_[u]; }

    static constexpr std::size_t wordIndex(int v) noexcept
    {
        return static_cast<std::size_t>(v) / word_bits;
    }

    static constexpr Word vertexBit(int v) noexcept
    {
        return Word{1} << (static_cast<std::size_t>(v) % word_bits);
    }

    [[nodiscard]] bool adjacent(int u, int v) const noexcept
    {
        return (row(u)[wordIndex(v)] & vertexBit(v)) != 0;
    }

    template<class F>
    void eachNeighbor(int u, F visit) const
    {
        const Word* words = row(u);
        for (std::size_t i = 0; i < word_count_; ++i) {
            for (Word bits = words[i]; bits; bits &= bits - 1) {
                visit(static_cast<int>(i * word_bits + __builtin_ctzll(bits)));
            }
        }
    }

    void splitNeighbors(int u, Word* neighbors, Word* nonneighbors) const
    {
        const Word* words = row(u);
        for (std::size_t i = 0; i < word_count_; ++i) {
            const Word candidates = neighbors[i];
            neighbors[i] = candidates & words[i];
            nonneighbors[i] = candidates & ~words[i];
        }
    }

#if defined(__linux__) && defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
    // Select hardware POPCNT when available without requiring it in the executable.
    __attribute__((target_clones("default", "popcnt")))
#endif
    [[nodiscard]] std::pair<int, int> countNeighbors(int u, const Word* p, const Word* q) const
    {
        const Word* words = row(u);
        int degree_p = 0, degree_q = 0;
        if (p == nullptr) {
            for (std::size_t i = 0; i < word_count_; ++i)
                degree_q += __builtin_popcountll(words[i] & q[i]);
            return {0, degree_q};
        }
        for (std::size_t i = 0; i < word_count_; ++i) {
            degree_p += __builtin_popcountll(words[i] & p[i]);
            degree_q += __builtin_popcountll(words[i] & q[i]);
        }
        return {degree_p, degree_q};
    }

private:
    const std::size_t vertex_count_, word_count_;
    const Workspace& workspace_;

    const Word* row(int u) const noexcept
    {
        return workspace_.rows_.get() + static_cast<std::size_t>(u) * word_count_;
    }
};

} // namespace unified
