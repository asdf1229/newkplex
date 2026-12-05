#ifndef KPLEX_BINARY_GRAPH_HPP
#define KPLEX_BINARY_GRAPH_HPP

#include <algorithm>
#include <climits>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace binary_graph {

inline bool has_bin_suffix(const std::string& path)
{
    return path.size() >= 4 && path.compare(path.size() - 4, 4, ".bin") == 0;
}

// Single-file little-endian CSR: [4, n, 2m], n degrees, then 2m neighbor IDs.
class Reader {
public:
    explicit Reader(const std::string& path, std::uint32_t max_vertices = INT_MAX,
                    std::uint32_t max_arcs = UINT32_MAX)
        : input_(path, std::ios::binary | std::ios::ate)
    {
        if (!input_) throw std::runtime_error("cannot open binary graph: " + path);
        const auto bytes = input_.tellg();
        input_.seekg(0);

        std::uint32_t header[3];
        read_words(header, 3);
        if (header[0] != 4) throw std::runtime_error("invalid binary graph integer width");
        vertices_ = header[1];
        arcs_ = header[2];
        if (vertices_ > max_vertices || arcs_ > max_arcs)
            throw std::runtime_error("binary graph exceeds solver limits");
        const std::uint64_t expected = 4 * (3ULL + vertices_ + arcs_);
        if (arcs_ % 2 != 0 || bytes < 0 || static_cast<std::uint64_t>(bytes) != expected)
            throw std::runtime_error("invalid binary graph length or adjacency count");

        degrees_.resize(vertices_);
        read_words(degrees_.data(), degrees_.size());
        std::uint64_t sum = 0;
        for (auto degree : degrees_) {
            if (degree >= vertices_) throw std::runtime_error("invalid binary graph degree");
            sum += degree;
        }
        if (sum != arcs_) throw std::runtime_error("binary graph degree sum mismatch");
    }

    std::uint32_t vertex_count() const { return vertices_; }
    std::uint32_t arc_count() const { return arcs_; }
    std::uint32_t degree(std::uint32_t vertex) const { return degrees_[vertex]; }

    // Read rows in vertex order into the caller's native adjacency storage.
    template <class Word>
    void read_row(std::uint32_t vertex, Word* neighbors)
    {
        if (vertex != next_row_ || vertex >= vertices_)
            throw std::logic_error("binary graph rows must be read in order");
        ++next_row_;
        const auto count = degrees_[vertex];
        if (count == 0) return;

        read_words(neighbors, count);
        auto* end = neighbors + count;
        if (!std::is_sorted(neighbors, end)) std::sort(neighbors, end);
        if (std::adjacent_find(neighbors, end) != end)
            throw std::runtime_error("duplicate binary graph edge");
        for (const auto* it = neighbors; it != end; ++it) {
            const auto neighbor = static_cast<std::uint32_t>(*it);
            if (neighbor >= vertices_ || neighbor == vertex)
                throw std::runtime_error("invalid binary graph endpoint");
        }
    }

private:
    template <class Word>
    void read_words(Word* words, std::size_t count)
    {
        static_assert(sizeof(Word) == 4, "binary graph words must be 32-bit integers");
        if (count == 0) return;
        if (!input_.read(reinterpret_cast<char*>(words), static_cast<std::streamsize>(4ULL * count)))
            throw std::runtime_error("truncated binary graph");

        const std::uint32_t one = 1;
        if (*reinterpret_cast<const unsigned char*>(&one) == 0) {
            auto* bytes = reinterpret_cast<unsigned char*>(words);
            for (std::size_t i = 0; i < count; ++i, bytes += 4) {
                std::swap(bytes[0], bytes[3]);
                std::swap(bytes[1], bytes[2]);
            }
        }
    }

    std::ifstream input_;
    std::vector<std::uint32_t> degrees_;
    std::uint32_t vertices_ = 0;
    std::uint32_t arcs_ = 0;
    std::uint32_t next_row_ = 0;
};

} // namespace binary_graph

#endif
