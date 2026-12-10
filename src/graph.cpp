#include "graph.hpp"
#include "binary_graph.hpp"

#include <cassert>
#include <climits>
#include <limits>
#include <numeric>
#include <istream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace unified {

Graph::Graph(const std::vector<std::vector<ui>>& rows) : offsets_(rows.size() + 1)
{
    std::size_t size = 0;
    for (std::size_t u = 0; u < rows.size(); ++u) {
        size += rows[u].size();
        if (size > std::numeric_limits<ept>::max())
            throw std::length_error("too many adjacency entries");
        offsets_[u + 1] = static_cast<ept>(size);
    }
    adjacency_.reserve(size);
    for (const auto& row : rows) adjacency_.insert(adjacency_.end(), row.begin(), row.end());
}

void Graph::compact(const std::vector<int>& new_id)
{
    const int n = static_cast<int>(vertex_count());
    assert(new_id.size() == vertex_count());
    ept write = 0;
    int kept = 0;
    for (int u = 0; u < n; ++u) {
        if (new_id[u] < 0) continue;
        assert(new_id[u] == kept);
        const ept start = offsets_[u];
        offsets_[kept++] = write;
        for (ept i = start; i < offsets_[u + 1]; ++i) {
            const int v = new_id[adjacency_[i]];
            if (v >= 0) adjacency_[write++] = static_cast<ui>(v);
        }
    }
    offsets_.resize(static_cast<std::size_t>(kept) + 1);
    offsets_.back() = write;
    adjacency_.resize(write);
}

Graph read_dimacs(std::istream& input)
{
    std::vector<ept> offsets;
    std::vector<std::pair<ui, ui>> edges;
    std::string line;
    long long declared_m = -1;
    while (std::getline(input, line)) {
        std::istringstream fields(line);
        std::string kind;
        if (!(fields >> kind) || kind == "c" || kind.front() == '#') continue;

        if (kind == "p") {
            long long n;
            std::string format;
            if (declared_m >= 0 || !(fields >> format >> n >> declared_m) ||
                (format != "edge" && format != "col" && format != "edges") ||
                n < 0 || n >= INT_MAX || declared_m < 0 || declared_m >= INT_MAX)
                throw std::runtime_error("invalid DIMACS problem line");
            offsets.resize(static_cast<std::size_t>(n) + 1);
            edges.reserve(static_cast<std::size_t>(declared_m));
        } else if (kind == "e") {
            long long a, b;
            if (declared_m < 0 || !(fields >> a >> b) || a < 1 || b < 1 ||
                a >= static_cast<long long>(offsets.size()) ||
                b >= static_cast<long long>(offsets.size()) || a == b)
                throw std::runtime_error("invalid DIMACS edge");
            if (edges.size() == static_cast<std::size_t>(declared_m))
                throw std::runtime_error("DIMACS edge count mismatch");
            ++offsets[a];
            ++offsets[b];
            edges.emplace_back(static_cast<ui>(a - 1), static_cast<ui>(b - 1));
        } else throw std::runtime_error("unknown DIMACS record " + kind);
    }

    if (declared_m < 0 || edges.size() != static_cast<std::size_t>(declared_m))
        throw std::runtime_error("DIMACS edge count mismatch");

    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    std::vector<ui> adjacency(offsets.back());
    auto write = offsets;
    for (const auto& [u, v] : edges) {
        adjacency[write[u]++] = v;
        adjacency[write[v]++] = u;
    }
    for (std::size_t u = 0; u + 1 < offsets.size(); ++u) {
        auto first = adjacency.begin() + offsets[u];
        auto last = adjacency.begin() + offsets[u + 1];
        std::sort(first, last);
        if (std::adjacent_find(first, last) != last)
            throw std::runtime_error("duplicate DIMACS edge");
    }
    return Graph(std::move(offsets), std::move(adjacency));
}

Graph read_binary(const std::string& path)
{
    binary_graph::Reader reader(path);
    std::vector<ui> adjacency(reader.arc_count());
    reader.read_adjacency(adjacency.data());
    return Graph(std::move(reader).take_offsets(), std::move(adjacency));
}

namespace {

template<class ReadRow>
bool verifyWitness(std::size_t n, int k, const std::vector<ui>& vertices, ReadRow read_row)
{
    if (k < 1) return false;
    std::vector<ui> sorted = vertices;
    std::sort(sorted.begin(), sorted.end());
    if ((!sorted.empty() && sorted.back() >= n) ||
        std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end()) return false;
    for (ui u : sorted) {
        const auto& row = read_row(u);
        int d = 0;
        for (ui v : sorted) if (std::binary_search(row.begin(), row.end(), v)) ++d;
        if (1LL*d + k < static_cast<long long>(sorted.size())) return false;
    }
    return true;
}

} // namespace

bool verify_kplex(const Graph& graph, int k, const std::vector<ui>& vertices)
{
    return verifyWitness(graph.vertex_count(), k, vertices, [&](ui u) {
        return graph.neighbors(u);
    });
}

bool verify_binary_kplex(const std::string& path, int k, const std::vector<ui>& vertices)
{
    binary_graph::Reader reader(path);
    std::vector<ui> row;
    return verifyWitness(reader.vertex_count(), k, vertices, [&](ui u) -> const std::vector<ui>& {
        reader.skip_to(u);
        row.resize(reader.degree(u));
        reader.read_row(u, row.data());
        return row;
    });
}

} // namespace unified
