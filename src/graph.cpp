#include "graph.hpp"
#include "binary_graph.hpp"

#include <climits>
#include <istream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace unified {

Graph read_dimacs(std::istream& input)
{
    Graph::AdjacencyLists adjacency;
    std::string line;
    long long declared_m = -1, seen = 0;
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
            adjacency.resize(n);
        } else if (kind == "e") {
            long long a, b;
            if (declared_m < 0 || !(fields >> a >> b) || a < 1 || b < 1 ||
                a > static_cast<long long>(adjacency.size()) ||
                b > static_cast<long long>(adjacency.size()) || a == b)
                throw std::runtime_error("invalid DIMACS edge");
            adjacency[a-1].push_back(static_cast<int>(b-1));
            adjacency[b-1].push_back(static_cast<int>(a-1));
            ++seen;
        } else throw std::runtime_error("unknown DIMACS record " + kind);
    }

    if (declared_m < 0 || seen != declared_m) throw std::runtime_error("DIMACS edge count mismatch");
    for (auto& row : adjacency) {
        std::sort(row.begin(), row.end());
        if (std::adjacent_find(row.begin(), row.end()) != row.end())
            throw std::runtime_error("duplicate DIMACS edge");
    }
    return Graph{std::move(adjacency)};
}

Graph read_binary(const std::string& path)
{
    binary_graph::Reader reader(path);
    Graph::AdjacencyLists adjacency(reader.vertex_count());
    for (std::uint32_t vertex = 0; vertex < reader.vertex_count(); ++vertex) {
        auto& row = adjacency[vertex];
        row.resize(reader.degree(vertex));
        reader.read_row(vertex, row.data());
    }
    return Graph{std::move(adjacency)};
}

bool verify_kplex(const Graph& graph, int k, const VertexList& vertices)
{
    if (k < 1) return false;
    VertexList sorted = vertices;
    std::sort(sorted.begin(), sorted.end());
    if ((!sorted.empty() && (sorted.front() < 0 || sorted.back() >= static_cast<int>(graph.vertex_count()))) ||
        std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end()) return false;
    for (int u : sorted) {
        int d = 0;
        for (int v : sorted) if (graph.has_edge(u, v)) ++d;
        if (1LL*d + k < static_cast<long long>(sorted.size())) return false;
    }
    return true;
}

} // namespace unified
