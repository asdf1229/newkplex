#pragma once

#include "graph.hpp"
#include "list_linear_heap.hpp"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>

namespace unified {

class ResidualGraph {
public:
    explicit ResidualGraph(const Graph& graph);

    bool active(int u) const;
    int count() const;
    int degree(int u) const { return degrees[u]; }

    template<class F>
    void eachNeighbor(int u, F visit) const
    {
        for (const Arc& arc : arcs[u]) {
            if (edges[arc.edge].alive) visit(arc.to);
        }
    }

    void stabilize(int lb, int k, bool edge_rules);
    Graph induced(const VertexList& vertices, std::vector<int>& index) const;
    struct RootHopWorkspace {
        explicit RootHopWorkspace(std::size_t vertex_count) : common_neighbor_count(vertex_count) {}

        std::vector<int> common_neighbor_count;
    };

    VertexList rootedVertices(int root, const std::vector<int>& rank,
                              std::size_t target, int k, RootHopWorkspace& work) const;
    VertexList survivors() const;

private:
    struct Arc {
        int to;
        int edge;
    };

    struct Edge {
        int a;
        int b;
        int support = 0;
        bool alive = true;
    };

    void initializeTriangles();
    int liveEdge(int u, int v) const;
    void lowerSupport(int edge);
    void decrementDegree(int u);
    void eraseEdge(int id);
    void eraseVertex(int u);

    std::vector<std::vector<Arc>> arcs;
    std::vector<Edge> edges;
    std::vector<char> alive;
    std::vector<int> degrees;
    std::vector<int> pending;
    ListLinearHeap by_degree;
    bool triangles_ready = false;
    int support_floor = 0;
};

inline ResidualGraph::ResidualGraph(const Graph& graph)
    : arcs(graph.vertex_count()), alive(graph.vertex_count(), true), degrees(graph.vertex_count())
{
    const int n = static_cast<int>(graph.vertex_count());
    std::size_t degree_sum = 0;
    for (int u = 0; u < n; ++u) {
        const auto degree = graph.degree(u);
        arcs[u].reserve(degree);
        degrees[u] = static_cast<int>(degree);
        degree_sum += degree;
    }
    edges.reserve(degree_sum / 2);

    for (int u = 0; u < n; ++u) {
        for (int v : graph.neighbors(u)) {
            if (u >= v) continue;
            const int id = static_cast<int>(edges.size());
            edges.push_back({u, v});
            arcs[u].push_back({v, id});
            arcs[v].push_back({u, id});
        }
    }

    by_degree.build(degrees);
}

inline bool ResidualGraph::active(int u) const { return alive[u]; }
inline int ResidualGraph::count() const { return by_degree.size(); }

inline void ResidualGraph::stabilize(int lb, int k, bool edge_rules)
{
    const int min_degree = std::max(0, lb + 1 - k);
    const int min_support = edge_rules ? static_cast<int>(std::max(0LL, lb + 1LL - 2LL * k)) : 0;

    if (min_support > support_floor) {
        if (!triangles_ready) {
            while (!by_degree.empty() && degrees[by_degree.minimum()] < min_degree)
                eraseVertex(by_degree.minimum());

            if (by_degree.empty()) return;
            initializeTriangles();
        }
        support_floor = min_support;
        for (int i = 0; i < static_cast<int>(edges.size()); ++i) {
            if (edges[i].alive && edges[i].support < support_floor) pending.push_back(i);
        }
    }

    while (!pending.empty() || (!by_degree.empty() && degrees[by_degree.minimum()] < min_degree)) {
        if (!pending.empty()) {
            const int id = pending.back();
            pending.pop_back();
            eraseEdge(id);
        } else {
            eraseVertex(by_degree.minimum());
        }
    }
}

inline Graph ResidualGraph::induced(const VertexList& vertices, std::vector<int>& index) const
{
    Graph::AdjacencyLists adjacency(vertices.size());
    const int n = static_cast<int>(vertices.size());
    for (int i = 0; i < n; ++i) index[vertices[i]] = i;
    // Append source IDs in ascending order to keep each local row sorted.
    for (int i = 0; i < n; ++i) {
        eachNeighbor(vertices[i], [&](int v) {
            const int neighbor = index[v];
            if (neighbor >= 0) adjacency[neighbor].push_back(i);
        });
    }
    for (int v : vertices) index[v] = -1;
    return Graph{std::move(adjacency)};
}

inline VertexList ResidualGraph::rootedVertices(int root, const std::vector<int>& rank,
                                               std::size_t target, int k, RootHopWorkspace& work) const
{
    assert(static_cast<long long>(target) >= 2LL * k - 1);
    const int root_rank = rank[root];
    const auto min_degree = target - static_cast<std::size_t>(k);
    VertexList vertices{root};
    eachNeighbor(root, [&](int v) {
        if (rank[v] > root_rank) vertices.push_back(v);
    });
    if (vertices.size() - 1 < min_degree) return {};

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

    if (kept_first_hop < min_degree) return {};
    vertices.resize(kept);
    return vertices;
}

inline VertexList ResidualGraph::survivors() const
{
    VertexList vertices;
    for (int v = 0; v < static_cast<int>(alive.size()); ++v) {
        if (alive[v]) vertices.push_back(v);
    }
    return vertices;
}

inline void ResidualGraph::initializeTriangles()
{
    std::vector<std::vector<Arc>> forward(arcs.size());
    for (int id = 0; id < static_cast<int>(edges.size()); ++id) {
        const Edge& edge = edges[id];
        if (!edge.alive) continue;
        int u = edge.a;
        int v = edge.b;
        if (std::make_pair(degrees[u], u) > std::make_pair(degrees[v], v)) std::swap(u, v);
        forward[u].push_back({v, id});
    }

    std::vector<int> mark(arcs.size(), -1);
    for (const auto& out : forward) {
        for (Arc uv : out) mark[uv.to] = uv.edge;
        for (Arc uv : out) {
            for (Arc vw : forward[uv.to]) {
                const int uw = mark[vw.to];
                if (uw < 0) continue;
                ++edges[uv.edge].support;
                ++edges[vw.edge].support;
                ++edges[uw].support;
            }
        }
        for (Arc uv : out) mark[uv.to] = -1;
    }
    triangles_ready = true;
}

inline int ResidualGraph::liveEdge(int u, int v) const
{
    const auto& row = arcs[u];
    const auto it = std::lower_bound(row.begin(), row.end(), v, [](Arc arc, int key) { return arc.to < key; });
    return it != row.end() && it->to == v && edges[it->edge].alive ? it->edge : -1;
}

inline void ResidualGraph::lowerSupport(int edge)
{
    if (--edges[edge].support == support_floor - 1) pending.push_back(edge);
}

inline void ResidualGraph::decrementDegree(int u)
{
    if (alive[u]) by_degree.degreeDecreased(u, degrees[u]);
    --degrees[u];
}

inline void ResidualGraph::eraseEdge(int id)
{
    Edge& edge = edges[id];
    if (!edge.alive) return;
    edge.alive = false;
    int a = edge.a;
    int b = edge.b;
    decrementDegree(a);
    decrementDegree(b);

    if (!triangles_ready) return;
    if (arcs[a].size() > arcs[b].size()) std::swap(a, b);
    for (Arc aw : arcs[a]) {
        if (!edges[aw.edge].alive) continue;
        const int bw = liveEdge(b, aw.to);
        if (bw >= 0) {
            lowerSupport(aw.edge);
            lowerSupport(bw);
        }
    }
}

inline void ResidualGraph::eraseVertex(int u)
{
    if (!alive[u]) return;
    assert(u == by_degree.minimum());
    by_degree.popMinimum();
    alive[u] = false;
    for (Arc uv : arcs[u]) eraseEdge(uv.edge);
}

} // namespace unified
