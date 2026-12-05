#include "residual_graph.hpp"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <utility>

namespace unified {

ResidualGraph::ResidualGraph(const Graph& graph)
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

bool ResidualGraph::active(int u) const { return alive[u]; }
int ResidualGraph::count() const { return by_degree.size(); }

bool ResidualGraph::unchanged() const
{
    if (static_cast<std::size_t>(count()) != arcs.size()) return false;
    for (std::size_t u = 0; u < arcs.size(); ++u) {
        if (static_cast<std::size_t>(degrees[u]) != arcs[u].size()) return false;
    }
    return true;
}

void ResidualGraph::stabilize(int lb, int k, bool edge_rules)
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

Graph ResidualGraph::induced(const VertexList& vertices, std::vector<int>& index) const
{
    Graph::AdjacencyLists adjacency(vertices.size());
    const int n = static_cast<int>(vertices.size());
    for (int i = 0; i < n; ++i) index[vertices[i]] = i;
    for (int i = 0; i < n; ++i) {
        eachNeighbor(vertices[i], [&](int v) {
            const int neighbor = index[v];
            if (neighbor >= 0) adjacency[neighbor].push_back(i);
        });
    }
    for (int v : vertices) index[v] = -1;
    return Graph{std::move(adjacency)};
}

VertexList ResidualGraph::rootedVertices(int root, bool two_hop, const std::vector<int>& rank,
                                        std::size_t min_degree, RootHopWorkspace& work) const
{
    const int root_rank = rank[root];
    VertexList vertices{root};
    eachNeighbor(root, [&](int v) {
        if (rank[v] > root_rank) vertices.push_back(v);
    });
    if (vertices.size() - 1 < min_degree) return {};

    if (!two_hop) {
        vertices.resize(1);
        for (int v = 0; v < static_cast<int>(alive.size()); ++v) {
            if (alive[v] && rank[v] > root_rank) vertices.push_back(v);
        }
        return vertices;
    }

    auto& marked = work.marked;
    for (int v : vertices) marked[v] = true;
    const auto first_hop_end = vertices.size();
    auto add = [&](int v) {
        if (rank[v] > root_rank && !marked[v]) {
            marked[v] = true;
            vertices.push_back(v);
        }
    };
    for (std::size_t i = 1; i < first_hop_end; ++i) eachNeighbor(vertices[i], add);
    for (int v : vertices) marked[v] = false;
    return vertices;
}

VertexList ResidualGraph::survivors() const
{
    VertexList vertices;
    for (int v = 0; v < static_cast<int>(alive.size()); ++v) {
        if (alive[v]) vertices.push_back(v);
    }
    return vertices;
}

void ResidualGraph::initializeTriangles()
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

int ResidualGraph::liveEdge(int u, int v) const
{
    const auto& row = arcs[u];
    const auto it = std::lower_bound(row.begin(), row.end(), v, [](Arc arc, int key) { return arc.to < key; });
    return it != row.end() && it->to == v && edges[it->edge].alive ? it->edge : -1;
}

void ResidualGraph::lowerSupport(int edge)
{
    if (--edges[edge].support == support_floor - 1) pending.push_back(edge);
}

void ResidualGraph::decrementDegree(int u)
{
    if (alive[u]) by_degree.degreeDecreased(u, degrees[u]);
    --degrees[u];
}

void ResidualGraph::eraseEdge(int id)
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

void ResidualGraph::eraseVertex(int u)
{
    if (!alive[u]) return;
    assert(u == by_degree.minimum());
    by_degree.popMinimum();
    alive[u] = false;
    for (Arc uv : arcs[u]) eraseEdge(uv.edge);
}

} // namespace unified
