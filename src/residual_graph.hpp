#pragma once

#include "graph.hpp"
#include "list_linear_heap.hpp"

#include <cstddef>
#include <vector>

namespace unified {

class ResidualGraph {
public:
    explicit ResidualGraph(const Graph& graph);

    bool active(int u) const;
    int count() const;
    bool unchanged() const;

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
        explicit RootHopWorkspace(std::size_t vertex_count) : marked(vertex_count) {}

        std::vector<char> marked;
    };

    VertexList rootedVertices(int root, bool two_hop, const std::vector<int>& rank,
                              std::size_t min_degree, RootHopWorkspace& work) const;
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

    // 两个方向共用同一条边的状态。
    std::vector<std::vector<Arc>> arcs;
    std::vector<Edge> edges;
    std::vector<char> alive;
    std::vector<int> degrees;
    std::vector<int> pending;
    ListLinearHeap by_degree;
    bool triangles_ready = false;
    int support_floor = 0;
};

} // namespace unified
