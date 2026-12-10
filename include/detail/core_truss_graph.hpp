#pragma once

#include "graph.hpp"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace unified {

// CTCP follows Chang and Yao's kPlexT: oriented triangle counting, bulk
// shrinking, and truss peeling interleaved with degree peeling.
class CoreTrussGraph {
public:
    explicit CoreTrussGraph(Graph graph) : rows_(std::move(graph)), count_(rows_.vertex_count()) {}

    int count() const { return count_; }
    std::size_t arcCount() const { return rows_.adjacency_.size(); }
    std::uint64_t binaryIntersectionCount() const { return binary_intersections_; }

    template<class F>
    void eachNeighbor(ui u, F visit) const
    {
        for (ui v : rows_.neighbors(u)) visit(v);
    }

    void reduce(int min_degree, int min_support, const std::vector<int>& rank);
    std::vector<int> rebuild();

private:
    class Peeling;
    int vertexCount() const { return static_cast<int>(rows_.vertex_count()); }
    int degree(ui u) const { return static_cast<int>(rows_.degree(u)); }
    void reduceCore(int min_degree);

    Graph rows_;
    int count_;
    int min_degree_ = 0, support_floor_ = 0;
    std::uint64_t binary_intersections_ = 0;
};

inline void CoreTrussGraph::reduceCore(int min_degree)
{
    if (min_degree <= min_degree_) return;
    min_degree_ = min_degree;

    std::vector<ui> queue;
    for (int u = 0; u < vertexCount(); ++u) {
        if (degree(u) < min_degree) queue.push_back(u);
    }
    if (queue.empty()) return;

    // At enqueue time, remove the vertex from future degree updates.
    std::vector<int> live_degree(vertexCount());
    for (int u = 0; u < vertexCount(); ++u) live_degree[u] = degree(u);
    for (int u : queue) live_degree[u] = -1;
    for (std::size_t next = 0; next < queue.size(); ++next) {
        eachNeighbor(queue[next], [&](int v) {
            if (live_degree[v] >= 0 && --live_degree[v] < min_degree) {
                live_degree[v] = -1;
                queue.push_back(v);
            }
        });
    }

    ept write = 0;
    for (int u = 0; u < vertexCount(); ++u) {
        const ept begin = rows_.offsets_[u];
        rows_.offsets_[u] = write;
        if (live_degree[u] < 0) continue;
        for (ept i = begin; i < rows_.offsets_[u + 1]; ++i) {
            const ui v = rows_.adjacency_[i];
            if (live_degree[v] >= 0) rows_.adjacency_[write++] = v;
        }
    }
    rows_.offsets_.back() = write;
    rows_.adjacency_.resize(write);
    count_ = vertexCount() - static_cast<int>(queue.size());
    support_floor_ = 0;
}

inline std::vector<int> CoreTrussGraph::rebuild()
{
    if (count_ == vertexCount()) return {};

    std::vector<int> mapping(vertexCount(), -1);
    for (int u = 0, next = 0; u < vertexCount(); ++u) {
        if (degree(u) < min_degree_) continue;
        mapping[u] = next;
        rows_.offsets_[next++] = rows_.offsets_[u];
    }
    rows_.offsets_[count_] = static_cast<ept>(rows_.adjacency_.size());
    rows_.offsets_.resize(static_cast<std::size_t>(count_) + 1);
    for (ui& v : rows_.adjacency_) {
        assert(mapping[v] >= 0);
        v = static_cast<ui>(mapping[v]);
    }
    return mapping;
}

class CoreTrussGraph::Peeling {
public:
    Peeling(CoreTrussGraph& graph, int min_support)
        : graph_(graph), starts_(graph.rows_.offsets_), neighbors_(graph.rows_.adjacency_),
          ends_(graph.vertexCount()), marks_(graph.vertexCount()), degree_(graph.vertexCount()),
          support_(neighbors_.size()), min_support_(min_support) {}

    void run(const std::vector<int>& rank)
    {
        assert(rank.size() == ends_.size());
        for (ui u = 0; u < ends_.size(); ++u) {
            ept write = starts_[u];
            for (ept i = starts_[u]; i < starts_[u + 1]; ++i) {
                const ui v = neighbors_[i];
                if (rank[u] < rank[v]) neighbors_[write++] = v;
            }
            ends_[u] = write;
        }
        countTriangles();
        while (shrinkOriented() && !neighbors_.empty()) {
            std::fill_n(support_.begin(), neighbors_.size(), 0);
            countTriangles();
        }

        if (neighbors_.empty()) {
            graph_.count_ = 0;
            return;
        }
        restoreSortedRows();

        for (ui u = 0; u < ends_.size(); ++u) {
            degree_[u] = graph_.degree(u);
            if (degree_[u] < graph_.min_degree_ && degree_[u] > 0) vertex_queue_.push_back(u);
            for (ept i = starts_[u]; i < ends_[u]; ++i) {
                const ui v = neighbors_[i];
                if (u < v && support_[i] < min_support_) edge_queue_.emplace_back(u, v);
            }
        }

        std::size_t next_edge = 0;
        while (next_edge < edge_queue_.size() || !vertex_queue_.empty()) {
            if (next_edge < edge_queue_.size()) {
                const auto [u, v] = edge_queue_[next_edge++];
                removeEdge(u, v);
            } else {
                const ui u = vertex_queue_.back();
                vertex_queue_.pop_back();
                if (degree_[u] > 0) removeVertex(u);
            }
        }

        // Close the gaps left by in-place row compaction and pack the CSR.
        ept write = 0;
        graph_.count_ = 0;
        for (ui u = 0; u < ends_.size(); ++u) {
            const ept begin = starts_[u];
            starts_[u] = write;
            if (degree_[u] == 0) continue;
            assert(degree_[u] >= graph_.min_degree_);
            ++graph_.count_;
            for (ept i = begin; i < ends_[u]; ++i) {
                if (support_[i] >= 0) neighbors_[write++] = neighbors_[i];
            }
        }
        starts_.back() = write;
        neighbors_.resize(write);
    }

private:
    static constexpr ept absent = std::numeric_limits<ept>::max();

    void countTriangles()
    {
        for (ui u = 0; u < ends_.size(); ++u) {
            for (ept i = starts_[u]; i < ends_[u]; ++i) marks_[neighbors_[i]] = i + 1;
            for (ept i = starts_[u]; i < ends_[u]; ++i) {
                const ui v = neighbors_[i];
                int triangles = 0;
                for (ept j = starts_[v]; j < ends_[v]; ++j) {
                    const ept mark = marks_[neighbors_[j]];
                    if (mark == 0) continue;
                    ++triangles;
                    ++support_[j];
                    ++support_[mark - 1];
                }
                support_[i] += triangles;
            }
            for (ept i = starts_[u]; i < ends_[u]; ++i) marks_[neighbors_[i]] = 0;
        }
    }

    bool shrinkOriented()
    {
        for (ui u = 0; u < ends_.size(); ++u) degree_[u] = graph_.degree(u);
        std::size_t removed = 0;
        for (ui u = 0; u < ends_.size(); ++u) {
            for (ept i = starts_[u]; i < ends_[u]; ++i) {
                if (support_[i] >= min_support_) continue;
                --degree_[u];
                --degree_[neighbors_[i]];
                ++removed;
            }
        }
        // The CSR has two slots per edge, so m/4 is half the undirected edges.
        if (removed <= neighbors_.size() / 4) return false;

        ept write = 0;
        for (ui u = 0; u < ends_.size(); ++u) {
            const ept begin = starts_[u];
            starts_[u] = write;
            for (ept i = begin; i < ends_[u]; ++i) {
                if (support_[i] >= min_support_) neighbors_[write++] = neighbors_[i];
            }
            ends_[u] = write;
            write = starts_[u] + static_cast<ept>(degree_[u]);
        }
        starts_.back() = write;
        neighbors_.resize(write);
        return true;
    }

    void restoreSortedRows()
    {
        reverse_.resize(neighbors_.size());
        auto incoming = ends_;
        for (ui u = 0; u < ends_.size(); ++u) {
            for (ept i = starts_[u]; i < ends_[u]; ++i) {
                const ept j = incoming[neighbors_[i]]++;
                neighbors_[j] = u;
                support_[j] = support_[i];
                reverse_[i] = j;
                reverse_[j] = i;
            }
        }

        std::vector<std::pair<ui, ept>> sorted;
        for (ui u = 0; u < ends_.size(); ++u) {
            ept left = starts_[u], right = ends_[u];
            const ept end = starts_[u + 1];
            ends_[u] = end;
            if (left == right || right == end || neighbors_[right - 1] < neighbors_[right]) continue;

            sorted.clear();
            const ept split = right;
            while (left < split || right < end) {
                const ept i = right == end || (left < split && neighbors_[left] < neighbors_[right])
                    ? left++ : right++;
                sorted.emplace_back(neighbors_[i], reverse_[i]);
            }
            ept to = starts_[u];
            for (const auto& [v, reverse] : sorted) {
                neighbors_[to] = v;
                support_[to] = support_[reverse];
                reverse_[to] = reverse;
                reverse_[reverse] = to++;
            }
        }
    }

    ept findArc(ui u, ui v) const
    {
        const auto end = neighbors_.begin() + ends_[u];
        const auto found = std::lower_bound(neighbors_.begin() + starts_[u], end, v);
        if (found == end || *found != v) return absent;
        const auto i = static_cast<ept>(found - neighbors_.begin());
        return support_[i] >= 0 ? i : absent;
    }

    void compactRow(ui u)
    {
        ept write = starts_[u];
        for (ept i = starts_[u]; i < ends_[u]; ++i) {
            if (support_[i] < 0) continue;
            neighbors_[write] = neighbors_[i];
            support_[write] = support_[i];
            reverse_[write] = reverse_[i];
            reverse_[reverse_[write]] = write;
            ++write;
        }
        ends_[u] = write;
        assert(ends_[u] - starts_[u] == static_cast<ept>(degree_[u]));
    }

    void decreaseDegree(ui u)
    {
        if (degree_[u]-- == graph_.min_degree_) vertex_queue_.push_back(u);
        if (ends_[u] - starts_[u] > 2ULL * degree_[u]) compactRow(u);
    }

    void decreaseSupport(ui u, ept i)
    {
        assert(support_[i] > 0);
        support_[reverse_[i]] = --support_[i];
        if (support_[i] == min_support_ - 1) edge_queue_.emplace_back(u, neighbors_[i]);
    }

    void removeEdge(ui u, ui v)
    {
        const ept uv = findArc(u, v);
        if (uv == absent) return;
        int triangles = support_[uv];
        support_[reverse_[uv]] = support_[uv] = -1;
        decreaseDegree(u);
        decreaseDegree(v);
        if (triangles == 0) return;

        if (ends_[u] - starts_[u] < ends_[v] - starts_[v]) std::swap(u, v);
        if (ends_[u] - starts_[u] > 2ULL * (ends_[v] - starts_[v])) {
            ++graph_.binary_intersections_;
            for (ept j = starts_[v]; j < ends_[v] && triangles > 0; ++j) {
                if (support_[j] < 0) continue;
                const ept i = findArc(u, neighbors_[j]);
                if (i == absent) continue;
                decreaseSupport(u, i);
                decreaseSupport(v, j);
                --triangles;
            }
        } else {
            for (ept i = starts_[u], j = starts_[v];
                 i < ends_[u] && j < ends_[v] && triangles > 0;) {
                if (neighbors_[i] < neighbors_[j]) ++i;
                else if (neighbors_[j] < neighbors_[i]) ++j;
                else {
                    if (support_[i] >= 0 && support_[j] >= 0) {
                        decreaseSupport(u, i);
                        decreaseSupport(v, j);
                        --triangles;
                    }
                    ++i;
                    ++j;
                }
            }
        }
        assert(triangles == 0);
    }

    void removeVertex(ui u)
    {
        if (ends_[u] - starts_[u] != static_cast<ept>(degree_[u])) compactRow(u);
        for (ept i = starts_[u]; i < ends_[u]; ++i) {
            marks_[neighbors_[i]] = 1;
            support_[reverse_[i]] = support_[i] = -1;
        }
        degree_[u] = 0;

        for (ept i = starts_[u]; i < ends_[u]; ++i) {
            const ui v = neighbors_[i];
            decreaseDegree(v);
            for (ept j = starts_[v]; j < ends_[v]; ++j) {
                const ui w = neighbors_[j];
                if (w > v && marks_[w] != 0 && support_[j] >= 0) decreaseSupport(v, j);
            }
        }
        for (ept i = starts_[u]; i < ends_[u]; ++i) marks_[neighbors_[i]] = 0;
        ends_[u] = starts_[u];
    }

    CoreTrussGraph& graph_;
    std::vector<ept>& starts_;
    std::vector<ui>& neighbors_;
    std::vector<ept> ends_, marks_, reverse_;
    std::vector<int> degree_, support_;
    std::vector<ui> vertex_queue_;
    std::vector<std::pair<ui, ui>> edge_queue_;
    int min_support_;
};

inline void CoreTrussGraph::reduce(int min_degree, int min_support, const std::vector<int>& rank)
{
    assert(min_support == 0 || min_degree > 0);
    reduceCore(min_degree);
    if (min_support <= support_floor_ || count_ == 0) return;
    Peeling(*this, min_support).run(rank);
    support_floor_ = min_support;
}

} // namespace unified
