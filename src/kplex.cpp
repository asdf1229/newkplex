#include "kplex.hpp"
#include "detail/list_linear_heap.hpp"
#include "detail/residual_graph.hpp"
#include "detail/search_graph.hpp"
#include "detail/target_domain.hpp"
#include "detail/timer.hpp"

#include <algorithm>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>

namespace unified {

namespace {

struct Degeneracy {
    VertexList order, suffix;
    int upper = 0;
};

template<class GraphType>
Degeneracy decompose(const GraphType& g, int k)
{
    const auto vertex_count = g.vertex_count();
    const int n = static_cast<int>(vertex_count);
    std::vector<int> degree(n);
    for (int u = 0; u < n; ++u) degree[u] = static_cast<int>(g.degree(u));
    ListLinearHeap queue;
    queue.build(degree);

    Degeneracy out;
    out.order.reserve(n);
    auto suffix_start = vertex_count;
    while (!queue.empty()) {
        const int remain = queue.size();
        const int u = queue.minimum(), d = degree[u];

        const int bound = static_cast<int>(std::min<long long>(remain, 1LL * d + k));
        out.upper = std::max(out.upper, bound);

        if (bound == remain && suffix_start == vertex_count) suffix_start = out.order.size();
        queue.popMinimum();
        degree[u] = -1;
        out.order.push_back(u);
        for (int v : g.neighbors(u)) {
            if (degree[v] < 0) continue;
            queue.degreeDecreased(v, degree[v]);
            --degree[v];
        }
    }
    out.suffix.assign(out.order.begin() + suffix_start, out.order.end());
    return out;
}

// Reuse the vertex marks and flat adjacency buffers across all ego subgraphs.
class EgoGraph {
public:
    explicit EgoGraph(std::size_t size) : local_id_(size, -1) {}

    void build(const VertexList& forward, const std::vector<std::size_t>& forward_offsets,
               std::size_t first, std::size_t last)
    {
        const auto size = last - first;
        offsets_.assign(size + 1, 0);
        edges_.clear();
        for (std::size_t i = 0; i < size; ++i) {
            local_id_[forward[first + i]] = static_cast<int>(i);
        }

        for (std::size_t i = 0; i < size; ++i) {
            const int u = forward[first + i];
            for (auto j = forward_offsets[u]; j < forward_offsets[u + 1]; ++j) {
                const int v = local_id_[forward[j]];
                if (v < 0) continue;
                edges_.emplace_back(static_cast<int>(i), v);
                ++offsets_[i + 1];
                ++offsets_[v + 1];
            }
        }

        std::partial_sum(offsets_.begin(), offsets_.end(), offsets_.begin());
        cursor_ = offsets_;
        adjacency_.resize(offsets_.back());
        for (const auto& [u, v] : edges_) {
            adjacency_[cursor_[u]++] = v;
            adjacency_[cursor_[v]++] = u;
        }

        for (std::size_t i = 0; i < size; ++i) {
            // Preserve the old induced graph's neighbor order for peeling ties.
            std::sort(adjacency_.begin() + offsets_[i], adjacency_.begin() + offsets_[i + 1]);
            local_id_[forward[first + i]] = -1;
        }
    }

    std::size_t vertex_count() const { return offsets_.size() - 1; }
    std::size_t degree(int u) const { return offsets_[u + 1] - offsets_[u]; }

    struct Row {
        VertexList::const_iterator first, last;
        VertexList::const_iterator begin() const { return first; }
        VertexList::const_iterator end() const { return last; }
    };

    Row neighbors(int u) const
    {
        return {adjacency_.cbegin() + offsets_[u], adjacency_.cbegin() + offsets_[u + 1]};
    }

private:
    VertexList local_id_, adjacency_;
    std::vector<std::size_t> offsets_, cursor_;
    std::vector<std::pair<int, int>> edges_;
};

VertexList greedy(const Graph& g, int seed, VertexList candidates, int k, std::size_t target)
{
    std::sort(candidates.begin(), candidates.end(), [&](int a, int b) {
        const auto a_degree = g.degree(a);
        const auto b_degree = g.degree(b);
        return a_degree != b_degree ? a_degree > b_degree : a < b;
    });
    VertexList selected{seed};
    std::vector<int> missing{0}, affected;
    for (int v : candidates) {
        if (v == seed) continue;
        affected.clear();
        bool can_add = true;
        for (int i = 0; i < static_cast<int>(selected.size()); ++i) {
            if (g.has_edge(v, selected[i])) continue;
            affected.push_back(i);
            if (missing[i] >= k - 1 || static_cast<int>(affected.size()) >= k) {
                can_add = false;
                break;
            }
        }
        if (can_add) {
            for (int i : affected) ++missing[i];
            selected.push_back(v);
            missing.push_back(static_cast<int>(affected.size()));
            if (selected.size() == target) break;
        }
    }
    return selected;
}

VertexList maxDegreeHeuristic(const Graph& graph, int k, int incumbent)
{
    auto lower_bound = static_cast<std::size_t>(incumbent);
    VertexList best;
    VertexList seeds(graph.vertex_count());
    std::iota(seeds.begin(), seeds.end(), 0);
    const auto seed_count = std::min<std::size_t>(seeds.size(), 10);
    std::partial_sort(seeds.begin(), seeds.begin() + seed_count, seeds.end(), [&](int a, int b) {
        const auto a_degree = graph.degree(a);
        const auto b_degree = graph.degree(b);
        return a_degree != b_degree ? a_degree > b_degree : a < b;
    });
    for (std::size_t i = 0; i < seed_count; ++i) {
        const int root = seeds[i];
        if (graph.degree(root) + 1 <= lower_bound) continue;
        VertexList candidate = greedy(graph, root, graph.neighbors(root), k, graph.vertex_count());
        if (candidate.size() > lower_bound) {
            lower_bound = candidate.size();
            best = std::move(candidate);
        }
    }
    return best;
}

VertexList mapToOriginalIds(const VertexList& original, VertexList local)
{
    for (int& u : local) u = original[u];
    return local;
}

class KPlexSolver {
public:
    KPlexSolver(const Graph& graph, int k);
    Result run();

private:
    std::size_t searchLowerBound() const;
    std::optional<ResidualGraph> preprocess(VertexList& order);
    void searchEgoNeighborhoods(const ResidualGraph& live, const VertexList& order);
    void searchAnchor(const ResidualGraph& live, int root, ResidualGraph::RootHopWorkspace& workspace);
    VertexList searchRooted(const SearchGraph& graph, std::size_t target);
    bool branch(const SearchGraph& graph, VertexList& candidates, VertexList& selected, std::size_t target);

    const Graph& graph_;
    int k_;
    const std::size_t search_floor_;
    SearchGraph::Workspace search_workspace_;
    TargetDomainWorkspace target_domain_;
    Result result_;
    std::vector<int> index_, rank_;
};

KPlexSolver::KPlexSolver(const Graph& graph, int k)
    : graph_(graph), k_(k), search_floor_(static_cast<std::size_t>(2LL * k - 2)) {}

std::size_t KPlexSolver::searchLowerBound() const
{
    return std::max(search_floor_, result_.best.size());
}

Result KPlexSolver::run()
{
    const Timer solve_timer;
    {
        // preprocess
        const Timer preprocess_timer;
        index_.assign(graph_.vertex_count(), -1);
        VertexList order;
        auto residual = preprocess(order);
        auto& stats = result_.stats;
        stats.preprocess_time = preprocess_timer.elapsed();

        if (residual) {
            const auto lb = searchLowerBound();
            const Timer ctcp_timer;
            residual->stabilize(static_cast<int>(lb), k_, true);
            stats.ctcp_time = ctcp_timer.elapsed();
            if (static_cast<std::size_t>(residual->count()) > lb) {
                ResidualGraph::RootHopWorkspace root_hops(graph_.vertex_count());
                std::size_t suffix_size = 0;
                // i.e. framework
                for (auto it = order.rbegin(); it != order.rend(); ++it) {
                    if (!residual->active(*it)) continue;
                    if (++suffix_size <= searchLowerBound()) continue;

                    searchAnchor(*residual, *it, root_hops);
                    if (result_.best.size() == static_cast<std::size_t>(stats.global_ub)) break;
                }
            }
        }
    }
    result_.stats.solve_time = solve_timer.elapsed();
    result_.meets_threshold = result_.best.size() > search_floor_;
    return std::move(result_);
}

std::optional<ResidualGraph> KPlexSolver::preprocess(VertexList& order)
{
    auto& best = result_.best;
    auto& stats = result_.stats;
    const int n = static_cast<int>(graph_.vertex_count());

    best.resize(std::min(n, k_));
    std::iota(best.begin(), best.end(), 0);
    if (n <= k_) {
        stats.degen_lb = stats.ego_lb = stats.global_ub = n;
        return std::nullopt;
    }

    {
        auto candidate = maxDegreeHeuristic(graph_, k_, k_);
        if (candidate.size() > best.size()) best = std::move(candidate);
    }

    auto peeled = decompose(graph_, k_);
    if (peeled.suffix.size() > best.size()) best = std::move(peeled.suffix);
    stats.degen_lb = stats.ego_lb = static_cast<int>(best.size());
    stats.global_ub = peeled.upper;
    if (stats.degen_lb == stats.global_ub) return std::nullopt;

    rank_.resize(n);
    order = std::move(peeled.order);
    for (int i = 0; i < n; ++i) rank_[order[i]] = i;

    ResidualGraph live(graph_);
    // Use the feasible incumbent while collecting heuristic witnesses below the search threshold.
    live.stabilize(stats.degen_lb, k_, false);
    searchEgoNeighborhoods(live, order);
    stats.ego_lb = static_cast<int>(best.size());

    const auto lb = searchLowerBound();
    if (lb >= static_cast<std::size_t>(stats.global_ub)) return std::nullopt;
    live.stabilize(static_cast<int>(lb), k_, false);
    if (static_cast<std::size_t>(live.count()) <= lb) return std::nullopt;
    return live;
}

void KPlexSolver::searchEgoNeighborhoods(const ResidualGraph& live, const VertexList& order)
{
    // Compact the active vertices in original ID order so each forward row has
    // the same ordering as the old rank-filtered neighbor list.
    const auto vertices = live.survivors();
    std::size_t arc_count = 0;
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        const int u = vertices[i];
        index_[u] = static_cast<int>(i);
        arc_count += live.degree(u);
    }

    std::vector<std::size_t> offsets(vertices.size() + 1);
    VertexList forward;
    forward.reserve(arc_count / 2);
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        const int u = vertices[i];
        live.eachNeighbor(u, [&](int v) {
            if (rank_[v] > rank_[u]) forward.push_back(index_[v]);
        });
        offsets[i + 1] = forward.size();
    }

    EgoGraph ego(vertices.size());
    auto& best = result_.best;
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const int u = *it;
        const int row = index_[u];
        if (row < 0) continue;
        const auto first = offsets[row], last = offsets[row + 1];
        if (last - first + 1 <= best.size()) continue;

        ego.build(forward, offsets, first, last);
        const auto suffix = decompose(ego, k_).suffix;
        if (suffix.size() + 1 <= best.size()) continue;
        VertexList candidate{u};
        for (int x : suffix) candidate.push_back(vertices[forward[first + x]]);
        best = std::move(candidate);
    }
    for (int u : vertices) index_[u] = -1;
}

void KPlexSolver::searchAnchor(const ResidualGraph& live, int root, ResidualGraph::RootHopWorkspace& workspace)
{
    auto& best = result_.best;
    auto& stats = result_.stats;
    ++stats.anchors;
    ++stats.two_hop;

    const auto target = searchLowerBound() + 1;
    auto& construction_time = stats.two_hop_time;

    const Timer extraction_timer;
    const auto original = live.rootedVertices(root, rank_, target, k_, workspace);
    if (original.size() < target) {
        construction_time += extraction_timer.elapsed();
        return;
    }

    Graph local_graph = live.induced(original, index_);
    construction_time += extraction_timer.elapsed();

    ++stats.bnb_calls;
    const Timer bnb_timer;
    auto candidate = searchRooted(SearchGraph(std::move(local_graph), search_workspace_), target);
    stats.bnb_time += bnb_timer.elapsed();
    if (!candidate.empty()) best = mapToOriginalIds(original, std::move(candidate));
}

VertexList KPlexSolver::searchRooted(const SearchGraph& graph, std::size_t target)
{
    VertexList selected{0};
    VertexList candidates(graph.vertex_count() - 1);
    std::iota(candidates.begin(), candidates.end(), 1);
    if (!branch(graph, candidates, selected, target)) return {};
    return selected;
}

bool KPlexSolver::branch(const SearchGraph& graph, VertexList& candidates, VertexList& selected, std::size_t target)
{
    auto& stats = result_.stats.bnb;
    ++stats.nodes;
    if (selected.size() == target) return true;

    if (selected.size() + candidates.size() < target) return false;

    // upper bound
    const Timer reduction_timer;
    const bool supported = target_domain_.reduce(graph, selected, candidates, k_, target);
    stats.reduction += reduction_timer.elapsed();
    if (!supported) return false;

    if (selected.size() + candidates.size() < target) return false;

    {
        const Timer branching_timer;
        const int v = candidates.back();
        candidates.pop_back();
        auto include_candidates = candidates;
        selected.push_back(v);
        stats.branching += branching_timer.elapsed();

        if (branch(graph, include_candidates, selected, target)) return true;

        const Timer backtrack_timer;
        selected.pop_back();
        stats.backtracking += backtrack_timer.elapsed();
    }
    return branch(graph, candidates, selected, target);
}

} // namespace

Result solve(const Graph& graph, int k)
{
    if (k <= 0) throw std::invalid_argument("k must be positive");
    return KPlexSolver(graph, k).run();
}

} // namespace unified
