#include "kplex.hpp"
#include "list_linear_heap.hpp"
#include "local_graph.hpp"
#include "residual_graph.hpp"
#include "target_domain.hpp"
#include "timer.hpp"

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

Degeneracy decompose(const Graph& g, int k)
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

template<class GraphType>
VertexList greedy(const GraphType& g, int seed, VertexList candidates, int k, std::size_t target)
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

bool localCTCPStable(const Graph& graph, int k, std::size_t target)
{
    if (static_cast<long long>(target) > 2LL * k) return false;
    const int n = static_cast<int>(graph.vertex_count());
    const int degree_floor = static_cast<int>(target) - k;
    for (int u = 0; u < n; ++u) {
        if (static_cast<int>(graph.degree(u)) < degree_floor) return false;
    }
    return true;
}

class KPlexSolver {
public:
    KPlexSolver(const Graph& graph, int k);
    Result run();

private:
    std::optional<ResidualGraph> preprocess(VertexList& order);
    void searchEgoNeighborhoods(const ResidualGraph& live, const VertexList& order);
    void applyCTCP(ResidualGraph& residual);
    void searchAnchor(const ResidualGraph& live, int root, ResidualGraph::RootHopWorkspace& workspace);
    VertexList searchRooted(const LocalGraph& graph, std::size_t target);
    bool branch(const LocalGraph& graph, VertexList& candidates, VertexList& selected, std::size_t target);

    const Graph& graph_;
    int k_;
    TargetDomainWorkspace target_domain_;
    Result result_;
    std::vector<int> index_, rank_;
};

KPlexSolver::KPlexSolver(const Graph& graph, int k) : graph_(graph), k_(k) {}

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
            applyCTCP(*residual);
            if (static_cast<std::size_t>(residual->count()) > result_.best.size()) {
                ResidualGraph::RootHopWorkspace root_hops(graph_.vertex_count());
                std::size_t suffix_size = 0;
                // i.e. framework
                for (auto it = order.rbegin(); it != order.rend(); ++it) {
                    if (!residual->active(*it)) continue;
                    if (++suffix_size <= result_.best.size()) continue;

                    searchAnchor(*residual, *it, root_hops);
                    if (result_.best.size() == static_cast<std::size_t>(stats.global_ub)) break;
                }
            }
        }
    }
    result_.stats.solve_time = solve_timer.elapsed();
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
    live.stabilize(stats.degen_lb, k_, false);
    searchEgoNeighborhoods(live, order);
    stats.ego_lb = static_cast<int>(best.size());
    if (stats.ego_lb == stats.global_ub) return std::nullopt;
    return live;
}

void KPlexSolver::searchEgoNeighborhoods(const ResidualGraph& live, const VertexList& order)
{
    auto& best = result_.best;
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const int u = *it;
        if (!live.active(u)) continue;

        VertexList neighbors;
        live.eachNeighbor(u, [&](int v) {
            if (rank_[v] > rank_[u]) neighbors.push_back(v);
        });
        if (neighbors.size() + 1 <= best.size()) continue;

        const auto suffix = decompose(live.induced(neighbors, index_), k_).suffix;
        if (suffix.size() + 1 <= best.size()) continue;
        VertexList candidate{u};
        for (int x : suffix) candidate.push_back(neighbors[x]);
        best = std::move(candidate);
    }
}

void KPlexSolver::applyCTCP(ResidualGraph& residual)
{
    const Timer timer;
    residual.stabilize(static_cast<int>(result_.best.size()), k_, true);
    result_.stats.ctcp_time += timer.elapsed();
}

void KPlexSolver::searchAnchor(const ResidualGraph& live, int root, ResidualGraph::RootHopWorkspace& workspace)
{
    auto& best = result_.best;
    auto& stats = result_.stats;
    ++stats.anchors;

    const auto target = best.size() + 1;
    const bool two_hop = static_cast<long long>(target) >= 2LL * k_ - 1;
    auto& anchor_count = two_hop ? stats.two_hop : stats.full_residual;
    auto& construction_time = two_hop ? stats.two_hop_time : stats.full_residual_time;
    ++anchor_count;

    // build 2-hop neighborhood
    const Timer extraction_timer;
    const auto min_degree = target - static_cast<std::size_t>(k_);
    VertexList original = live.rootedVertices(root, two_hop, rank_, min_degree, workspace);
    if (original.size() < target) {
        construction_time += extraction_timer.elapsed();
        return;
    }

    Graph sub = live.induced(original, index_);
    if (localCTCPStable(sub, k_, target)) {
        construction_time += extraction_timer.elapsed();
    } else {
        ResidualGraph local(sub);
        construction_time += extraction_timer.elapsed();
        applyCTCP(local);
        if (!local.active(0) || static_cast<std::size_t>(local.count()) < target) return;

        const Timer remap_timer;
        if (!local.unchanged()) {
            sub = Graph(Graph::AdjacencyLists{});
            VertexList remain = local.survivors();
            std::vector<int> local_index(original.size(), -1);
            sub = local.induced(remain, local_index);
            original = mapToOriginalIds(original, std::move(remain));
        }
        construction_time += remap_timer.elapsed();
    }

    const Timer matrix_timer;
    const LocalGraph local_graph(std::move(sub));
    construction_time += matrix_timer.elapsed();

    VertexList all(local_graph.vertex_count());
    std::iota(all.begin(), all.end(), 0);
    auto candidate = greedy(local_graph, 0, std::move(all), k_, target);
    if (candidate.size() == target) {
        best = mapToOriginalIds(original, std::move(candidate));
        return;
    }

    // search
    ++stats.bnb_calls;
    const Timer bnb_timer;
    candidate = searchRooted(local_graph, target);
    stats.bnb_time += bnb_timer.elapsed();
    if (!candidate.empty()) best = mapToOriginalIds(original, std::move(candidate));
}

VertexList KPlexSolver::searchRooted(const LocalGraph& graph, std::size_t target)
{
    VertexList selected{0};
    VertexList candidates(graph.vertex_count() - 1);
    std::iota(candidates.begin(), candidates.end(), 1);
    if (!branch(graph, candidates, selected, target)) return {};
    return selected;
}

bool KPlexSolver::branch(const LocalGraph& graph, VertexList& candidates, VertexList& selected, std::size_t target)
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
