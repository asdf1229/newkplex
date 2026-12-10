#include "kplex.hpp"
#include "detail/list_linear_heap.hpp"
#include "detail/residual_graph.hpp"
#include "detail/matrix_graph.hpp"
#include "detail/target_domain.hpp"
#include "detail/timer.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <deque>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>

namespace unified {

namespace {

struct Degeneracy {
    std::vector<ui> order, suffix;
    std::vector<int> core;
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
    out.core.resize(n);
    int max_core = 0;
    auto suffix_start = vertex_count;
    while (!queue.empty()) {
        const int remain = queue.size();
        const int u = queue.minimum(), d = degree[u];
        max_core = std::max(max_core, d);
        out.core[u] = max_core;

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

std::vector<int> coreMapping(const Graph& graph, int min_degree)
{
    const int n = static_cast<int>(graph.vertex_count());
    std::vector<int> degree(n);
    std::vector<ui> removed;
    for (int u = 0; u < n; ++u) {
        degree[u] = static_cast<int>(graph.degree(u));
        if (degree[u] < min_degree) removed.push_back(u);
    }
    for (std::size_t i = 0; i < removed.size(); ++i) {
        for (int v : graph.neighbors(removed[i])) {
            if (degree[v] >= min_degree && --degree[v] < min_degree) removed.push_back(v);
        }
    }
    if (removed.empty()) return {};

    std::vector<int> new_id(n, -1);
    for (int u = 0, next = 0; u < n; ++u) {
        if (degree[u] >= min_degree) new_id[u] = next++;
    }
    return new_id;
}

class HeuristicGraph {
public:
    explicit HeuristicGraph(std::size_t size) : local_id_(size, -1) {}

    // EachForward visits each undirected edge from one endpoint.
    template<class EachForward>
    bool build(std::vector<ui>& vertices, int min_degree, std::size_t target, EachForward each_forward)
    {
        const int size = static_cast<int>(vertices.size());
        degree_.assign(size, 0);
        for (int i = 0; i < size; ++i) local_id_[vertices[i]] = i;
        for (int i = 0; i < size; ++i) {
            each_forward(vertices[i], [&](int v) {
                const int j = local_id_[v];
                if (j < 0) return;
                ++degree_[i];
                ++degree_[j];
            });
        }

        int kept = 0;
        for (int i = 0; i < size; ++i) {
            const int u = vertices[i];
            local_id_[u] = -1;
            if (degree_[i] >= min_degree) {
                local_id_[u] = kept;
                vertices[kept++] = u;
            }
        }
        vertices.resize(kept);
        const bool enough = vertices.size() >= target;
        if (enough) {
            offsets_.assign(vertices.size() + 1, 0);
            edges_.clear();
            for (int i = 0; i < kept; ++i) {
                each_forward(vertices[i], [&](int v) {
                    const int j = local_id_[v];
                    if (j < 0) return;
                    edges_.emplace_back(i, j);
                    ++offsets_[i + 1];
                    ++offsets_[j + 1];
                });
            }
            std::partial_sum(offsets_.begin(), offsets_.end(), offsets_.begin());
            cursor_ = offsets_;
            adjacency_.resize(offsets_.back());
            for (const auto& [u, v] : edges_) {
                adjacency_[cursor_[u]++] = v;
                adjacency_[cursor_[v]++] = u;
            }
        }
        for (int u : vertices) local_id_[u] = -1;
        return enough;
    }

    std::vector<ui> peelToWitness(int k, std::size_t target)
    {
        const int n = static_cast<int>(offsets_.size() - 1);
        degree_.resize(n);
        for (int u = 0; u < n; ++u) degree_[u] = static_cast<int>(offsets_[u + 1] - offsets_[u]);
        queue_.build(degree_);
        while (static_cast<std::size_t>(queue_.size()) >= target) {
            const int u = queue_.minimum();
            if (1LL * degree_[u] + k >= queue_.size()) {
                std::vector<ui> witness;
                witness.reserve(queue_.size());
                for (int v = 0; v < n; ++v) if (degree_[v] >= 0) witness.push_back(v);
                return witness;
            }
            queue_.popMinimum();
            degree_[u] = -1;
            for (auto i = offsets_[u]; i < offsets_[u + 1]; ++i) {
                const int v = adjacency_[i];
                if (degree_[v] < 0) continue;
                queue_.degreeDecreased(v, degree_[v]);
                --degree_[v];
            }
        }
        return {};
    }

private:
    std::vector<int> local_id_, degree_;
    std::vector<ui> adjacency_;
    std::vector<ept> offsets_, cursor_;
    std::vector<std::pair<int, int>> edges_;
    ListLinearHeap queue_;
};

std::vector<ui> greedy(const Graph& g, ui seed, std::vector<ui> candidates, int k, std::size_t target)
{
    std::sort(candidates.begin(), candidates.end(), [&](ui a, ui b) {
        const auto a_degree = g.degree(a);
        const auto b_degree = g.degree(b);
        return a_degree != b_degree ? a_degree > b_degree : a < b;
    });
    std::vector<ui> selected{seed};
    std::vector<int> missing{0}, affected;
    for (ui v : candidates) {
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

std::vector<ui> maxDegreeHeuristic(const Graph& graph, int k, int incumbent)
{
    auto lower_bound = static_cast<std::size_t>(incumbent);
    std::vector<ui> best;
    struct Seed { int vertex; std::size_t degree; };
    std::array<Seed, 10> seeds;
    std::size_t count = 0;
    for (int u = 0; u < static_cast<int>(graph.vertex_count()); ++u) {
        const auto degree = graph.degree(u);
        if (count == seeds.size() && degree <= seeds.back().degree) continue;
        auto position = count < seeds.size() ? count++ : count - 1;
        // Vertices arrive in ID order, so keep earlier IDs on equal degree.
        while (position > 0 && degree > seeds[position - 1].degree) {
            seeds[position] = seeds[position - 1];
            --position;
        }
        seeds[position] = {u, degree};
    }
    for (std::size_t i = 0; i < count; ++i) {
        const int root = seeds[i].vertex;
        if (seeds[i].degree + 1 <= lower_bound) continue;
        const auto row = graph.neighbors(root);
        std::vector<ui> candidate = greedy(graph, root, std::vector<ui>(row.begin(), row.end()), k, graph.vertex_count());
        if (candidate.size() > lower_bound) {
            lower_bound = candidate.size();
            best = std::move(candidate);
        }
    }
    return best;
}

std::vector<ui> mapToOriginalIds(const std::vector<ui>& original, std::vector<ui> local)
{
    for (ui& u : local) u = original[u];
    return local;
}

class KPlexSolver {
public:
    KPlexSolver(Graph& graph, int k);
    Result run();

private:
    std::optional<ResidualGraph> preprocess(std::vector<ui>& order);
    void updateRanks(const std::vector<ui>& order);
    void remapOrder(const std::vector<int>& mapping, std::vector<ui>& order, std::size_t count);
    void reduceAndRebuild(ResidualGraph& live, std::vector<ui>& order,
                          std::chrono::nanoseconds& reduce_time, std::chrono::nanoseconds& rebuild_time);
    void searchEgoNeighborhoods(const ResidualGraph& live, const std::vector<ui>& order);
    void searchTwoHopNeighborhoods(const ResidualGraph& live, const std::vector<ui>& order);
    void searchAnchor(const ResidualGraph& live, int root, ResidualGraph::RootHopWorkspace& workspace);
    bool searchRooted(const MatrixGraph& graph, std::size_t target);
    bool branch(const MatrixGraph& graph, std::vector<ui>& C, std::vector<ui>& S,
                std::size_t target, std::size_t depth);

    Graph& graph_;
    int k_;
    const std::size_t search_floor_;
    std::size_t lb_ = search_floor_; // The greater of the floor and the current witness size.
    MatrixGraph::Workspace matrix_workspace_;
    std::vector<ui> C_, S_;
    std::deque<std::vector<ui>> C_buffers_;
    TargetDomainWorkspace target_domain_;
    Result result_;
    std::vector<int> index_, rank_;
    std::vector<ui> input_ids_;
};

KPlexSolver::KPlexSolver(Graph& graph, int k)
    : graph_(graph), k_(k), search_floor_(static_cast<std::size_t>(2LL * k - 2)) {}

Result KPlexSolver::run()
{
    const Timer solve_timer;
    {
        const Timer preprocess_timer;
        std::vector<ui> order;
        auto residual = preprocess(order);
        auto& stats = result_.stats;
        const auto& prep = stats.prep;
        stats.ctcp_time = prep.core + prep.core_rebuild + prep.ctcp_first + prep.rebuild_first
                        + prep.ctcp_second + prep.rebuild_second + prep.ctcp_third + prep.rebuild_third;
        stats.preprocess_time = preprocess_timer.elapsed() - stats.ctcp_time;

        if (residual) {
            ResidualGraph::RootHopWorkspace root_hops(residual->count());
            std::size_t suffix_size = 0;
            // i.e. framework
            for (auto it = order.rbegin(); it != order.rend(); ++it) {
                if (++suffix_size <= lb_) continue;
                searchAnchor(*residual, *it, root_hops);
                if (result_.best.size() == static_cast<std::size_t>(stats.global_ub)) break;
            }
        }
    }
    graph_ = Graph{}; // Release the input graph on early exits too.
    result_.stats.solve_time = solve_timer.elapsed();
    result_.meets_threshold = result_.best.size() > search_floor_;
    return std::move(result_);
}

std::optional<ResidualGraph> KPlexSolver::preprocess(std::vector<ui>& order)
{
    auto& best = result_.best;
    auto& stats = result_.stats;
    auto& prep = stats.prep;
    const int n = static_cast<int>(graph_.vertex_count());

    best.resize(std::min(n, k_));
    std::iota(best.begin(), best.end(), 0);
    lb_ = std::max(lb_, best.size());
    if (n <= k_) {
        prep.initial_lb = stats.degen_lb = stats.ego_lb = prep.two_hop_lb = stats.global_ub = n;
        return std::nullopt;
    }

    {
        const Timer timer;
        auto candidate = maxDegreeHeuristic(graph_, k_, k_);
        if (candidate.size() > best.size()) {
            best = std::move(candidate);
            lb_ = std::max(lb_, best.size());
        }
        prep.max_degree = timer.elapsed();
    }
    prep.initial_lb = stats.degen_lb = stats.ego_lb = prep.two_hop_lb = static_cast<int>(best.size());
    stats.global_ub = static_cast<int>(std::min<std::size_t>(n, lb_));
    if (static_cast<std::size_t>(n) <= lb_) return std::nullopt;

    {
        const Timer core_timer;
        const auto mapping = coreMapping(graph_, static_cast<int>(lb_) + 1 - k_);
        prep.core = core_timer.elapsed();
        const Timer timer;
        if (mapping.empty()) {
            input_ids_.resize(n);
            std::iota(input_ids_.begin(), input_ids_.end(), 0);
        } else {
            for (int u = 0; u < n; ++u) if (mapping[u] >= 0) input_ids_.push_back(u);
            graph_.compact(mapping);
        }
        prep.core_rebuild = timer.elapsed();
    }
    prep.core_vertices = static_cast<int>(graph_.vertex_count());
    if (graph_.vertex_count() <= lb_) return std::nullopt;

    {
        const Timer timer;
        const auto previous_lb = lb_;
        auto peeled = decompose(graph_, k_);
        if (peeled.suffix.size() > best.size()) {
            best = mapToOriginalIds(input_ids_, std::move(peeled.suffix));
            lb_ = std::max(lb_, best.size());
        }
        stats.degen_lb = stats.ego_lb = prep.two_hop_lb = static_cast<int>(best.size());
        stats.global_ub = std::max(stats.global_ub, peeled.upper);
        prep.degeneracy = timer.elapsed();
        if (lb_ >= static_cast<std::size_t>(stats.global_ub)) return std::nullopt;

        order = std::move(peeled.order);
        // Reuse core numbers computed for the order before allocating triangle state.
        if (lb_ > previous_lb) {
            const Timer core_timer;
            const int min_degree = static_cast<int>(lb_) + 1 - k_;
            int kept = 0;
            for (auto& core : peeled.core) core = core >= min_degree ? kept++ : -1;
            prep.core += core_timer.elapsed();
            if (static_cast<std::size_t>(kept) < graph_.vertex_count()) {
                const Timer rebuild_timer;
                graph_.compact(peeled.core);
                remapOrder(peeled.core, order, kept);
                prep.core_rebuild += rebuild_timer.elapsed();
            }
        }
    }
    prep.core_vertices = static_cast<int>(graph_.vertex_count());
    if (graph_.vertex_count() <= lb_) return std::nullopt;

    updateRanks(order);
    const Timer ctcp_setup_timer;
    ResidualGraph live(std::move(graph_));
    const auto ctcp_setup = ctcp_setup_timer.elapsed();
    reduceAndRebuild(live, order, prep.ctcp_first, prep.rebuild_first);
    prep.ctcp_first += ctcp_setup;
    prep.first_ctcp_vertices = live.count();
    if (static_cast<std::size_t>(live.count()) <= lb_) return std::nullopt;

    const auto upper = static_cast<std::size_t>(stats.global_ub);

    {
        const Timer timer;
        searchEgoNeighborhoods(live, order);
        prep.one_hop = timer.elapsed();
        stats.ego_lb = prep.two_hop_lb = static_cast<int>(best.size());
    }
    if (lb_ >= upper) return std::nullopt;

    reduceAndRebuild(live, order, prep.ctcp_second, prep.rebuild_second);
    prep.second_ctcp_vertices = live.count();
    if (static_cast<std::size_t>(live.count()) <= lb_) return std::nullopt;

    {
        const Timer timer;
        searchTwoHopNeighborhoods(live, order);
        prep.heuristic_two_hop = timer.elapsed();
        prep.two_hop_lb = static_cast<int>(best.size());
    }
    if (lb_ >= upper) return std::nullopt;

    reduceAndRebuild(live, order, prep.ctcp_third, prep.rebuild_third);
    prep.third_ctcp_vertices = live.count();
    if (static_cast<std::size_t>(live.count()) <= lb_) return std::nullopt;
    index_.assign(live.count(), -1);
    return live;
}

void KPlexSolver::updateRanks(const std::vector<ui>& order)
{
    rank_.resize(order.size());
    for (int i = 0; i < static_cast<int>(order.size()); ++i) rank_[order[i]] = i;
}

void KPlexSolver::remapOrder(const std::vector<int>& mapping, std::vector<ui>& order, std::size_t count)
{
    for (int u = 0; u < static_cast<int>(mapping.size()); ++u) {
        if (mapping[u] >= 0) input_ids_[mapping[u]] = input_ids_[u];
    }
    input_ids_.resize(count);
    auto write = order.begin();
    for (int u : order) if (mapping[u] >= 0) *write++ = mapping[u];
    order.erase(write, order.end());
}

void KPlexSolver::reduceAndRebuild(ResidualGraph& live, std::vector<ui>& order,
                                  std::chrono::nanoseconds& reduce_time, std::chrono::nanoseconds& rebuild_time)
{
    const Timer reduction;
    live.stabilize(static_cast<int>(lb_), k_, rank_);
    reduce_time = reduction.elapsed();
    result_.stats.prep.ctcp_binary_intersections = live.binaryIntersectionCount();

    const Timer rebuild;
    const auto mapping = live.rebuild();
    if (!mapping.empty()) {
        remapOrder(mapping, order, live.count());
        updateRanks(order);
    }
    rebuild_time = rebuild.elapsed();
}

void KPlexSolver::searchEgoNeighborhoods(const ResidualGraph& live, const std::vector<ui>& order)
{
    const int n = live.count();
    std::vector<ept> offsets(n + 1);
    std::vector<ui> forward;
    forward.reserve(live.arcCount() / 2);
    for (int u = 0; u < n; ++u) {
        live.eachNeighbor(u, [&](int v) {
            if (rank_[v] > rank_[u]) forward.push_back(v);
        });
        offsets[u + 1] = forward.size();
    }

    HeuristicGraph ego(n);
    std::vector<ui> vertices;
    auto& prep = result_.stats.prep;
    auto& best = result_.best;
    const auto each_forward = [&](int u, auto visit) {
        for (auto i = offsets[u]; i < offsets[u + 1]; ++i) visit(forward[i]);
    };
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const int u = *it;
        const auto first = offsets[u], last = offsets[u + 1];
        const auto target = lb_;
        if (last - first < target) continue;

        ++prep.one_hop_candidates;
        vertices.assign(forward.begin() + first, forward.begin() + last);
        const int min_degree = static_cast<int>(target) - k_;
        if (!ego.build(vertices, min_degree, target, each_forward)) continue;
        ++prep.one_hop_subgraphs;
        const auto suffix = ego.peelToWitness(k_, target);
        if (suffix.empty()) continue;
        std::vector<ui> candidate{input_ids_[u]};
        for (int x : suffix) candidate.push_back(input_ids_[vertices[x]]);
        best = std::move(candidate);
        lb_ = best.size();
        if (lb_ == static_cast<std::size_t>(result_.stats.global_ub)) break;
    }
}

void KPlexSolver::searchTwoHopNeighborhoods(const ResidualGraph& live, const std::vector<ui>& order)
{
    auto& best = result_.best;
    auto& stats = result_.stats;
    ResidualGraph::RootHopWorkspace work(live.count());
    HeuristicGraph local(live.count());
    const auto each_forward = [&](int u, auto visit) {
        live.eachNeighbor(u, [&](int v) {
            if (rank_[v] > rank_[u]) visit(v);
        });
    };
    std::size_t suffix_size = 0;
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const auto target = lb_ + 1;
        if (++suffix_size < target) continue;
        auto& vertices = live.rootedVertices(*it, rank_, target, k_, work);
        if (vertices.size() < target) continue;
        ++stats.prep.two_hop_candidates;
        if (!local.build(vertices, static_cast<int>(target) - k_, target, each_forward)) continue;
        ++stats.prep.two_hop_subgraphs;
        auto witness = local.peelToWitness(k_, target);
        if (witness.empty()) continue;
        for (ui& u : witness) u = input_ids_[vertices[u]];
        best = std::move(witness);
        lb_ = best.size();
        if (lb_ == static_cast<std::size_t>(stats.global_ub)) break;
    }
}

void KPlexSolver::searchAnchor(const ResidualGraph& live, int root, ResidualGraph::RootHopWorkspace& workspace)
{
    auto& best = result_.best;
    auto& stats = result_.stats;
    ++stats.anchors;

    const auto target = lb_ + 1;
    auto& construction_time = stats.two_hop_time;

    const Timer extraction_timer;
    const auto& original = live.rootedVertices(root, rank_, target, k_, workspace);
    if (original.size() < target) {
        construction_time += extraction_timer.elapsed();
        return;
    }

    for (int i = 0; i < static_cast<int>(original.size()); ++i) index_[original[i]] = i;
    const MatrixGraph local(original.size(), matrix_workspace_, [&](int u, auto visit) {
        live.eachNeighbor(original[u], [&](int v) {
            const int id = index_[v];
            if (id >= 0) visit(id);
        });
    });
    for (int u : original) index_[u] = -1;
    construction_time += extraction_timer.elapsed();

    ++stats.bnb_calls;
    const Timer bnb_timer;
    const bool found = searchRooted(local, target);
    stats.bnb_time += bnb_timer.elapsed();
    if (found) {
        best.resize(S_.size());
        for (std::size_t i = 0; i < S_.size(); ++i) best[i] = input_ids_[original[S_[i]]];
        lb_ = best.size();
    }
}

bool KPlexSolver::searchRooted(const MatrixGraph& graph, std::size_t target)
{
    S_.assign(1, 0);
    C_.resize(graph.vertex_count() - 1);
    std::iota(C_.begin(), C_.end(), 1);
    return branch(graph, C_, S_, target, 0);
}

bool KPlexSolver::branch(const MatrixGraph& graph, std::vector<ui>& C, std::vector<ui>& S,
                         std::size_t target, std::size_t depth)
{
    auto& stats = result_.stats.bnb;
    ++stats.nodes;
    while (true) {
        if (S.size() == target) return true;
        if (S.size() + C.size() < target) return false;

        const Timer reduction_timer;
        // Index in the reduced C, or null if the branch is pruned.
        const auto index = target_domain_.reduce(graph, S, C, k_, target);
        stats.reduction += reduction_timer.elapsed();
        if (!index) return false;

        {
            const Timer branching_timer;
            const auto position = C.begin() + *index;
            const int v = *position;
            *position = C.back();
            C.pop_back();

            if (depth == C_buffers_.size()) C_buffers_.emplace_back();
            auto& new_C = C_buffers_[depth];
            new_C.assign(C.begin(), C.end());
            S.push_back(v);
            stats.branching += branching_timer.elapsed();

            if (branch(graph, new_C, S, target, depth + 1)) return true;
            const Timer backtrack_timer;
            S.pop_back();
            stats.backtracking += backtrack_timer.elapsed();
        }
        ++stats.nodes;
    }
}

} // namespace

Result solve(Graph& graph, int k)
{
    if (k <= 0) throw std::invalid_argument("k must be positive");
    return KPlexSolver(graph, k).run();
}

} // namespace unified
