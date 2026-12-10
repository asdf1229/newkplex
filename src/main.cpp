#include "kplex.hpp"
#include "binary_graph.hpp"
#include "detail/timer.hpp"
#include "popl.hpp"

#include <charconv>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <system_error>

namespace {
using Nanoseconds = std::chrono::nanoseconds;

constexpr auto usage =
    "usage: newkplex -g graph.clq|graph.bin -k k\n"
    "       newkplex graph.clq|graph.bin k\n"
    "       newkplex --help";

#ifdef NDEBUG
constexpr auto build_banner = "**** newkplex (Release) build ***";
#else
constexpr auto build_banner = "**** newkplex (Debug) build ***";
#endif

double milliseconds(Nanoseconds time)
{
    return std::chrono::duration<double, std::milli>(time).count();
}

void printProfile(const unified::Stats& s, Nanoseconds read_time)
{
    auto& out = std::cerr;
    const auto other_solve = s.solve_time - s.preprocess_time - s.two_hop_time - s.ctcp_time - s.bnb_time;
    out << std::fixed << std::setprecision(6)
        << "stage_ms read=" << milliseconds(read_time)
        << " preprocess=" << milliseconds(s.preprocess_time)
        << " two_hop=" << milliseconds(s.two_hop_time)
        << " full_residual=0"
        << " ctcp=" << milliseconds(s.ctcp_time)
        << " local_bnb=" << milliseconds(s.bnb_time)
        << " other_solve=" << milliseconds(other_solve)
        << " solve_total=" << milliseconds(s.solve_time) << '\n';

    const auto& prep = s.prep;
    out << "prep_ms max_degree=" << milliseconds(prep.max_degree)
        << " core=" << milliseconds(prep.core)
        << " core_rebuild=" << milliseconds(prep.core_rebuild)
        << " degeneracy=" << milliseconds(prep.degeneracy)
        << " one_hop=" << milliseconds(prep.one_hop)
        << " ctcp_first=" << milliseconds(prep.ctcp_first)
        << " rebuild_first=" << milliseconds(prep.rebuild_first)
        << " heuristic_two_hop=" << milliseconds(prep.heuristic_two_hop)
        << " ctcp_second=" << milliseconds(prep.ctcp_second)
        << " rebuild_second=" << milliseconds(prep.rebuild_second)
        << " ctcp_third=" << milliseconds(prep.ctcp_third)
        << " rebuild_third=" << milliseconds(prep.rebuild_third) << '\n'
        << "prep_stats initial_lb=" << prep.initial_lb << " degen_lb=" << s.degen_lb
        << " one_hop_lb=" << s.ego_lb << " two_hop_lb=" << prep.two_hop_lb
        << " core_vertices=" << prep.core_vertices << " first_ctcp_vertices=" << prep.first_ctcp_vertices
        << " second_ctcp_vertices=" << prep.second_ctcp_vertices
        << " third_ctcp_vertices=" << prep.third_ctcp_vertices
        << " one_hop_candidates=" << prep.one_hop_candidates
        << " one_hop_subgraphs=" << prep.one_hop_subgraphs
        << " two_hop_candidates=" << prep.two_hop_candidates
        << " two_hop_subgraphs=" << prep.two_hop_subgraphs
        << " ctcp_binary_intersections=" << prep.ctcp_binary_intersections
        << " ctcp_marked_intersections=0\n";

    out << "search anchors=" << s.anchors << " two_hop_anchors=" << s.anchors
        << " full_residual_anchors=0"
        << " bnb_calls=" << s.bnb_calls << " tree_nodes=" << s.bnb.nodes
        << "\nbnb_step ms pct_of_local_bnb\n";
    auto step = [&](const char* name, Nanoseconds time) {
        out << name << ' ' << std::setprecision(6) << milliseconds(time) << ' ';
        if (s.bnb_time.count() > 0)
            out << std::setprecision(2) << 100.0 * time.count() / s.bnb_time.count() << "%\n";
        else
            out << "n/a\n";
    };

    const auto& b = s.bnb;
    step("reduction", b.reduction);
    step("branching", b.branching);
    step("backtracking", b.backtracking);
    step("other_bnb", s.bnb_time - b.reduction - b.branching - b.backtracking);
}
} // namespace

int main(int argc, char** argv)
{
    using namespace unified;
    try {
        popl::OptionParser options("Allowed options");
        const auto help = options.add<popl::Switch>("h", "help", "Show this help");
        const auto graph_option = options.add<popl::Value<std::string>>("g", "graph", "Path to the input graph");
        const auto k_option = options.add<popl::Value<std::string>>("k", "k", "Positive integer k for k-plex");

        if (argc <= 1) throw std::invalid_argument(usage);
        options.parse(argc, argv);
        const auto& positional = options.non_option_args();
        if (!options.unknown_options().empty())
            throw std::invalid_argument("unknown option: " + options.unknown_options().front());

        const bool named = graph_option->is_set() || k_option->is_set();
        if (help->is_set()) {
            if (named || !positional.empty())
                throw std::invalid_argument(usage);
            std::cout << build_banner << '\n' << usage << '\n' << options;
            return 0;
        }

        if (named) {
            if (!positional.empty()) throw std::invalid_argument("do not mix named and positional arguments");
            if (!graph_option->is_set() || !k_option->is_set())
                throw std::invalid_argument("both --graph and --k are required");
            if (graph_option->count() > 1 || k_option->count() > 1)
                throw std::invalid_argument("graph and k options may only be specified once");
        } else if (positional.size() != 2) {
            throw std::invalid_argument(usage);
        }
        const std::string graph_path = named ? graph_option->value() : positional[0];
        const std::string k_text = named ? k_option->value() : positional[1];

        int k = 0;
        const auto parsed = std::from_chars(k_text.data(), k_text.data() + k_text.size(), k);
        if (parsed.ec != std::errc{} || parsed.ptr != k_text.data() + k_text.size() || k <= 0)
            throw std::invalid_argument("k must be a positive integer");

        std::cerr << build_banner << '\n';

        const bool binary = binary_graph::has_bin_suffix(graph_path);
        const auto read_text = [&] {
            std::ifstream input(graph_path);
            if (!input) throw std::runtime_error("cannot open input graph");
            return read_dimacs(input);
        };
        const Timer read_timer;
        auto graph = binary ? read_binary(graph_path) : read_text();
        const auto read_time = read_timer.elapsed();

        const auto result = solve(graph, k);
#ifndef NDEBUG
        const bool valid = binary ? verify_binary_kplex(graph_path, k, result.best)
                                  : verify_kplex(read_text(), k, result.best);
        if (!valid) throw std::logic_error("invalid output witness");
#endif
        std::cout << "size " << result.best.size() << "\nvertices";
        for (ui v : result.best) std::cout << ' ' << v + 1;
        std::cout << '\n';
        std::cerr << "result_status=" << (result.meets_threshold ? "optimal" : "heuristic") << '\n';
        printProfile(result.stats, read_time);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

