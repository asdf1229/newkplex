# newkplex

`newkplex` finds a maximum k-plex on undirected simple graphs when the optimum has size at least `2k - 1`. If no solution reaches the threshold, it returns the largest feasible witness found during preprocessing.

The solver stores the input graph in CSR and each anchor's local graph in a packed bit matrix. The rooted search tests whether a solution of size `LB + 1` exists. It filters candidates and chooses branch vertices using the remaining feasible quotas.

## Build and run

Requires a C++17 compiler and CMake 3.16 or newer.

```sh
./build.sh
./build/newkplex -g graph.clq -k 2
```

Replace `graph.clq` with a DIMACS graph or a kPEX-format `.bin` file. Set `-k` to a positive integer.

The solver prints the solution size and vertex IDs to stdout. The `result_status` field on stderr reports `optimal` for a qualifying exact result or `heuristic` for a preprocessing witness.

For a debug build, run `./build.sh debug` and use `./build-debug/newkplex`.
