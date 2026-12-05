# newkplex

`newkplex` is an exact solver for the maximum k-plex problem on undirected simple graphs.

## Build and run

Requires a C++17 compiler and CMake 3.16 or newer.

```sh
./build.sh
./build/newkplex -g graph.clq -k 2
```

Replace `graph.clq` with the path to a DIMACS graph or a kPEX-format `.bin` file. Set `-k` to a positive integer.

For a debug build, run `./build.sh debug` and use `./build-debug/newkplex`.
