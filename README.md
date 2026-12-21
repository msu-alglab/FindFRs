# FindFRs

FindFRs identifies frequent regions (FRs) in CuttleFish path data.

This version of FindFRs improves memory efficiency versus the previous version. It expects the compressed DeBruijn graph to be built using [Cuttlefish](https://github.com/COMBINE-lab/cuttlefish) with the `-f3` option, which generates `.cf_seq` and `.cf_seg` files containing the graph nodes and paths through the graph.

## Requirements

- C++17 compiler
- CMake 3.16 or newer
- Intel oneAPI Threading Building Blocks (TBB)

On macOS with Homebrew:

```bash
brew install cmake tbb
```

On Ubuntu/Debian:

```bash
sudo apt install cmake g++ libtbb-dev
```

## Build

```bash
cmake -S . -B build
cmake --build build --parallel
```

On macOS with Homebrew, if CMake does not locate TBB:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH="$(brew --prefix tbb)"
cmake --build build --parallel
```

## Run

```bash
./build/findfrs3 <kappa> <alpha> <min_support> <min_avg_length> <cuttlefish_prefix>
```

Arguments:

- `kappa`: maximum distance between supporting occurrences
- `alpha`: minimum fraction of cluster nodes required for support
- `min_support`: minimum number of supporting paths
- `min_avg_length`: minimum average supporting-path length
- `cuttlefish_prefix`: prefix for the input `.cf_seg` and `.cf_seq` files

The output is a FASTA file named:

```text
<cuttlefish_prefix>.ka<kappa>.a<alpha>.ms<min_support>.ml<min_avg_length>.fasta
```

Each record is a distinct FR variant, named `FR<id>_var<variant_id>`. Consecutive nodes are joined only when their oriented labels overlap by `k-1` bases. A non-overlapping pair splits the input path, and FR discovery continues independently on each resulting sequence block. Node orientations are used to verify overlaps and reconstruct the output sequence. Coordinates are not included; use [FRV Mapper](https://github.com/msu-alglab/frv-mapper) to locate the emitted sequences against an original FASTA and generate BED coordinates.

```text
>FR0_var0
ACGT...
```

## Example

The `example/` directory contains a small valid CuttleFish data pair:

```bash
./build/findfrs3 1 0.75 1 1 example/sample
```

This creates `example/sample.ka1.a0.75.ms1.ml1.fasta`.

## Input format

`<prefix>.cf_seg` contains one node and label per line:

```text
1 ACGT
2 CGTA
```

`<prefix>.cf_seq` contains a path name followed by node IDs. Orientations may be included as a suffix (`1+`, `2-`) or as a separate sign token after a node (`1 + 2 -`); unsigned node IDs are treated as forward:

```text
path1 1 2
path2 1 2
```

FindFRs keeps compact oriented boundary signatures from `.cf_seg` while processing paths, then rereads the segment file to reconstruct the final FASTA sequences.
