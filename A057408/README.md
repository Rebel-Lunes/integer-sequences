# Six proposed corrections to OEIS A057408

An independent enumeration of [OEIS A057408](https://oeis.org/A057408) agrees with the [OEIS b-file](https://oeis.org/A057408/b057408.txt) for all 24 terms from $n=18$ through $41$. **The six entries from $n=42$ through $47$ are too small.** The comparison uses the b-file retrieved on December 29, 2026. The [comparison table](A057408_comparison.csv) preserves the values retrieved on that date.

| $n$ | OEIS b-file | Recomputed $a(n)$ |
|---:|---:|---:|
| 42 | 9337759622808340364 | **9337759651196751792** |
| 43 | 40272266647158492272 | **40272268178941272948** |
| 44 | 173058679302930220780 | **173058722416562767704** |
| 45 | 741204392161621348072 | **741205235730392414392** |
| 46 | 3164877953285553349318 | **3164890854461093384296** |
| 47 | 1347575550865145484765 | **13475919912134504545480** |

The [proposed replacement b-file](b057408.txt) contains all 30 terms. The [C++17 program](a057408.cpp) computes them without reading either data file.

## What the sequence counts

A figure consists of $n$ edge-connected unit squares on the square lattice. Its boundary consists of one outer polygon and three hole boundaries, all simple and pairwise disjoint. The area counts occupied squares, excluding the holes. Two figures count as the same if one is a translate of the other. Rotations and reflections count separately whenever they give distinct translation classes.

Let $w$ be the shorter side of the smallest axis-aligned rectangle containing a figure, and let $H$ be the longer side. Write $A_w(n)$ for the number of figures of area $n$ with width $w$.

## Evidence for a width cutoff

Summing **only widths 3 through 16** reproduces every b-file entry from $n=18$ through $46$, including the five undercounts at $42$ through $46$. The following table gives the contributions from wider boxes. Each row sums to the amount that must be added to the subtotal through width 16.

| $n$ | $A_{17}(n)$ | $A_{18}(n)$ | $A_{19}(n)$ |
|---:|---:|---:|---:|
| 42 | 28388411428 | 0 | 0 |
| 43 | 1531782780676 | 0 | 0 |
| 44 | 42989551752532 | 124080794392 | 0 |
| 45 | 836544360308420 | 7024410757900 | 0 |
| 46 | 12694141445288436 | 206493528452714 | 540566293828 |
| 47 | 160169586863031312 | 4201865272761768 | 32030913904748 |

At $n=47$ there is a second discrepancy. The subtotal through width 16 is `13475755508651454847652`. Removing its final digit, `2`, gives the exact b-file entry, `1347575550865145484765`. Restoring that digit and adding the wider boxes gives

$$
13475755508651454847652 + 164403483049697828
= 13475919912134504545480.
$$

These equalities suggest that the original calculation omitted widths above 16 and that the last entry subsequently lost a digit. The numerical evidence alone cannot establish how the table was produced.

There is also a quick parity check on the last entry. A figure fixed up to translation by a quarter-turn has groups of four cells and at most one central cell. Its area is therefore 0 or 1 modulo 4. Since $47\equiv3\pmod4$, rotation partitions the area-47 figures into orbits of size two or four. The b-file's odd value is impossible.

## Why the first discrepancy occurs at area 42

Let $R$ and $C$ be the total numbers of maximal occupied runs in the rows and columns, respectively. Let $Q$ count fully occupied $2\times2$ blocks. For a connected figure with $h$ holes, draw a vertex at each cell center and join centers of cells that share an edge.

This planar graph has $n$ vertices and $(n-R)+(n-C)$ edges. Its bounded faces consist of the $Q$ unit squares from full blocks and one face for each hole. The boundary condition rules out contacts through a single corner. Euler's formula gives

$$
n=R+C+Q+h-1.
$$

Every row of the bounding box contains an occupied cell. Each hole supplies at least one gap between occupied runs in some row, and distinct holes cannot share a gap. Thus $R\ge H+h$. The column argument gives $C\ge w+h$. For three holes,

$$
n\ge H+w+8\ge 2w+8.
$$

Consequently, widths 17, 18 and 19 first become possible at areas 42, 44 and 46. Width 20 requires at least 48 cells.

**The bound is sharp.** Start with a rectangle of three rows and seven columns. Remove cells 2, 4 and 6 from the middle row, leaving 18 occupied cells and three single-cell holes. Extend the top row 10 cells to the right and the leftmost column 14 cells downward. The resulting figure has a tight $17\times17$ box and area $18+10+14=42$. Using extensions of $w-7$ and $w-3$ cells gives area $2w+8$ for every $w\ge7$.

## Enumeration method

The program sweeps a rectangle one cell at a time in row order. It combines partial figures that have the same information along the boundary between processed and unprocessed cells, called the frontier. For each state it stores a count for each possible area.

- **Boundary simplicity.** The program rejects either $2\times2$ pattern in which exactly two diagonally opposite cells are occupied. Such a pattern would make two boundary arcs meet at a vertex.
- **Connectivity.** The state records which occupied frontier cells are connected through the processed region. If a component leaves the frontier, no later cell can connect to it. The program therefore rejects that continuation.
- **Holes.** When a new occupied cell has occupied neighbors immediately above and to the left, it either joins two components or completes a cycle. If those neighbors are already connected, an occupied northwest cell completes a full $2\times2$ block. An empty northwest cell closes a hole.
- **Bounding box.** The first row must be occupied. At the end of each row with $H\ge w$, the program counts states that touch both vertical sides, have a single component and have closed exactly three holes. The current row supplies the bottom edge. A nonsquare box receives weight two to include its transposed orientation. A square box receives weight one.

The sweep covers $3\le w\le19$ and $w\le H\le39-w$. It discards a partial figure when a lower bound on the cells needed to finish it would put its area above 47. The comments above `bound` in the source explain the estimate. The program checks additions to the stored counts for overflow and accumulates the totals in unsigned 128-bit integers.

## Reproducing the results

Keep the report, source, CSV and proposed b-file in the same directory. With GCC and OpenMP, run

```sh
g++ -O3 -std=c++17 -fopenmp a057408.cpp -o a057408
export OMP_NUM_THREADS=6
./a057408 > computed.txt
diff -u b057408.txt computed.txt
```

A successful comparison produces no diff. The program writes progress to standard error. For a single-threaded build with Apple Clang, use `clang++ -O3 -std=c++17 a057408.cpp -o a057408`.

To isolate the corrections, pass the desired widths as arguments.

```sh
./a057408 3 4 5 6 7 8 9 10 11 12 13 14 15 16 > through-16.txt
./a057408 17 18 19 > wider.txt
```

The [CSV](A057408_comparison.csv) gives the count for every width, the subtotal through width 16, and both versions of every term. Read the large integers as text or arbitrary-precision integers to preserve all digits.

### Checks performed

The width counts sum to the proposed b-file at all 30 indices. Every contribution with $2w+8>n$ is zero. The following additional check gave identical results at every index for the combined widths 3 through 10.

```sh
g++ -O3 -std=c++17 -fopenmp -DNO_PRUNE a057408.cpp -o unpruned
./a057408 3 4 5 6 7 8 9 10 > small.txt
./unpruned 3 4 5 6 7 8 9 10 > small-unpruned.txt
diff -u small.txt small-unpruned.txt
```

Both builds share the same cell transitions. This check tests the effect of pruning on the smaller widths. The larger widths were computed with pruning enabled.

## Reference

Anthony J. Guttmann, Iwan Jensen, Ling Heng Wong and Ian G. Enting, [*Punctured polygons and polyominoes on the square lattice*](https://doi.org/10.1088/0305-4470/33/9/303), *Journal of Physics A* **33** (2000), 1735–1764. See [Section 2.1 of the preprint](https://arxiv.org/pdf/cond-mat/0003441#page=4) for the finite-lattice method for punctured polygons.
