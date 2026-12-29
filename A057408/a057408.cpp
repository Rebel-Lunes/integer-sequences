/*
  Enumeration for OEIS A057408. No tabulated counts are used.

  Build on Linux with
      g++ -O3 -march=native -std=c++17 -fopenmp a057408.cpp -o a057408
  On macOS with Apple Clang, omit -fopenmp for the single-threaded version.
      clang++ -O3 -std=c++17 a057408.cpp -o a057408
  Run the full calculation with
      OMP_NUM_THREADS=6 ./a057408 > computed.txt
  Or supply individual widths, e.g. ./a057408 3 4 5
  Output is the sum over the chosen widths. Progress goes to stderr.
  Widths 15 through 18 account for most of the time and memory.
  Define NO_PRUNE for a much slower cross-check on small widths.

  Each figure is a connected union of square cells with no alternating
  2-by-2 pattern, so its boundary consists of disjoint simple polygons.
  Sweep a tight rectangle of width w and height H >= w in reading order.
  Match both sides, start on the first row and stop after any valid row.
  Non-square rectangles receive weight two for the transposed dimensions.

  Let R and C count occupied runs in all rows and columns, and Q count
  full 2-by-2 blocks. For a connected figure with h holes, Euler gives
       area = R + C + Q + h - 1.
  Indeed the cell adjacency graph has area vertices, 2*area-R-C edges
  and Q+h bounded faces. Each hole requires a separate gap in a row and
  a column, so R >= H+h, C >= w+h. Thus area >= H+w+8 when h=3.

  The three 19-bit fields of a state are occupancy, incoming links and
  outgoing links. Consecutive occurrences of each connected component
  are linked in order. Planarity makes these chains noncrossing.
  Additional bits record side contacts, the previous northwest cell,
  and how many holes have already closed. Each state carries a short
  polynomial in area. A component may never vanish from the frontier.
  A new cell with both predecessors occupied closes a hole precisely
  when those predecessors are already connected and NW is empty.
  When both predecessors and NW are full the new face is a 2-by-2 block.
*/
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
int omp_get_thread_num() { return 0; }
int omp_get_max_threads() { return 1; }
double omp_get_wtime() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}
#endif
using namespace std;
using u = unsigned;
using U = uint64_t;
using Wide = __uint128_t;
constexpr int S = 19;
constexpr u mask = (1u << S) - 1;
constexpr U Lflag = 1ull << 57, Rflag = 1ull << 58, NW = 1ull << 59,
            Hole = 1ull << 60;
string dec(Wide a) {
  if (a < 10)
    return string(1, '0' + a);
  return dec(a / 10) + dec(a % 10);
}
constexpr int N = 47;
using Ans = array<Wide, N + 1>;
template <class T> struct Map {
  struct Ent {
    U key;
    u off;
    uint8_t lo, hi;
  };
  vector<Ent> v;
  vector<T> p;
  vector<u> t;
  u shift;
  Map() { init(1024); }
  void init(u m) {
    shift = 64 - __builtin_ctz(m);
    t.assign(m, 0);
    for (u i = 0; i < v.size(); i++)
      t[slot(v[i].key)] = i + 1;
  }
  u slot(U k) {
    U h = k * 0x9e3779b97f4a7c15ULL;
    u s = ((h ^ (h >> 32)) * 0xd6e8feb86659fd93ULL) >> shift;
    while (t[s] && v[t[s] - 1].key != k)
      s = (s + 1) & (t.size() - 1);
    return s;
  }
  void clear() {
    unsigned used = v.size();
    v.clear();
    p.clear();
    if (t.size() > 16384 && t.size() > 16 * used)
      init(t.size() / 4);
    memset(t.data(), 0, t.size() * sizeof(u));
  }
  void add(U k, int lo, int hi, const T *a) {
    if (v.size() * 2 > t.size())
      init(t.size() * 2);
    u s = slot(k);
    if (!t[s]) {
      t[s] = v.size() + 1;
      v.push_back({k, (u)p.size(), (uint8_t)lo, (uint8_t)hi});
      if (lo == hi)
        p.push_back(*a);
      else
        p.insert(p.end(), a, a + hi - lo + 1);
    } else {
      Ent &e = v[t[s] - 1];
      if (e.lo > lo || e.hi < hi) {
        u q = p.size();
        int l = min<int>(lo, e.lo), r = max<int>(hi, e.hi);
        p.resize(q + r - l + 1);
        copy_n(&p[e.off], e.hi - e.lo + 1, &p[q + e.lo - l]);
        e.off = q;
        e.lo = l;
        e.hi = r;
      }
      T *b = &p[e.off + lo - e.lo];
      for (int i = 0; i <= hi - lo; i++) {
        if (__builtin_add_overflow(b[i], a[i], b + i)) {
          fprintf(stderr, "coefficient overflow\n");
          abort();
        }
      }
    }
  }
};
inline u low(u a) { return a & -a; }
inline u high(u a) { return 1u << (31 - __builtin_clz(a)); }
// locate first or last occurrence of component at b, skipping nested components
inline u last(u b, u in, u out) {
  if (!(b & out))
    return b;
  u stop = (in ^ out) & -(b + b); // opens or closes
  int level = 1;
  while (1) {
    u r = low(stop);
    stop -= r;
    if (in & r) {
      if (!--level)
        return r;
    } else
      level++;
  }
}
inline u first(u b, u in, u out) {
  if (!(b & in))
    return b;
  u stop = (in ^ out) & (b - 1);
  int level = 1;
  while (1) {
    u r = high(stop);
    stop -= r;
    if (out & r) {
      if (!--level)
        return r;
    } else
      level++;
  }
}
// Lower bound for the remaining number of occupied cells.
//
// Regard the frontier as a list of runs. Two occupied cells on
// opposite sides of the kink form separate runs when NW is empty.
// Make one vertex per connected component, with an edge between
// consecutive runs, weighted by the distance between their nearest
// cells. Include travel to each still unreached side. Add an unlimited
// supply of auxiliary loops of cost 3. Let B be the least weight
// of a connected spanning subgraph with cycle rank equal to the
// number of holes still needed.
//
// Noncrossing links make this a cactus. Each time we return to an
// earlier component, a cycle ends. Delete its longest edge to get
// a minimum spanning tree. To realize the required cycle rank put
// back the cheapest deleted edges, using cost-3 loops if cheaper.
// The stack below finds these maxima, ignoring nested cycles that
// have already been dealt with. There is at most one cost-1 edge.
// A cost-1 loop forces an immediate hole. If no hole is allowed,
// that state is dead, so a weaker bound there is harmless.
//
// Why B is admissible
//   Extending a run reduces a distance by at most one. Filling the
//   kink between two separate runs uses the unit edge, contracting
//   it or consuming a loop and closing a hole. Either operation can
//   reduce B by at most one. Starting a new run cannot lower B. It
//   either preserves the frontier, splits a gap into two distances
//   of the same total, or attaches a new end. Reaching an unused side
//   is included in these distances.
//   Skipping cells shortens or removes runs. Removing the last
//   occurrence of a component is forbidden. On deleting an occurrence
//   that is a whole run, any new spanning solution lifts to an old
//   one by replacing a new gap by its two old parts. Surplus cycles
//   can be deleted. The one exception to monotonicity is splitting
//   a run by skipping an internal cell. This creates a cost-2 loop,
//   saving at most one over an auxiliary loop. Charge that saving
//   to the next occupied run start in this row. If there is no such
//   start, the suffix disappears and the net effect is just shortening
//   or removing runs. A split requires a filled cell on the left,
//   so this charge never uses the first run of a new row.
//   Thus we may also charge one for every required new row (in the
//   caller), and one here if a run must start in the current row.
//   In particular, when the left cell is empty and a component occurs
//   only on the unswept side, it must be continued in this row.
inline int bound(u m, u in, u out, U k, int w, u bit) {
  u starts = m & ~(m << 1), ends = m & ~(m >> 1);
  int h = 3 - (k >> 60);
  int cost = 3 * h;
  if (!(k & Lflag))
    cost += __builtin_ctz(m);
  if (!(k & Rflag))
    cost += w - 32 + __builtin_clz(m);
  if (!(k & NW) && (m & bit) && (m & (bit >> 1))) {
    starts |= bit;
    ends |= bit >> 1;
  }
  // count extra run needed for the rest of this row
  u lower = m & (bit - 1);
  if (!lower || (!(m & (bit >> 1)) && (m & ~in & -bit)))
    cost++;
  u right = out & ends;
  if (!right)
    return cost + 32 - __builtin_clz(m) - __builtin_ctz(m) -
           __builtin_popcount(m) + __builtin_popcount(starts) - 1;
  int stack[12], d = 0, disc = 0;
  stack[0] = 0;
  starts &= starts - 1;
  while (starts) {
    u a = low(ends);
    ends -= a;
    u b = low(starts);
    starts -= b;
    int gap = __builtin_ctz(b) - __builtin_ctz(a);
    cost += gap;
    if (a & right)
      stack[++d] = gap;
    else
      stack[d] = max(stack[d], gap);
    if (b & in) {
      int g = stack[d--];
      cost -= g;
      disc += g <= 2;
      if (g == 1)
        cost--;
    }
  }
  cost -= min(h, disc);
  return cost;
}

constexpr int P = 2048;
constexpr int threads = 10;
template <class T> struct Sweep {
  using M = Map<T>;

  // Fixed-size pages move between workers. Recycle pages after each
  // group instead of retaining every bucket at its peak capacity.
  static constexpr unsigned entries = 128;
  static constexpr unsigned coeffs = 512;
  struct Page {
    typename M::Ent v[entries];
    T p[coeffs];
    unsigned nv, np;
    Page *next;
  };
  struct Pool {
    vector<unique_ptr<Page>> owned;
    Page *spare = nullptr;
    Page *take(Page *next) {
      Page *page;
      if (spare) {
        page = spare;
        spare = spare->next;
      } else {
        page = new Page;
        owned.emplace_back(page);
      }
      page->next = next;
      page->nv = page->np = 0;
      return page;
    }
    void put(Page *page) {
      page->next = spare;
      spare = page;
    }
  };
  struct Bundle {
    Page *top = nullptr;
    void append(typename M::Ent e, const T *src, Pool &pool) {
      unsigned n = e.hi - e.lo + 1;
      if (!top || top->nv == entries || top->np + n > coeffs)
        top = pool.take(top);
      e.off = top->np;
      top->v[top->nv++] = e;
      copy_n(src, n, top->p + top->np);
      top->np += n;
    }
    void unpack(M &a, Pool &pool) {
      while (top) {
        Page *page = top;
        top = page->next;
        u base = a.p.size();
        for (unsigned j = 0; j < page->nv; j++) {
          auto e = page->v[j];
          e.off += base;
          a.v.push_back(e);
        }
        a.p.insert(a.p.end(), page->p, page->p + page->np);
        pool.put(page);
      }
    }
  };
  // Group by occupancy outside the next block of columns. This is
  // invariant during the block, so each group can run independently.
  inline unsigned indexof(U key, u omit) {
    u r = (key & mask) & ~omit;
    return (r * 0x9e3779b9u) >> (32 - 11);
  }
  struct Bank {
    Bundle t[threads][P];
  };
  Ans run(int w, int blocks) {
    unique_ptr<Bank> cur(new Bank()), nxt(new Bank());
    M mapA[threads], mapB[threads];
    Pool pools[threads];
    T one = 1;
    cur->t[0][0].append({0, 0, 0, 0}, &one, pools[0]);
    double start = omp_get_wtime();
    size_t total = 0;
    Ans sums[threads] = {};
    int nt = omp_get_max_threads();
    nt = min(nt, threads);
    for (int y = 0; y < N - 8 - w; y++) {
      int limit = N - max(w - 1 - y, 0);
      size_t num = 0;
      for (int phase = 0; phase < blocks; phase++) {
        int begin = w * phase / blocks, xend = w * (phase + 1) / blocks;
        int q = (phase + 1) % blocks;
        u omit = (1u << (w * (q + 1) / blocks)) - (1u << (w * q / blocks));
#pragma omp parallel for num_threads(nt) schedule(dynamic, 4)                  \
    reduction(+ : total, num)
        for (int group = 0; group < P; group++) {
          int tid = omp_get_thread_num();
          auto &ans = sums[tid];
          auto &a = mapA[tid];
          auto &b = mapB[tid];
          a.v.clear();
          a.p.clear();
          for (int t = 0; t < nt; t++)
            cur->t[t][group].unpack(a, pools[tid]);
          if (a.v.empty())
            continue;
          for (int x = begin; x < xend; x++) {
            u bit = 1u << x, left = bit >> 1;
            U flags = (x == 0 ? Lflag : 0) | (x == w - 1 ? Rflag : 0);
            b.clear();
            total += a.v.size();
            for (auto e : a.v) {
              U k = e.key;
              u m = k & mask, in = (k >> S) & mask, out = (k >> (2 * S)) & mask;
              int lo = e.lo, hi = e.hi;
#ifndef NO_PRUNE
              if (m) {
                int mx = limit - bound(m, in, out, k, w, bit);
                if (lo > mx)
                  continue;
                hi = min(hi, mx);
              }
#endif
              auto p = &a.p[e.off];
              bool l = m & left, t = m & bit, nw = k & NW;
              U base = (k & ~NW) | ((t && x + 1 < w) ? NW : 0);
              if (!l || !t || nw) { // empty
                if (!t) {
                  if (m || x != w - 1)
                    b.add(base, lo, hi, p);
                } else if ((in | out) & bit) {
                  u i = in & ~bit, o = out & ~bit;
                  if ((in ^ out) & bit) {
                    if (in & bit) {
                      u r;
                      int d;
                      u avail = (out | in) & (bit - 1);
                      d = 1;
                      while (true) {
                        r = high(avail);
                        avail -= r;
                        if ((out & r) && !--d)
                          break;
                        if (in & r)
                          d++;
                      }
                      o ^= r;
                    } else {
                      u avail = (out | in) & -(bit + bit);
                      int d = 1;
                      while (true) {
                        u r = low(avail);
                        avail -= r;
                        if ((in & r) && !--d) {
                          i ^= r;
                          break;
                        }
                        if (out & r)
                          d++;
                      }
                    }
                  }
                  b.add((base & ~((1ull << (3 * S)) - 1)) | (m ^ bit) |
                            (U(i) << S) | (U(o) << (2 * S)),
                        lo, hi, p);
                }
              }
              if (!l && !t && nw)
                continue; // diagonal only
              if (lo == N)
                continue;
              U z = (base | flags | bit);
              if (l && !t)
                z |= (U(bit) << S) |
                     (U(left) << (2 * S)); // insert into chain after left
              if (l && !t && (out & left))
                z |= U(bit) << (2 * S);
              if (l && t && !nw) {
                if ((out & left) && (in & bit)) {
                  if ((k >> 60) == 3)
                    continue;
                  z += Hole;
                } else {
                  if (out & left)
                    z |= U(last(bit, in, out)) << (2 * S);
                  if (in & bit)
                    z |= U(first(left, in, out)) << S;
                  z |= (U(bit) << S) | (U(left) << (2 * S));
                }
              }
              b.add(z, lo + 1, min(hi + 1, N), p);
            }
            swap(a, b);
          }
          if (xend == w && y + 1 >= w) {
            for (auto e : a.v) {
              U k = e.key;
              if ((k & (Lflag | Rflag)) != (Lflag | Rflag) || (k >> 60) != 3)
                continue;
              u m = k & mask, in = (k >> S) & mask;
              if (__builtin_popcount(m & ~in) == 1)
                for (int j = e.lo; j <= e.hi; j++)
                  ans[j] += Wide(a.p[e.off + j - e.lo]) * (y + 1 == w ? 1 : 2);
            }
          }

          num += a.v.size();
          for (auto e : a.v) {
            auto &target = nxt->t[tid][indexof(e.key, omit)];
            target.append(e, a.p.data() + e.off, pools[tid]);
          }
        }
        swap(cur, nxt);
      }
      fprintf(stderr, "w%d row %d %.2fs, %zu states %zu total\n", w, y + 1,
              omp_get_wtime() - start, num, total);
    }
    Ans res{};
    for (auto &v : sums)
      for (int i = 0; i <= N; i++)
        res[i] += v[i];
    return res;
  }
};
int main(int argc, char **argv) {

  Ans sum{};
  vector<int> widths;
  if (argc == 1) {
    for (int w = 3; w <= 19; w++)
      widths.push_back(w);
  } else
    for (int i = 1; i < argc; i++) {
      int w = atoi(argv[i]);
      if (w < 3 || w > 19 ||
          find(widths.begin(), widths.end(), w) != widths.end()) {
        cerr << "Specify distinct widths from 3 through 19.\n";
        return 1;
      }
      widths.push_back(w);
    }
  for (int w : widths) {
    int blocks = w < 7 ? 1 : (w < 12 ? 2 : (w <= 15 ? 3 : 4));
    Ans a = w <= 14 ? Sweep<Wide>().run(w, blocks) : Sweep<U>().run(w, blocks);
    for (int j = 0; j <= N; j++)
      sum[j] += a[j];
    cerr << "width " << w << ", contribution at 47 = " << dec(a[N]) << "\n";
  }
  for (int j = 0; j < 18; j++)
    assert(sum[j] == 0);
  for (int j = 18; j <= N; j++)
    cout << j << " " << dec(sum[j]) << "\n";
}
