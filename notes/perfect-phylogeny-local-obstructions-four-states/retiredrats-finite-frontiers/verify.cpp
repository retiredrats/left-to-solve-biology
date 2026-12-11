#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
// A character is an unordered partition of the leaves. A column mask stores
// the characters displayed by the reference tree. Leaf 0 anchors the root.
using U = uint64_t;
using Part = array<int, 5>;
#ifndef MASK_WORDS
#define MASK_WORDS 20
#endif
constexpr int Words = MASK_WORDS;
using Mask = array<U, Words>;
int n, r, full, root, base_count, active_words;
vector<Part> parts;
vector<long long> support;
vector<int> base_columns;
vector<Mask> split_accepts;
vector<vector<pair<int, int>>> children;
U key(Part p) {
  sort(p.begin(), p.end());
  U v = 0;
  for (int s : p)
    v = (v << n) | s;
  return v;
}
bool allowed(const Part &p, int s) {
  int cross = 0;
  for (int b : p)
    if ((b & s) && (b & (full ^ s)) && ++cross > 1)
      return false;
  return true;
}
void enumerate(Part &p, int t, int used) {
  if (t == n) {
    parts.push_back(p);
    return;
  }
  for (int j = 0; j < min(r, used + 1); j++) {
    p[j] |= 1 << t;
    enumerate(p, t + 1, max(used, j + 1));
    p[j] ^= 1 << t;
  }
}
long long count_trees(const Part &p) {
  vector<long long> w(full + 1);
  for (int s = 2; s <= root; s += 2) {
    if ((s & (s - 1)) == 0) {
      w[s] = 1;
      continue;
    }
    if (!allowed(p, s))
      continue;
    for (auto [a, b] : children[s])
      w[s] += w[a] * w[b];
  }
  return w[root];
}
int pop(const Mask &a) {
  int out = 0;
  for (int j = 0; j < active_words; j++)
    out += __builtin_popcountll(a[j]);
  return out;
}
bool subset(const Mask &a, const Mask &b) {
  for (int j = 0; j < active_words; j++)
    if (a[j] & ~b[j])
      return false;
  return true;
}
Mask both(const Mask &a, const Mask &b) {
  Mask out{};
  for (int j = 0; j < active_words; j++)
    out[j] = a[j] & b[j];
  return out;
}
// Intersecting with another mask preserves inclusion. Subsets of an already
// attainable mask may therefore be discarded at every rooted cluster.
void insert_max(vector<Mask> &ant, const Mask &m) {
  for (const Mask &e : ant)
    if (subset(m, e))
      return;
  ant.erase(remove_if(ant.begin(), ant.end(),
                      [&](const Mask &e) { return subset(e, m); }),
            ant.end());
  ant.push_back(m);
}
vector<Mask> root_frontier(const Part &p, const Mask &eligible) {
  vector<vector<Mask>> f(full + 1);
  for (int s = 2; s <= root; s += 2) {
    if ((s & (s - 1)) == 0) {
      f[s].push_back(eligible);
      continue;
    }
    if (!allowed(p, s))
      continue;
    Mask upper = both(split_accepts[s], eligible);
    auto &frontier = f[s];
    bool maximal = false;
    for (const auto [a, b] : children[s]) {
      if (f[a].empty() || f[b].empty())
        continue;
      for (const Mask &l : f[a]) {
        auto partial = both(upper, l);
        bool skip = false;
        for (const Mask &x : frontier)
          if (subset(partial, x)) {
            skip = true;
            break;
          }
        if (skip)
          continue;
        for (const Mask &rr : f[b]) {
          Mask out = both(partial, rr);
          if (out == upper) {
            frontier.clear();
            frontier.push_back(upper);
            maximal = true;
            break;
          }
          insert_max(frontier, out);
        }
        if (maximal)
          break;
      }
      if (maximal)
        break;
    }
  }
  return std::move(f[root]);
}
// Search for a minimal hitting set with at least the requested size.
// A selected column must keep at least one private row at every extension.
vector<int> cover_witness;
using SmallBits = vector<uint64_t>;

bool large_cover(const vector<SmallBits> &rows, const SmallBits &chosen,
                 SmallBits available, const vector<int> &selected,
                 int threshold) {
  const unsigned words = chosen.size();
  vector<int> missed;
  vector<SmallBits> destructive(selected.size());
  for (unsigned h = 0; h < rows.size(); ++h) {
    const auto &row = rows[h];
    int owner = -1;
    for (unsigned w = 0; w < words; ++w) {
      uint64_t hit = row[w] & chosen[w];
      if (!hit)
        continue;
      if (owner >= 0 || (hit & (hit - 1))) {
        owner = -2;
        break;
      }
      owner = int(64 * w + __builtin_ctzll(hit));
    }
    if (owner == -1) {
      missed.push_back(h);
      continue;
    }
    if (owner < 0)
      continue;
    auto slot =
        find(selected.begin(), selected.end(), owner) - selected.begin();
    auto &excluded = destructive[slot];
    if (excluded.empty())
      excluded = row;
    else
      for (unsigned w = 0; w < words; ++w)
        excluded[w] &= row[w];
  }
  for (const auto &bad : destructive) {
    if (bad.empty())
      return false;
    for (unsigned w = 0; w < words; ++w)
      available[w] &= ~bad[w];
  }
  if (selected.size() + missed.size() < (unsigned)threshold)
    return false;
  if (missed.empty()) {
    cover_witness = selected;
    return true;
  }
  int rank = 64 * words + 1;
  SmallBits pivot(words);
  for (int h : missed) {
    int count = 0;
    for (unsigned w = 0; w < words; ++w)
      count += __builtin_popcountll(rows[h][w] & available[w]);
    if (count == 0)
      return false;
    if (count < rank) {
      rank = count;
      for (unsigned w = 0; w < words; ++w)
        pivot[w] = rows[h][w] & available[w];
    }
  }
  for (unsigned w = 0; w < words; ++w)
    while (pivot[w]) {
      uint64_t bit = pivot[w] & -pivot[w];
      pivot[w] ^= bit;
      available[w] ^= bit;
      SmallBits next = chosen;
      next[w] |= bit;
      auto enlarged = selected;
      enlarged.push_back(64 * w + __builtin_ctzll(bit));
      if (large_cover(rows, next, available, enlarged, threshold))
        return true;
    }
  return false;
}

#ifdef SECOND_COVER
// The second decision procedure carries the set of rows hit zero times and
// exactly once. It does not use the first solver's destructive-column pruning.
bool transpose_search(const vector<vector<int>> &row_columns,
                      const vector<SmallBits> &column_rows,
                      const SmallBits &unhit, const SmallBits &once,
                      vector<bool> available, vector<int> &selected,
                      int target) {
  for (int c : selected) {
    bool private_row = false;
    for (size_t w = 0; w < once.size(); ++w)
      private_row |= bool(once[w] & column_rows[c][w]);
    if (!private_row)
      return false;
  }
  int open_count = 0;
  for (auto word : unhit)
    open_count += __builtin_popcountll(word);
  if (int(selected.size()) + open_count < target)
    return false;
  if (open_count == 0)
    return true;
  vector<int> pivot;
  bool first = true;
  for (size_t w = 0; w < unhit.size(); ++w) {
    for (auto bits = unhit[w]; bits; bits &= bits - 1) {
      int row = 64 * w + __builtin_ctzll(bits);
      vector<int> choices;
      for (int c : row_columns[row])
        if (available[c])
          choices.push_back(c);
      if (choices.empty())
        return false;
      if (first || choices.size() < pivot.size()) {
        pivot = std::move(choices);
        first = false;
      }
    }
  }
  for (int c : pivot) {
    available[c] = false;
    SmallBits next_unhit(unhit.size()), next_once(once.size());
    for (size_t w = 0; w < unhit.size(); ++w) {
      auto h = column_rows[c][w];
      next_unhit[w] = unhit[w] & ~h;
      next_once[w] = (once[w] & ~h) | (unhit[w] & h);
    }
    selected.push_back(c);
    bool found = transpose_search(row_columns, column_rows, next_unhit,
                                  next_once, available, selected, target);
    selected.pop_back();
    if (found)
      return true;
  }
  return false;
}
bool transposed_decision(const vector<SmallBits> &rows, int columns,
                         int target) {
  const int words = (rows.size() + 63) / 64;
  vector<vector<int>> row_columns(rows.size());
  vector<SmallBits> column_rows(columns, SmallBits(words));
  for (size_t i = 0; i < rows.size(); ++i)
    for (int c = 0; c < columns; ++c)
      if (rows[i][c / 64] & (U(1) << (c % 64))) {
        row_columns[i].push_back(c);
        column_rows[c][i / 64] |= U(1) << (i % 64);
      }
  SmallBits unhit(words, ~U(0));
  if (rows.size() % 64)
    unhit.back() = (U(1) << (rows.size() % 64)) - 1;
  vector<int> selected;
  return transpose_search(row_columns, column_rows, unhit, SmallBits(words),
                          vector<bool>(columns, true), selected, target);
}

#endif

bool compact_decision(const vector<Mask> &rows, const Mask &allowed,
                      int base_count, int target) {
  int n = pop(allowed);
  if (n < target || (int)rows.size() < target)
    return false;
  vector<int> renumber(base_count, -1);
  int count = 0;
  for (int c = 0; c < base_count; c++)
    if (allowed[c / 64] & (1ULL << (c % 64)))
      renumber[c] = count++;
  int words = (n + 63) / 64;
  vector<SmallBits> small(rows.size(), SmallBits(words));
  for (unsigned h = 0; h < rows.size(); h++)
    for (int w = 0; w < Words; w++) {
      for (uint64_t b = rows[h][w]; b; b &= b - 1) {
        int v = renumber[64 * w + __builtin_ctzll(b)];
        small[h][v / 64] |= 1ULL << (v % 64);
      }
    }
  SmallBits avail(words, ~0ULL);
  if (n % 64)
    avail.back() = (1ULL << (n % 64)) - 1;
  bool answer = large_cover(small, SmallBits(words), avail, {}, target);
#ifdef SECOND_COVER
  if (transposed_decision(small, n, target) != answer)
    throw runtime_error("Cover solvers disagree");
#endif
  return answer;
}

void setup(const vector<int> &tree) {
  children.resize(full + 1);
  for (int s = 2; s <= root; s += 2) {
    int z = s ^ (s & -s);
    for (int a = z; a; a = (a - 1) & z)
      children[s].push_back({a, s ^ a});
  }
  Part p{};
  enumerate(p, 0, 0);
  map<array<int, 5>, long long> support_by_sizes;
  for (unsigned i = 0; i < parts.size(); i++) {
    array<int, 5> type;
    for (int j = 0; j < 5; j++)
      type[j] = __builtin_popcount((unsigned)parts[i][j]);
    sort(type.begin(), type.end());
    if (!support_by_sizes.count(type))
      support_by_sizes[type] = count_trees(parts[i]);
    support.push_back(support_by_sizes[type]);
    if (all_of(tree.begin(), tree.end(),
               [&](int s) { return allowed(parts[i], s); }))
      base_columns.push_back(i);
  }
  base_count = base_columns.size();
  active_words = (base_count + 63) / 64;
  if (active_words > Words)
    throw runtime_error("Column mask capacity exceeded");
  split_accepts.resize(full + 1);
  for (int s = 2; s <= root; s += 2)
    for (int j = 0; j < base_count; j++)
      if (allowed(parts[base_columns[j]], s))
        split_accepts[s][j / 64] |= U(1) << (j % 64);
  for (int s = 2; s <= root; s += 2)
    sort(children[s].begin(), children[s].end(), [&](auto a, auto b) {
      return pop(both(split_accepts[a.first], split_accepts[a.second])) >
             pop(both(split_accepts[b.first], split_accepts[b.second]));
    });
}
int main(int argc, char **argv) {
  if (argc != 4 && argc != 5)
    throw runtime_error("Expected SHAPE_FILE STATES MIN_COVER [SAMPLE_ORBIT]");
  ifstream input(argv[1]);
  int aut;
  if (!(input >> n >> aut) || n < 6 || n > 14 || aut < 1)
    throw runtime_error("Invalid shape");
  r = stoi(argv[2]);
  int threshold = stoi(argv[3]);
  if (r < 4 || r > 5 || n * r > 64 || threshold < 1)
    throw runtime_error("Unsupported profile");
  const int sample = argc == 5 ? stoi(argv[4]) : -1;
  full = (1 << n) - 1;
  root = full ^ 1;
  vector<int> tree(n - 3);
  for (int &s : tree)
    if (!(input >> s) || s <= 0 || s >= root || s % 2)
      throw runtime_error("Invalid split");
  setup(tree);
  vector<vector<int>> permutations;
  for (int g = 0; g < aut; g++) {
    vector<int> perm(n), im(full + 1);
    for (int &j : perm)
      if (!(input >> j) || j < 0 || j >= n)
        throw runtime_error("Invalid permutation");
    for (int s = 1; s <= full; s++)
      im[s] = im[s & (s - 1)] | (1 << perm[__builtin_ctz((unsigned)s)]);
    permutations.push_back(std::move(im));
  }
  unordered_map<U, int> index;
  for (unsigned i = 0; i < parts.size(); i++)
    index[key(parts[i])] = i;
  if (index.size() != parts.size())
    throw runtime_error("Partition encoding collision");
  vector<char> seen(parts.size());
  for (int c : base_columns)
    seen[c] = true;
  int orbits = 0, cover_checks = 0;
  for (unsigned i = 0; i < parts.size(); i++)
    if (!seen[i]) {
      const Part &d = parts[i];
      for (auto &im : permutations) {
        Part z{};
        for (int j = 0; j < 5; j++)
          z[j] = im[d[j]];
        seen[index.at(key(z))] = true;
      }
      ++orbits;
      if (sample >= 0 && orbits - 1 != sample)
        continue;
      Mask eligible{};
      for (int j = 0; j < base_count; j++)
        if (support[base_columns[j]] >= support[i])
          eligible[j / 64] |= U(1) << (j % 64);
      auto maximal_masks = root_frontier(d, eligible);
      if (maximal_masks.empty())
        throw runtime_error("No displaying tree for a single character");
      if (sample >= 0) {
        vector<int> pool;
        for (int j = 0; j < base_count; j++)
          if (eligible[j / 64] & (U(1) << (j % 64)))
            pool.push_back(j);
        vector<int> varying;
        for (int j : pool) {
          int hits = 0;
          for (const auto &m : maximal_masks)
            hits += bool(m[j / 64] & (U(1) << (j % 64)));
          if (hits > 0 && hits < (int)maximal_masks.size())
            varying.push_back(j);
        }
        vector<int> selected;
        for (const auto &list : {varying, pool}) {
          if (list.empty())
            continue;
          for (int k = 0; k < 7; k++) {
            int j = list[(size_t)(k * (list.size() - 1) / 6)];
            if (find(selected.begin(), selected.end(), j) == selected.end())
              selected.push_back(j);
            if (selected.size() == 7)
              break;
          }
          if (selected.size() == 7)
            break;
        }
        auto print_part = [&](const Part &p) {
          for (int t = 0; t < n; t++)
            for (int b = 0; b < r; b++)
              if (p[b] & (1 << t))
                cout << char('0' + b);
          cout << "\n";
        };
        print_part(d);
        for (int j : selected)
          print_part(parts[base_columns[j]]);
        set<int> projected;
        for (const auto &m : maximal_masks) {
          int v = 0;
          for (int j = 0; j < (int)selected.size(); j++)
            if (m[selected[j] / 64] & (U(1) << (selected[j] % 64)))
              v |= 1 << j;
          projected.insert(v);
        }
        cout << "PROJECTED";
        for (int v : projected)
          cout << " " << v;
        cout << "\n";
        return 0;
      }
      vector<Mask> rows(maximal_masks.size());
      bool impossible = false;
      for (unsigned v = 0; v < maximal_masks.size(); v++) {
        for (int j = 0; j < active_words; j++)
          rows[v][j] = eligible[j] & ~maximal_masks[v][j];
        if (pop(rows[v]) == 0) {
          impossible = true;
          break;
        }
      }
      if (!impossible) {
        map<vector<int>, int> signatures;
        Mask use{};
        vector<int> decode;
        for (int j = 0; j < base_count; j++)
          if (eligible[j / 64] & (U(1) << (j % 64))) {
            vector<int> h;
            for (unsigned t = 0; t < rows.size(); t++)
              if (rows[t][j / 64] & (U(1) << (j % 64)))
                h.push_back(t);
            if (!h.empty() && signatures.emplace(h, j).second) {
              use[j / 64] |= U(1) << (j % 64);
              decode.push_back(base_columns[j]);
            }
          }
        if ((int)decode.size() >= threshold && (int)rows.size() >= threshold) {
          ++cover_checks;
          for (auto &x : rows)
            for (int j = 0; j < active_words; j++)
              x[j] &= use[j];
          if (compact_decision(rows, use, base_count, threshold)) {
            vector<int> cols{int(i)};
            for (int k : cover_witness)
              cols.push_back(decode[k]);
            cout << "FOUND " << orbits << " " << cols.size() << "\n";
            for (int t = 0; t < n; t++) {
              for (int c : cols)
                for (int j = 0; j < 5; j++)
                  if (parts[c][j] & (1 << t))
                    cout << j + 1;
              cout << "\n";
            }
            return 0;
          }
        }
      }
    }
  if (sample >= 0)
    throw runtime_error("Missing sample orbit");
  cout << "NONE " << orbits << " " << cover_checks << " " << parts.size() << " "
       << base_columns.size() << "\n";
}
