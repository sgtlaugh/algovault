/***
 *
 * Edge Coloring
 * Colors the edges so that edges sharing a vertex get different colors
 *
 * Complexity:
 *   - BipartiteEdgeColoring: O(n + m n) expected time, 100 to 170 bytes per edge, 132 MB at m = 1.1e6
 *   - VizingEdgeColoring: O(n m) time, O(n D) memory for maximum degree D
 *
 * BipartiteEdgeColoring g(n_left, n_right): left vertices 0..n_left - 1, right vertices 0..n_right - 1
 * g.add_edge(u, v): edge from left u to right v, parallel edges allowed
 * g.solve(): color of every edge in insertion order, in 0..D - 1, optimal by Konig's theorem
 *
 * VizingEdgeColoring g(n): vertices 0..n - 1, the graph must be simple (no loops, no parallel edges)
 * g.add_edge(u, v): undirected edge
 * g.solve(): color of every edge in insertion order, in 0..D (Misra-Gries), as a D coloring is NP-hard in general
 *
 * Notes:
 *   - Both solve() calls can be repeated after adding more edges
 *   - VizingEdgeColoring allocates n (D + 1) ints, so a star with n = 1e5 needs 40 GB
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct BipartiteEdgeColoring{
    int n_left, n_right;
    vector<array<int, 2>> edges;

    BipartiteEdgeColoring(int n_left, int n_right) : n_left(n_left), n_right(n_right) {}

    void add_edge(int u, int v){
        edges.push_back({u, v});
    }

    vector<int> solve(){
        int m = edges.size(), k = 0;
        vector<int> deg[2] = {vector<int>(n_left), vector<int>(n_right)};

        for (auto& e : edges){
            k = max({k, ++deg[0][e[0]], ++deg[1][e[1]]});
        }

        /// A free color at x always exists below deg(x): candidates[s][x] holds every free one, stale ones pop lazily
        vector<vector<int>> candidates[2];
        for (int s = 0; s < 2; s++){
            for (int d : deg[s]){
                candidates[s].emplace_back(d);
                iota(candidates[s].back().rbegin(), candidates[s].back().rend(), 0);
            }
        }

        /// (side, vertex, color) -> edge or -1, hashed instead of an O(n D) table, 6m slots for at most 4m keys ever
        int bits = 1;
        while ((1LL << bits) < 6LL * m) bits++;
        vector<long long> keys(1LL << bits, -1);  /// apart from table: 12 bytes a slot instead of a padded pair's 16
        vector<int> table(1LL << bits, -1), color(m, -1), path;
        auto slot = [&](int s, int x, int c) -> int& {
            long long key = (s ? (long long)n_left + x : x) * k + c;
            size_t i = (unsigned long long)key * 0x9E3779B97F4A7C15ULL >> (64 - bits);
            while (keys[i] != key && keys[i] != -1) i = (i + 1) & (keys.size() - 1);
            if (keys[i] == -1) keys[i] = key;
            return table[i];
        };
        auto first_free = [&](int s, int x){
            auto& list = candidates[s][x];
            while (slot(s, x, list.back()) != -1) list.pop_back();
            return list.back();
        };

        for (int e = 0; e < m; e++){
            int u = edges[e][0], v = edges[e][1], a = first_free(0, u), b = first_free(1, v);
            if (slot(1, v, a) != -1){
                /// The a/b path from v enters left vertices by a edges, so it never reaches u where a is free
                path.clear();
                int side = 1, x = v, c = a;
                for (; slot(side, x, c) != -1; side ^= 1, c ^= a ^ b){
                    int f = slot(side, x, c);
                    path.push_back(f);
                    x = edges[f][side ^ 1];
                }
                /// The path's far end loses color c ^ a ^ b, the only color the inversion frees apart from a at v
                candidates[side][x].push_back(c ^ a ^ b);

                for (int f : path){
                    for (int s = 0; s < 2; s++) slot(s, edges[f][s], color[f]) = -1;
                }
                for (int f : path){
                    color[f] ^= a ^ b;
                    for (int s = 0; s < 2; s++) slot(s, edges[f][s], color[f]) = f;
                }
            }
            color[e] = a;
            slot(0, u, a) = slot(1, v, a) = e;
        }

        return color;
    }
};

struct VizingEdgeColoring{
    int n;
    vector<array<int, 2>> edges;

    VizingEdgeColoring(int n) : n(n) {}

    void add_edge(int u, int v){
        assert(u != v);
        edges.push_back({u, v});
    }

    vector<int> solve(){
        int m = edges.size(), k = 1;
        vector<int> deg(n);

        /// A parallel edge breaks the fan rotation: it reads past adj and gives both copies one color
        vector<pair<int, int>> pairs;
        for (auto& e : edges) pairs.push_back(minmax(e[0], e[1]));
        sort(pairs.begin(), pairs.end());
        assert(adjacent_find(pairs.begin(), pairs.end()) == pairs.end());

        for (auto& e : edges){
            k = max({k, ++deg[e[0]] + 1, ++deg[e[1]] + 1});
        }

        /// adj[x * k + c]: neighbor of x through color c or -1, flat since hashing it ran 14x slower on dense graphs
        vector<int> adj((size_t)n * k, -1), free_color(n), fan(k + 1), fan_color(k + 1), seen;
        auto at = [&](int x, int c) -> int& { return adj[(long long)x * k + c]; };

        for (auto& e : edges){
            int u = e[0], v = e[1], c = free_color[u], d, len = 0;
            fan[0] = v;
            seen.assign(k, 0);
            while (d = free_color[v], !seen[d] && (v = at(u, d)) != -1){
                seen[d] = ++len;
                fan_color[len] = d, fan[len] = v;
            }

            /// Inverts the c/d path starting at u, which recolors u's d edge (fan[seen[d]], if any) to c
            fan_color[seen[d]] = c;
            int end = u;
            for (int x = u, cd = d; x != -1; cd ^= c ^ d, x = at(x, cd)){
                swap(at(x, cd), at(x, cd ^ c ^ d));
                end = x;
            }

            /// Rotates the fan until its current tip has d free, then colors the tip's edge d
            int i = 0;
            while (at(fan[i], d) != -1){
                int left = fan[i], right = fan[++i], f = fan_color[i];
                at(u, f) = left, at(left, f) = u;
                at(right, f) = -1;
                free_color[right] = f;
            }
            at(u, d) = fan[i], at(fan[i], d) = u;

            for (int y : {fan[0], u, end}){
                free_color[y] = 0;
                while (at(y, free_color[y]) != -1) free_color[y]++;
            }
        }

        vector<int> color(m, 0);
        for (int i = 0; i < m; i++){
            while (at(edges[i][0], color[i]) != edges[i][1]) color[i]++;
        }

        return color;
    }
};

int main(){
    /// The path left 0 - right 0 - left 1 - right 1 has max degree 2, so its colors alternate
    BipartiteEdgeColoring path(2, 2);
    path.add_edge(0, 0);
    path.add_edge(1, 0);
    path.add_edge(1, 1);
    vector<int> color = path.solve();
    assert(color[0] != color[1]);
    assert(color[0] == color[2]);

    /// A triangle needs D + 1 = 3 colors, the most Vizing ever uses
    VizingEdgeColoring triangle(3);
    triangle.add_edge(0, 1);
    triangle.add_edge(1, 2);
    triangle.add_edge(2, 0);
    color = triangle.solve();
    sort(color.begin(), color.end());
    assert((color == vector<int>{0, 1, 2}));

    return 0;
}
