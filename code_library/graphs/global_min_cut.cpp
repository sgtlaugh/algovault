/***
 *
 * Global Minimum Cut (Stoer-Wagner)
 * Minimum total weight of edges to remove so that an undirected graph splits into two non-empty parts
 *
 * Complexity: O(n^3) time, O(n^2) memory
 *
 * GlobalMinCut g(n): nodes 0 to n - 1, no edges
 * g.add_edge(u, v, w): undirected edge of weight w >= 0, parallel edges add up and self loops are ignored
 * g.min_cut(): {weight, side} for n >= 2, side holds the nodes of one part in increasing order
 *
 * Notes:
 *   - The sum of all weights must fit in a long long
 *   - A disconnected graph has cut weight 0 and side is a union of components
 *   - min_cut() leaves the graph unchanged, so edges can be added and the cut queried again
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct GlobalMinCut{
    int n;
    vector<vector<long long>> adj;

    GlobalMinCut(int n) : n(n), adj(n, vector<long long>(n, 0)) {}

    void add_edge(int u, int v, long long w){
        assert(w >= 0);
        if (u == v) return;
        adj[u][v] += w, adj[v][u] += w;
    }

    /// Each phase orders live nodes by maximum adjacency, cuts the last one off, then merges it into the one before it
    pair<long long, vector<int>> min_cut() const{
        assert(n >= 2);
        auto mat = adj;
        vector<vector<int>> group(n);
        for (int i = 0; i < n; i++) group[i] = {i};
        vector<int> live(n);
        iota(live.begin(), live.end(), 0);
        vector<long long> key(n);
        long long best = LLONG_MAX;
        vector<int> side;

        while (live.size() > 1){
            for (int x : live) key[x] = 0;
            vector<int> rest = live;
            int prev = -1, last = -1;

            while (!rest.empty()){
                int j = 0;
                for (int k = 1; k < (int)rest.size(); k++){
                    if (key[rest[k]] > key[rest[j]]) j = k;
                }
                int sel = rest[j];
                rest[j] = rest.back(), rest.pop_back();
                if (rest.empty() && (key[sel] < best || side.empty())) best = key[sel], side = group[sel];
                prev = last, last = sel;
                for (int x : rest) key[x] += mat[sel][x];
            }

            group[prev].insert(group[prev].end(), group[last].begin(), group[last].end());
            for (int x : live) mat[prev][x] += mat[last][x], mat[x][prev] = mat[prev][x];
            mat[prev][prev] = 0;
            live.erase(find(live.begin(), live.end(), last));
        }

        sort(side.begin(), side.end());
        return {best, side};
    }
};

int main(){
    /***
     *   0 --5-- 1
     *   |       |
     *   1       1
     *   |       |
     *   3 --5-- 2
    ***/
    GlobalMinCut g(4);
    g.add_edge(0, 1, 5), g.add_edge(1, 2, 1), g.add_edge(2, 3, 5), g.add_edge(3, 0, 1);
    auto [weight, side] = g.min_cut();
    assert(weight == 2);
    assert(side == vector<int>({0, 1}) || side == vector<int>({2, 3}));

    /// Queries run on a copy, so edges can be added and the cut asked again
    g.add_edge(1, 2, 10);
    tie(weight, side) = g.min_cut();
    assert(weight == 6);                /// node 0 or node 3 alone: 5 + 1
    assert(side.size() == 1 || side.size() == 3);

    /// A disconnected graph splits along its components for free
    GlobalMinCut islands(5);
    islands.add_edge(0, 1, 7), islands.add_edge(1, 2, 7), islands.add_edge(3, 4, 9);
    assert(islands.min_cut().first == 0);
    return 0;
}
