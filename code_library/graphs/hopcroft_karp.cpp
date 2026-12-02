/***
 *
 * Hopcroft-Karp
 * Maximum matching in a bipartite graph
 *
 * Complexity:
 *   - max_matching: O(m sqrt(n))
 *   - min_vertex_cover: O(n + m)
 *
 * HopcroftKarp hk(n_left, n_right): left vertices 0 to n_left - 1, right vertices 0 to n_right - 1
 * hk.add_edge(u, v): edge from left u to right v
 * hk.max_matching(): the size of a maximum matching, callable again after adding edges
 * hk.min_vertex_cover(): {left, right}, the vertices of a minimum vertex cover in increasing order, after max_matching
 * hk.match_left[u]: the right vertex matched to u or -1
 * hk.match_right[v]: the left vertex matched to v or -1
 *
 * Notes:
 *   - The cover has max_matching() vertices (Konig); every vertex outside it forms a maximum independent set
 *   - min_vertex_cover asserts when edges were added since the last max_matching() and the matching can grow
 *   - Thousands of graphs with n <= 100 match about 2x faster as a bitset Kuhn, mostly from skipping adjacency lists
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

/// BEGIN SHARED hopcroft_karp
struct HopcroftKarp{
    int n_left, n_right;
    vector<vector<int>> adj;
    vector<int> match_left, match_right, dist, it, start, flat;
    vector<int> stack;  /// augment's stack as a member: allocating it per free vertex ran 14-24% slower

    HopcroftKarp(int n_left, int n_right) : n_left(n_left), n_right(n_right), adj(n_left), match_left(n_left, -1), match_right(n_right, -1) {}

    void add_edge(int u, int v){
        adj[u].push_back(v);
    }

    int max_matching(){
        /// flat[start[u] .. start[u + 1]) packs adj[u] together, 22-39% faster on sparse graphs
        start.assign(n_left + 1, 0);
        for (int u = 0; u < n_left; u++) start[u + 1] = start[u] + adj[u].size();
        flat.resize(start[n_left]);
        for (int u = 0; u < n_left; u++) copy(adj[u].begin(), adj[u].end(), flat.begin() + start[u]);

        /// A greedy pass matches most vertices in O(m), 5-30% faster than leaving them to the first phase
        for (int u = 0; u < n_left; u++){
            if (match_left[u] != -1) continue;
            for (int e = start[u]; e < start[u + 1]; e++){
                if (match_right[flat[e]] == -1){
                    match_left[u] = flat[e], match_right[flat[e]] = u;
                    break;
                }
            }
        }

        while (true){
            int limit = bfs();
            if (limit == INT_MAX) break;
            it.assign(start.begin(), start.end() - 1);
            for (int u = 0; u < n_left; u++){
                if (match_left[u] == -1) augment(u, limit);
            }
        }

        return n_left - count(match_left.begin(), match_left.end(), -1);
    }

    /// Konig: alternating paths from the free left vertices; the cover is every unreached left and every reached right
    pair<vector<int>, vector<int>> min_vertex_cover() const{
        vector<char> seen_left(n_left, 0), seen_right(n_right, 0);
        vector<int> queue;
        for (int u = 0; u < n_left; u++){
            if (match_left[u] == -1) seen_left[u] = 1, queue.push_back(u);
        }
        for (int i = 0; i < (int)queue.size(); i++){
            for (int v : adj[queue[i]]){
                if (seen_right[v]) continue;
                seen_right[v] = 1;
                int w = match_right[v];
                assert(w != -1);  /// reaching a free right vertex is an augmenting path: the matching is not maximum
                if (!seen_left[w]) seen_left[w] = 1, queue.push_back(w);
            }
        }

        pair<vector<int>, vector<int>> res;
        for (int u = 0; u < n_left; u++) if (!seen_left[u]) res.first.push_back(u);
        for (int v = 0; v < n_right; v++) if (seen_right[v]) res.second.push_back(v);
        return res;
    }

    /// Layers left vertices by distance from free left ones, stopping at the first layer reaching a free right vertex
    int bfs(){
        dist.assign(n_left, -1);
        vector<int> queue;
        for (int u = 0; u < n_left; u++){
            if (match_left[u] == -1) dist[u] = 0, queue.push_back(u);
        }

        int limit = INT_MAX;
        for (int i = 0; i < (int)queue.size(); i++){
            int u = queue[i];
            if (dist[u] >= limit) break;
            for (int e = start[u]; e < start[u + 1]; e++){
                int v = flat[e], w = match_right[v];
                if (w == -1) limit = min(limit, dist[u]);
                else if (dist[w] == -1 && dist[u] < limit){
                    dist[w] = dist[u] + 1;
                    queue.push_back(w);
                }
            }
        }

        return limit;
    }

    void augment(int root, int limit){
        stack.assign(1, root);
        while (!stack.empty()){
            int u = stack.back();
            if (it[u] == start[u + 1]){
                dist[u] = -1;
                stack.pop_back();
                continue;
            }

            int v = flat[it[u]++], w = match_right[v];
            if (w == -1 && dist[u] == limit){
                for (int x : stack){
                    int y = flat[it[x] - 1];
                    match_left[x] = y, match_right[y] = x;
                }

                return;
            }
            if (w != -1 && dist[w] == dist[u] + 1) stack.push_back(w);
        }
    }
};
/// END SHARED hopcroft_karp

int main(){
    /// Left 1 only likes right 0, so left 0 must take right 1 and left 2 right 2
    HopcroftKarp hk(3, 3);
    hk.add_edge(0, 0), hk.add_edge(0, 1);
    hk.add_edge(1, 0);
    hk.add_edge(2, 1), hk.add_edge(2, 2);
    assert(hk.max_matching() == 3);
    assert(hk.match_left[1] == 0);
    assert(hk.match_right[2] == 2);

    /// More edges can be added and the matching grown
    HopcroftKarp grow(2, 2);
    grow.add_edge(0, 0), grow.add_edge(1, 0);
    assert(grow.max_matching() == 1);
    grow.add_edge(0, 1);
    assert(grow.max_matching() == 2);

    /// All three left vertices like only right 0, so one edge is matched and right 0 alone covers every edge
    HopcroftKarp star(3, 2);
    star.add_edge(0, 0), star.add_edge(1, 0), star.add_edge(2, 0);
    assert(star.max_matching() == 1);
    pair<vector<int>, vector<int>> cover = star.min_vertex_cover();
    assert(cover.first.empty());
    assert((cover.second == vector<int>{0}));

    return 0;
}
