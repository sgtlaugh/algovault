/***
 *
 * Minimum Cost Circulation
 * Cheapest flow with zero net flow at every node, negative costs and negative cycles allowed
 *
 * Complexity: O(n^3 log(n C)) for C = max |cost|
 *
 * MinCostCirculation g(n): empty graph on nodes 0 to n - 1
 * g.add_edge(u, v, cap, cost): adds u -> v with cap >= 0 and a cost of either sign, returns its id
 * g.solve(): the minimum cost, 0 when no negative cycle exists
 * g.flow(id): flow on edge id in that optimal circulation
 *
 * Notes:
 *   - Self loops and parallel edges are allowed
 *   - n <= 1e4 and |cost| <= 1e9
 *   - The total cost sum(flow * cost) and the capacity sums into and out of each node must fit in long long
 *   - Requires __int128 for the total cost
 *   - Min cost max flow from s to t with negative cycles: add_edge(t, s, sum of caps out of s, -M), M = 1 + sum |cost|
 *       - Max flow is the flow on that edge, min cost is solve() + M * max flow, M must respect the cost limit above
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct MinCostCirculation{
    struct Arc{
        int to, rev;
        long long cap, cost;
    };

    static constexpr long long ALPHA = 4;

    int n;
    vector<vector<Arc>> adj;
    vector<pair<int, int>> pos;
    vector<long long> excess, potential;
    vector<int> cur;

    MinCostCirculation(int n) : n(n), adj(n), excess(n), potential(n), cur(n){
        assert(n <= 10000);
    }

    int add_edge(int u, int v, long long cap, long long cost){
        assert(0 <= u && u < n && 0 <= v && v < n && cap >= 0);
        assert(-1000000000 <= cost && cost <= 1000000000);  /// cost * (n + 1) and its sums must stay in long long
        pos.push_back({u, (int)adj[u].size()});

        /// Scaled by n + 1: a cycle has at most n arcs, so 1-optimality in scaled units leaves no negative cycle
        cost *= n + 1;
        adj[u].push_back({v, (int)adj[v].size() + (u == v), cap, cost});
        adj[v].push_back({u, (int)adj[u].size() - 1, 0, -cost});

        return pos.size() - 1;
    }

    long long solve(){
        long long eps = 0;

        for (auto& arcs : adj){
            for (auto& a : arcs) eps = max(eps, abs(a.cost));
        }

        /// refine saturates every negative arc at once, so an excess reaches minus the capacity out of its node
        vector<long long> cap_in(n), cap_out(n);
        for (auto [u, i] : pos){
            const Arc& a = adj[u][i];
            long long cap = a.cap + adj[a.to][a.rev].cap;
            assert(cap <= LLONG_MAX - cap_out[u] && cap <= LLONG_MAX - cap_in[a.to]);
            cap_out[u] += cap, cap_in[a.to] += cap;
        }

        fill(potential.begin(), potential.end(), 0);
        while (eps > 1){
            eps = max(1LL, eps / ALPHA);
            refine(eps);
        }

        __int128 total = 0;
        for (int id = 0; id < (int)pos.size(); id++){
            auto [u, i] = pos[id];
            total += (__int128)flow(id) * (adj[u][i].cost / (n + 1));
        }

        assert(LLONG_MIN <= total && total <= LLONG_MAX);
        return total;
    }

    long long flow(int id) const{
        auto [u, i] = pos[id];
        const Arc& a = adj[u][i];
        return adj[a.to][a.rev].cap;
    }

    /// Turns the circulation eps-optimal: saturate every negative reduced cost arc, then discharge the excesses FIFO
    void refine(long long eps){
        for (int u = 0; u < n; u++){
            for (auto& a : adj[u]){
                if (a.cap > 0 && reduced_cost(u, a) < 0) push(u, a, a.cap);
            }
        }

        queue<int> active;
        vector<bool> queued(n, false);
        for (int u = 0; u < n; u++){
            cur[u] = 0;
            if (excess[u] > 0) active.push(u), queued[u] = true;
        }

        while (!active.empty()){
            int u = active.front();
            active.pop(), queued[u] = false;
            while (excess[u] > 0){
                if (cur[u] == (int)adj[u].size()) relabel(u, eps);
                Arc& a = adj[u][cur[u]];
                if (a.cap == 0 || reduced_cost(u, a) >= 0){
                    cur[u]++;
                    continue;
                }

                push(u, a, min(excess[u], a.cap));
                if (excess[a.to] > 0 && !queued[a.to]) active.push(a.to), queued[a.to] = true;
            }
        }
    }

    long long reduced_cost(int u, const Arc& a) const{
        return potential[u] + a.cost - potential[a.to];
    }

    void push(int u, Arc& a, long long amount){
        a.cap -= amount, adj[a.to][a.rev].cap += amount;
        excess[u] -= amount, excess[a.to] += amount;
    }

    /// An excess node always has a residual arc: its excess arrived along arcs whose reverses are residual
    void relabel(int u, long long eps){
        long long best = LLONG_MIN;
        for (auto& a : adj[u]){
            if (a.cap > 0) best = max(best, potential[a.to] - a.cost);
        }
        potential[u] = best - eps;
        cur[u] = 0;
    }
};

int main(){
    /// Negative cycles share arc 0 -> 1 of capacity 3: 2 units on 0-1-0 (-3 each) beat 0-1-2-0 (-2 each), 2-3-2 is +1
    MinCostCirculation g(4);
    int e01 = g.add_edge(0, 1, 3, -4), e10 = g.add_edge(1, 0, 2, 1), e12 = g.add_edge(1, 2, 2, 1);
    g.add_edge(2, 0, 2, 1), g.add_edge(2, 3, 5, 2);
    int e32 = g.add_edge(3, 2, 5, -1);
    assert(g.solve() == -8);  /// 2 * -3 + 1 * -2
    assert(g.flow(e01) == 3);
    assert(g.flow(e10) == 2);
    assert(g.flow(e12) == 1);
    assert(g.flow(e32) == 0);

    /// Min cost max flow recipe on the graph of mcmf_spfa.cpp's example: cost 71, flow 10
    MinCostCirculation network(7);
    vector<array<int, 4>> arcs = {{1, 2, 7, 1}, {2, 3, 5, 2}, {3, 6, 8, 3}, {1, 4, 4, 4}, {4, 2, 3, 5}, {4, 5, 2, 4}, {2, 5, 3, 3}, {5, 3, 3, 2}, {5, 6, 5, 1}};
    long long big = 1;
    for (auto [u, v, cap, cost] : arcs) network.add_edge(u, v, cap, cost), big += abs(cost);
    int back = network.add_edge(6, 1, 11, -big);  /// 11 = capacity out of the source 1
    long long cost = network.solve();
    assert(network.flow(back) == 10);
    assert(cost + big * 10 == 71);
    return 0;
}
