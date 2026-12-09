#include "../common.h"

#define main library_main
#include "../../code_library/graphs/maxflow.cpp"
#undef main

struct Arc{ int u, v; long long cap; };

long long cut_value(int mask, const vector<Arc>& arcs){
    long long cut = 0;
    for (auto& a : arcs) if ((mask >> a.u & 1) && !(mask >> a.v & 1)) cut += a.cap;
    return cut;
}

/// Max flow = min cut, enumerated over every source side containing src but not sink
long long min_cut(int n, int src, int sink, const vector<Arc>& arcs){
    long long best = LLONG_MAX;
    for (int mask = 0; mask < (1 << n); mask++){
        if (!(mask >> src & 1) || (mask >> sink & 1)) continue;
        best = min(best, cut_value(mask, arcs));
    }

    return best;
}

/// The residual-reachable side is the intersection of every min cut source side
int smallest_min_cut_side(int n, int src, int sink, const vector<Arc>& arcs){
    long long best = min_cut(n, src, sink, arcs);
    int side = (1 << n) - 1;
    for (int mask = 0; mask < (1 << n); mask++){
        if ((mask >> src & 1) && !(mask >> sink & 1) && cut_value(mask, arcs) == best) side &= mask;
    }

    return side;
}

int source_side_mask(int n, const function<bool(int)>& in_source_side){
    int side = 0;
    for (int x = 0; x < n; x++) if (in_source_side(x)) side |= 1 << x;
    return side;
}

/// Source side against the enumerated min cuts, cut edges against the arcs crossing it
void check_cut(const FlowGraph& g, long long value, const vector<Arc>& arcs){
    int side = source_side_mask(g.n, [&](int x){ return g.in_source_side(x); });
    assert(side == smallest_min_cut_side(g.n, g.src, g.sink, arcs));

    long long total = 0;
    auto ids = g.cut_edges();
    for (int id : ids){
        auto& e = g.E[id];
        assert(e.cap > 0 && (side >> e.u & 1) && !(side >> e.v & 1));
        total += e.cap;
    }

    long long crossing = count_if(arcs.begin(), arcs.end(), [&](const Arc& a){ return a.cap > 0 && (side >> a.u & 1) && !(side >> a.v & 1); });
    assert(total == value && (long long)ids.size() == crossing);
}

/// Capacity respected on every edge, conservation everywhere but src and sink
void check_flow(const FlowGraph& g, long long value){
    vector<long long> net(g.n, 0);
    for (size_t id = 0; id < g.E.size(); id += 2){
        auto& e = g.E[id];
        assert(0 <= e.flow && e.flow <= e.cap && g.E[id + 1].flow == -e.flow);
        net[e.u] -= e.flow, net[e.v] += e.flow;
    }
    for (int x = 0; x < g.n; x++){
        if (x == g.src) assert(net[x] == -value);
        else if (x == g.sink) assert(net[x] == value);
        else assert(net[x] == 0);
    }
}

/// Arcs grouped by tail in ascending id order, which fixes the flow found and which hlpp.cpp's arcs must match
void check_arcs(const FlowGraph& g){
    vector<int> order, pos(g.E.size()), start = {0};
    for (int u = 0; u < g.n; u++){
        for (int id = 0; id < (int)g.E.size(); id++) if (g.E[id].u == u) pos[id] = order.size(), order.push_back(id);
        start.push_back(order.size());
    }

    assert(g.start == start && g.edge_id == order);
    for (int i = 0; i < (int)order.size(); i++){
        auto& e = g.E[order[i]];
        assert(g.to[i] == e.v && g.rev[i] == pos[order[i] ^ 1] && g.res[i] == e.cap - e.flow);
    }
}

/// Header recipe: max closure by min cut against every subset that is closed under the forcing pairs
template <typename Graph>
void check_closure(const vector<long long>& weight, const vector<pair<int, int>>& forces){
    int n = weight.size(), src = n, sink = n + 1;
    Graph g(n + 2, src, sink);
    long long positive = 0;
    for (int i = 0; i < n; i++){
        if (weight[i] > 0) g.add_directed_edge(src, i, weight[i]), positive += weight[i];
        else if (weight[i] < 0) g.add_directed_edge(i, sink, -weight[i]);
    }
    for (auto [i, j] : forces) g.add_directed_edge(i, j, LLONG_MAX);
    long long value = positive - g.maxflow();

    auto closed = [&](int mask){
        for (auto [i, j] : forces) if ((mask >> i & 1) && !(mask >> j & 1)) return false;
        return true;
    };
    auto total = [&](int mask){
        long long sum = 0;
        for (int i = 0; i < n; i++) if (mask >> i & 1) sum += weight[i];
        return sum;
    };
    long long best = 0;
    for (int mask = 0; mask < (1 << n); mask++) if (closed(mask)) best = max(best, total(mask));

    int picked = source_side_mask(n, [&](int x){ return g.in_source_side(x); });
    assert(value == best && closed(picked) && total(picked) == best);
}

/// Header recipe: Dinkelbach over closures, returns the densest vertex set it settles on
vector<int> densest_subgraph(int n, const vector<pair<int, int>>& edges){
    int m = edges.size(), src = n + m, sink = n + m + 1;
    vector<int> chosen(n);
    iota(chosen.begin(), chosen.end(), 0);
    long long a = m, b = n;

    while (true){
        FlowGraph g(n + m + 2, src, sink);
        for (int i = 0; i < m; i++){
            g.add_directed_edge(src, n + i, b);
            g.add_directed_edge(n + i, edges[i].first, LLONG_MAX), g.add_directed_edge(n + i, edges[i].second, LLONG_MAX);
        }
        for (int v = 0; v < n; v++) g.add_directed_edge(v, sink, a);
        if (m * b - g.maxflow() <= 0) return chosen;

        chosen.clear();
        for (int v = 0; v < n; v++) if (g.in_source_side(v)) chosen.push_back(v);
        a = count_if(edges.begin(), edges.end(), [&](pair<int, int> e){ return g.in_source_side(e.first) && g.in_source_side(e.second); });
        b = chosen.size();
    }
}

/// Densest subgraph against the best |E(S)| / |S| over every nonempty vertex set, compared as fractions
void check_density(int n, const vector<pair<int, int>>& edges){
    auto induced = [&](int mask){
        return count_if(edges.begin(), edges.end(), [&](pair<int, int> e){ return (mask >> e.first & 1) && (mask >> e.second & 1); });
    };
    long long best_e = 0, best_v = 1;
    for (int mask = 1; mask < (1 << n); mask++){
        long long e = induced(mask), v = __builtin_popcount(mask);
        if (e * best_v > best_e * v) best_e = e, best_v = v;
    }

    int mask = 0;
    for (int v : densest_subgraph(n, edges)) mask |= 1 << v;
    assert(mask && induced(mask) * best_v == best_e * __builtin_popcount(mask));
}

int main(){
    for (long long it = 0; it < stress::scaled(3000); it++){
        int n = stress::rand_int(2, 8), src = stress::rand_int(0, n - 1), sink = (src + stress::rand_int(1, n - 1)) % n;
        long long max_cap = it % 3 ? 10 : 1000000000000000LL;

        FlowGraph g(n, src, sink), limited(n, src, sink);
        DenseFlowGraph dense(n, src, sink), dense_limited(n, src, sink);
        vector<Arc> arcs;
        for (int m = stress::rand_int(0, 20); m; m--){
            int u = stress::rand_int(0, n - 1), v = stress::rand_int(0, n - 1);
            long long cap = stress::rand_int(0, max_cap);
            if (stress::rand_int(0, 1)){
                int id = g.add_directed_edge(u, v, cap);
                dense.add_directed_edge(u, v, cap);
                limited.add_directed_edge(u, v, cap), dense_limited.add_directed_edge(u, v, cap);
                assert(g.E[id].u == u && g.E[id].v == v && g.E[id].cap == cap);
                arcs.push_back({u, v, cap});
            }
            else{
                g.add_undirected_edge(u, v, cap), dense.add_undirected_edge(u, v, cap);
                limited.add_undirected_edge(u, v, cap), dense_limited.add_undirected_edge(u, v, cap);
                arcs.push_back({u, v, cap}), arcs.push_back({v, u, cap});
            }
        }

        assert(g.cut_edges().empty());
        assert(source_side_mask(n, [&](int x){ return g.in_source_side(x) || dense.in_source_side(x); }) == 0);

        long long flow = g.maxflow();
        assert(flow == min_cut(n, src, sink, arcs));
        check_flow(g, flow);
        check_cut(g, flow, arcs);
        check_arcs(g);
        assert(dense.maxflow() == flow);
        assert(source_side_mask(n, [&](int x){ return dense.in_source_side(x); }) == source_side_mask(n, [&](int x){ return g.in_source_side(x); }));

        long long extra = stress::rand_int(0, 10);
        g.add_directed_edge(src, sink, extra);
        assert(g.maxflow() == extra);
        check_flow(g, flow + extra);
        check_arcs(g);

        /// Limits below, at and above the flow still missing: a call at exactly the max flow must still leave a cut
        long long pushed = 0;
        for (int calls = stress::rand_int(1, 3); calls; calls--){
            long long missing = flow - pushed, kind = stress::rand_int(0, 2);
            long long limit = kind == 0 ? stress::rand_int(0, missing) : kind == 1 ? missing : missing + stress::rand_int(1, 5);
            long long got = limited.maxflow(limit);
            assert(got == min(limit, missing) && dense_limited.maxflow(limit) == got);
            pushed += got;
            check_flow(limited, pushed);
            assert(limited.in_source_side(sink) == (pushed < flow) && dense_limited.in_source_side(sink) == (pushed < flow));
        }
        assert(limited.maxflow() == flow - pushed && dense_limited.maxflow() == flow - pushed);
        check_flow(limited, flow);
        check_cut(limited, flow, arcs);
        assert(!dense_limited.in_source_side(sink));
    }

    /// Reaching flow 3 here needs a reverse edge to cancel earlier flow, without one both get 2
    {
        vector<Arc> arcs = {{0, 2, 1}, {0, 1, 1}, {1, 3, 3}, {0, 3, 1}, {3, 2, 2}, {3, 5, 2}, {4, 5, 1}, {4, 2, 1}, {1, 4, 2}, {3, 0, 3}, {2, 3, 2}};
        FlowGraph g(6, 0, 5);
        DenseFlowGraph dense(6, 0, 5);
        for (auto& a : arcs) g.add_directed_edge(a.u, a.v, a.cap), dense.add_directed_edge(a.u, a.v, a.cap);
        assert(min_cut(6, 0, 5, arcs) == 3 && g.maxflow() == 3 && dense.maxflow() == 3);
    }

    /// Dense graphs: the matrix version against the edge-list version
    for (long long it = 0; it < stress::scaled(4); it++){
        int n = 400;
        FlowGraph g(n, 0, n - 1);
        DenseFlowGraph dense(n, 0, n - 1);
        for (int u = 0; u < n; u++){
            for (int v = 0; v < n; v++){
                if (u == v || stress::rand_int(0, 1)) continue;
                long long cap = stress::rand_int(1, 1000000000);
                g.add_directed_edge(u, v, cap), dense.add_directed_edge(u, v, cap);
            }
        }
        assert(dense.maxflow() == g.maxflow());
        for (int x = 0; x < n; x++) assert(dense.in_source_side(x) == g.in_source_side(x));
    }

    /// Node capacities limit every node, src and sink included: split x into x_in = 2x and x_out = 2x + 1
    for (long long it = 0; it < stress::scaled(200); it++){
        int n = stress::rand_int(2, 6), src = stress::rand_int(0, n - 1), sink = (src + stress::rand_int(1, n - 1)) % n;
        vector<long long> node_cap(n);
        for (auto& c : node_cap) c = stress::rand_int(0, 12);

        vector<Arc> arcs;
        for (int x = 0; x < n; x++) arcs.push_back({2 * x, 2 * x + 1, node_cap[x]});
        FlowGraphWithNodeCap g(n, src, sink, node_cap);
        for (int m = stress::rand_int(0, 14); m; m--){
            int u = stress::rand_int(0, n - 1), v = stress::rand_int(0, n - 1);
            long long cap = stress::rand_int(0, 10);
            if (stress::rand_int(0, 1)){
                int id = g.add_directed_edge(u, v, cap);
                assert(g.flowgraph.E[id].u == 2 * u + 1 && g.flowgraph.E[id].v == 2 * v && g.flowgraph.E[id].cap == cap);
                arcs.push_back({2 * u + 1, 2 * v, cap});
            }
            else{
                g.add_undirected_edge(u, v, cap);
                arcs.push_back({2 * u + 1, 2 * v, cap}), arcs.push_back({2 * v + 1, 2 * u, cap});
            }
        }

        long long expected = min_cut(2 * n, 2 * src, 2 * sink + 1, arcs), limit = stress::rand_int(0, expected + 2);
        long long first = it % 2 ? g.maxflow(limit) : 0;
        assert(it % 2 == 0 || first == min(limit, expected));
        long long flow = first + g.maxflow();
        assert(flow == expected);
        check_flow(g.flowgraph, flow);
        check_cut(g.flowgraph, flow, arcs);
        check_arcs(g.flowgraph);
    }

    /// src == sink splits into distinct nodes 2 src and 2 src + 1, so maxflow() would return the node capacity
    stress::expect_assert("graphs/maxflow.cpp", []{ FlowGraphWithNodeCap(3, 1, 1, {5, 5, 5}); });

    /// A node_capacity shorter than n reads past its end, a longer one hints at a wrong n
    stress::expect_assert("graphs/maxflow.cpp", []{ FlowGraphWithNodeCap(3, 0, 1, {5, 5}); });
    stress::expect_assert("graphs/maxflow.cpp", []{ FlowGraphWithNodeCap(3, 0, 1, {5, 5, 5, 5}); });

    /// Node splitting doubles the node count, so storage sized for n nodes overflows
    {
        int n = 30000;
        vector<long long> node_cap(n, 1);
        node_cap[0] = node_cap[1] = n;
        FlowGraphWithNodeCap g(n, 0, 1, node_cap);
        for (int v = 2; v < n; v++) g.add_directed_edge(0, v, 1), g.add_directed_edge(v, 1, 1);
        assert(g.maxflow() == n - 2);
    }

    /// Chains of 200000 nodes: recursion as deep as the src to sink distance overflows the 8 MB stack
    {
        int chains = 3, len = 200000, src = chains * len, sink = src + 1;
        FlowGraph g(chains * len + 2, src, sink);
        long long expected = 0;
        for (int c = 0; c < chains; c++){
            long long bottleneck = LLONG_MAX;
            g.add_directed_edge(src, c * len, 1000);
            for (int i = 0; i + 1 < len; i++){
                long long cap = stress::rand_int(500, 1000);
                g.add_directed_edge(c * len + i, c * len + i + 1, cap), bottleneck = min(bottleneck, cap);
            }
            g.add_directed_edge(c * len + len - 1, sink, 1000), expected += bottleneck;
        }
        assert(g.maxflow() == expected);
    }

    /// Max closure: small weights, then weights near 1e12 so LLONG_MAX forcing edges sit beside large finite ones
    for (long long it = 0; it < stress::scaled(1500); it++){
        int n = stress::rand_int(1, 10);
        long long max_weight = it % 4 ? 10 : 1000000000000LL;
        vector<long long> weight(n);
        for (auto& w : weight) w = stress::rand_int(-max_weight, max_weight);
        vector<pair<int, int>> forces;
        for (int m = stress::rand_int(0, 15); m; m--) forces.push_back({(int)stress::rand_int(0, n - 1), (int)stress::rand_int(0, n - 1)});
        check_closure<FlowGraph>(weight, forces);
        check_closure<DenseFlowGraph>(weight, forces);
    }

    /// DenseFlowGraph merges u -> v and v -> u into one cell, where mutual or repeated LLONG_MAX edges overflow
    check_closure<DenseFlowGraph>({5, -3}, {{0, 1}, {1, 0}});
    check_closure<DenseFlowGraph>({5, -3}, {{0, 1}, {0, 1}});
    check_closure<DenseFlowGraph>({6, 10, -2, 10, 2, -7}, {{0, 2}, {0, 4}, {2, 0}, {3, 2}, {4, 5}});
    {
        DenseFlowGraph dense(3, 0, 2);
        dense.add_undirected_edge(0, 1, LLONG_MAX), dense.add_directed_edge(1, 2, 7);
        assert(dense.maxflow() == 7);
    }

    /// Max density subgraph on simple graphs, edgeless ones included
    for (long long it = 0; it < stress::scaled(1500); it++){
        int n = stress::rand_int(1, 8);
        vector<pair<int, int>> edges;
        for (int u = 0; u < n; u++){
            for (int v = u + 1; v < n; v++) if (stress::rand_int(0, 2) == 0) edges.push_back({u, v});
        }
        check_density(n, edges);
    }

    /// K4 with a pendant vertex: the whole graph has density 7 / 5, the K4 alone 6 / 4
    assert((densest_subgraph(5, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}, {0, 4}}) == vector<int>{0, 1, 2, 3}));

    /// Unit-capacity bipartite matching with a planted perfect matching, the O(E sqrt(V)) case
    {
        int half = 20000, src = 2 * half, sink = 2 * half + 1;
        FlowGraph g(2 * half + 2, src, sink);
        for (int i = 0; i < half; i++){
            g.add_directed_edge(src, i, 1), g.add_directed_edge(half + i, sink, 1);
            for (int k = 0; k < 5; k++) g.add_directed_edge(i, half + stress::rand_int(0, half - 1), 1);
            g.add_directed_edge(i, half + i, 1);
        }
        assert(g.maxflow() == half);
    }

    /// Shuffled cycle matching: augmenting paths up to 2n long that cancel earlier flow, over many phases
    {
        int n = 50000, src = 2 * n, sink = 2 * n + 1;
        vector<int> left(n), right(n);
        iota(left.begin(), left.end(), 0), iota(right.begin(), right.end(), 0);
        shuffle(left.begin(), left.end(), stress::rng()), shuffle(right.begin(), right.end(), stress::rng());

        vector<pair<int, int>> edges;
        for (int i = 0; i < n; i++) edges.push_back({i, i}), edges.push_back({i, (i + 1) % n});
        shuffle(edges.begin(), edges.end(), stress::rng());

        FlowGraph g(2 * n + 2, src, sink);
        for (int i = 0; i < n; i++) g.add_directed_edge(src, i, 1), g.add_directed_edge(n + i, sink, 1);
        for (auto [a, b] : edges) g.add_directed_edge(left[a], n + right[b], 1);

        /// A limit reached partway through the augmenting paths, then the rest from the residual graph
        assert(g.maxflow(n / 3) == n / 3);
        check_flow(g, n / 3);
        assert(g.maxflow() == n - n / 3);
        check_flow(g, n);
    }

    return 0;
}
