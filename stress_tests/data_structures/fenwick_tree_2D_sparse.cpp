#include "../common.h"

#define main library_main
#include "../../code_library/data_structures/fenwick_tree_2D_sparse.cpp"
#undef main

/// Inverts the unsalted fmix64, so it builds keys that would all hash to one slot without the salt
unsigned long long unmix(unsigned long long h){
    auto inverse = [](unsigned long long a){ unsigned long long x = a; for (int i = 0; i < 6; i++) x *= 2 - a * x; return x; };
    h ^= h >> 33, h *= inverse(0xc4ceb9fe1a85ec53ULL), h ^= h >> 33, h *= inverse(0xff51afd7ed558ccdULL), h ^= h >> 33;
    return h;
}

/// 90000 nodes aimed at slot 7 of an unsalted 2^17 table, then 90000 lookups of other aimed keys that are absent
void check_anti_hash(){
    const int lg = 17, count = 90000;
    FenwickSparse2D<long long> table(1, 1, lg);
    vector<pair<int, int>> aimed;
    for (unsigned long long r = 1; (int)aimed.size() < 2 * count; r++){
        unsigned long long key = unmix(r << lg | 7);
        long long x = key >> 32, y = key & 0xffffffffULL;
        if (1 <= x && x < INT_MAX && 1 <= y && y < INT_MAX) aimed.push_back({(int)x, (int)y});
    }

    clock_t start = clock();
    for (int i = 0; i < count; i++) table.add(aimed[i].first, aimed[i].second, i);
    long long sum = 0;
    for (int i = 0; i < 2 * count; i++) sum += table.find(aimed[i].first, aimed[i].second);
    assert(clock() - start < 2 * CLOCKS_PER_SEC);  /// CPU time, unsalted it took 4.4 s even at -O2
    assert(sum == (long long)count * (count - 1) / 2);
}

/// Point updates and rectangle queries against a list of every update, one instance because each preallocates ~270 MB
int main(){
    /// 2^4 slots hold 12 nodes: on one column rows 15 down to 4 create nodes 16 down to 5, one each, and row 3 the 13th
    FenwickSparse2D<long long> tiny(16, 1, 4);
    for (int i = 15; i >= 4; i--) tiny.update(i, 0, i);
    assert(tiny.query(4, 0, 15, 0) == 114);
    stress::expect_assert("data_structures/fenwick_tree_2D_sparse.cpp", [&]{ tiny.update(3, 0, 1); });

    /// Without the asserts a cell past the edge is silently dropped, and column -1 loops forever at y += y & -y = 0
    stress::expect_assert("data_structures/fenwick_tree_2D_sparse.cpp", [&]{ tiny.update(16, 0, 1); });
    stress::expect_assert("data_structures/fenwick_tree_2D_sparse.cpp", [&]{ tiny.update(0, -1, 1); });
    stress::expect_assert("data_structures/fenwick_tree_2D_sparse.cpp", [&]{ tiny.prefix(0, 1); });
    stress::expect_assert("data_structures/fenwick_tree_2D_sparse.cpp", [&]{ tiny.query(-1, 0, 0, 0); });

    stress::expect_assert("data_structures/fenwick_tree_2D_sparse.cpp", []{ FenwickSparse2D<int> bad(10, 10, 31); });
    stress::expect_assert("data_structures/fenwick_tree_2D_sparse.cpp", []{ FenwickSparse2D<int> bad(10, 10, 0); });

    /// At n = 2^30 an update's x += x & -x steps from 2^30 to 2^31 and overflows int
    stress::expect_assert("data_structures/fenwick_tree_2D_sparse.cpp", []{ FenwickSparse2D<int> bad(1 << 30, 1, 4); });
    stress::expect_assert("data_structures/fenwick_tree_2D_sparse.cpp", []{ FenwickSparse2D<int> bad(1, 1 << 30, 4); });
    FenwickSparse2D<long long> widest((1 << 30) - 1, (1 << 30) - 1, 12);
    widest.update(0, 0, 5), widest.update((1 << 30) - 2, (1 << 29) - 1, 7);
    assert(widest.prefix((1 << 30) - 2, (1 << 30) - 2) == 12);
    assert(widest.query(1, 1, (1 << 30) - 2, (1 << 29) - 1) == 7);
    check_anti_hash();

    const int N = 1000000000, M = 1000000000;
    static FenwickSparse2D<long long> fen(N, M);
    vector<array<long long, 3>> points;

    auto coordinate = [&](int limit){
        int mode = stress::rand_int(0, 3);
        if (mode == 0) return (int)stress::rand_int(0, limit - 1);
        if (mode == 1) return (int)stress::rand_int(0, 49);  /// dense corner, many shared tree nodes
        if (mode == 2) return limit - 1 - (int)stress::rand_int(0, 3);  /// the grid edge, where update loops end
        /// multiples of 1000003, where a key packed as i * 1000003 + j collides
        return (int)min<long long>(limit - 1, 1000003LL * stress::rand_int(1, 900) - 1);
    };

    auto brute = [&](int i, int j, int k, int l){
        long long sum = 0;
        for (auto& p : points) if (i <= p[0] && p[0] <= k && j <= p[1] && p[1] <= l) sum += p[2];
        return sum;
    };

    /// At most 3000 points keep the brute force linear and the hash table at a low load, larger scales add queries
    for (long long it = 0; it < stress::scaled(3000); it++){
        int i = coordinate(N), j = coordinate(M);
        if (points.size() < 3000){
            long long v = stress::rand_int(-1000, 1000);
            fen.update(i, j, v);
            points.push_back({i, j, v});
        }

        int a = coordinate(N), b = coordinate(M), c = coordinate(N), d = coordinate(M);
        if (a > c) swap(a, c);
        if (b > d) swap(b, d);
        if (it % 5 == 0) swap(a, c);  /// an empty rectangle when a != c, the sum must be 0
        assert(fen.query(a, b, c, d) == brute(a, b, c, d));
        assert(fen.query(i, j, i, j) == brute(i, j, i, j));
        assert(fen.prefix(c, d) == brute(0, 0, c, d));
        assert(fen.prefix(a - 1, d) == brute(0, 0, a - 1, d));
    }

    /// Small tables filled to about 60% load, so probe chains often run past the last slot and wrap to the first
    for (long long round = 0; round < stress::scaled(100); round++){
        /// n, m >= 100 leave enough distinct nodes to reach the 60% load, fewer would never end the loop below
        const int n = stress::rand_int(100, 1000), m = stress::rand_int(100, 1000), lg = 10;
        FenwickSparse2D<long long> small(n, m, lg);
        vector<array<long long, 3>> pts;
        set<pair<int, int>> nodes;

        while (nodes.size() < (1 << lg) * 6 / 10){
            int i = stress::rand_int(0, n - 1), j = stress::rand_int(0, m - 1);
            long long v = stress::rand_int(-1000, 1000);
            small.update(i, j, v);
            pts.push_back({i, j, v});
            for (int x = i + 1; x <= n; x += x & -x) for (int y = j + 1; y <= m; y += y & -y) nodes.insert({x, y});
        }

        for (int q = 0; q < 200; q++){
            int a = stress::rand_int(0, n - 1), b = stress::rand_int(0, m - 1), c = stress::rand_int(0, n - 1), d = stress::rand_int(0, m - 1);
            if (a > c) swap(a, c);
            if (b > d) swap(b, d);
            long long sum = 0;
            for (auto& p : pts) if (a <= p[0] && p[0] <= c && b <= p[1] && p[1] <= d) sum += p[2];
            assert(small.query(a, b, c, d) == sum);
        }
    }

    return 0;
}
