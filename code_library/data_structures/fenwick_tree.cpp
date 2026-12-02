/***
 *
 * Fenwick Tree (Binary Indexed Tree)
 * Sums over an array under updates: point add and range sum, range add and point value, or range add and range sum
 *
 * Complexity:
 *   - build: O(n)
 *   - update, prefix, query, lower_bound: O(log n)
 *
 * FenwickPointUpdate<T> fen(n): point add, range sum, over n zeros
 * FenwickPointUpdate<T> fen(a): the same over a copy of a
 * fen.update(p, v): add v to a[p]
 * fen.lower_bound(s): smallest p with prefix(p) >= s, n if none, every a[i] must be non-negative
 * fen.prefix(p): sum of a[0..p], 0 for p = -1
 * fen.query(l, r): sum of a[l..r], 0 when l > r
 *
 * FenwickRangeUpdate<T> fen(n): range add, point value, over n zeros
 * fen.update(l, r, v): add v to a[l..r], nothing when l > r
 * fen.query(p): a[p]
 *
 * FenwickFull<T> fen(n): range add, range sum, over n zeros
 * fen.update(l, r, v): add v to a[l..r], nothing when l > r
 * fen.prefix(p): sum of a[0..p], 0 for p = -1
 * fen.query(l, r): sum of a[l..r], 0 when l > r
 *
 * Notes:
 *   - Positions are 0-based in [0, n - 1], outside asserts
 *   - FenwickFull needs a T that holds 2 n times the sum of |v| over all updates, long long even if answers fit int
 *   - k sums over the same positions run 1.5x (k = 2) to 2.5x (k = 4, 8) faster as one tree of array<T, k> nodes
 *   - Prefix max under a[p] = max(a[p], v): max in place of += in update and prefix, for values >= 0
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

/// BEGIN SHARED fenwick_point_update
template <typename T>
struct FenwickPointUpdate{
    int n;
    vector<T> tree;

    FenwickPointUpdate(int n = 0) : n(n), tree(n + 1, 0) {}

    /// O(n): each node pushes its finished sum into its parent
    FenwickPointUpdate(const vector<T>& a) : n(a.size()), tree(n + 1, 0){
        for (int i = 1; i <= n; i++){
            tree[i] += a[i - 1];
            if (i + (i & -i) <= n) tree[i + (i & -i)] += tree[i];
        }
    }

    void update(int p, T v){
        assert(0 <= p && p < n);
        for (p++; p <= n; p += p & -p) tree[p] += v;
    }

    /// Binary lifting: p stays a multiple of 2 * step, so tree[p + step] is the sum of a[p .. p + step - 1]
    int lower_bound(T s){
        int p = 0, step = 1;

        while (step <= n / 2) step *= 2;

        for (; step > 0; step >>= 1){
            if (p + step <= n && tree[p + step] < s){
                p += step;
                s -= tree[p];
            }
        }

        return p;
    }

    T prefix(int p){
        assert(-1 <= p && p < n);
        T res = 0;
        for (p++; p > 0; p -= p & -p) res += tree[p];
        return res;
    }

    T query(int l, int r){
        if (l > r) return 0;
        assert(0 <= l && r < n);
        return prefix(r) - prefix(l - 1);
    }
};
/// END SHARED fenwick_point_update

template <typename T>
struct FenwickRangeUpdate{
    int n;
    vector<T> tree;

    FenwickRangeUpdate(int n = 0) : n(n), tree(n + 1, 0) {}

    void update(int l, int r, T v){
        if (l > r) return;
        assert(0 <= l && r < n);
        add_suffix(l, v);
        add_suffix(r + 1, -v);
    }

    T query(int p){
        assert(0 <= p && p < n);
        T res = 0;
        for (p++; p > 0; p -= p & -p) res += tree[p];
        return res;
    }

    void add_suffix(int p, T v){
        for (p++; p <= n; p += p & -p) tree[p] += v;
    }
};

template <typename T>
struct FenwickFull{
    int n;
    /// Sums of v and v*a per node, one array is 1.3x faster than two trees at n = 1e5, 1.5x at n = 1e6
    vector<array<T, 2>> tree;

    FenwickFull(int n = 0) : n(n), tree(n + 1, array<T, 2>{}) {}

    void update(int l, int r, T v){
        if (l > r) return;
        assert(0 <= l && r < n);
        add_suffix(l, v);
        add_suffix(r + 1, -v);
    }

    /// A difference v at a adds v * (p - a) = v*p - v*a to the sum of the first p cells
    T prefix(int p){
        assert(-1 <= p && p < n);
        p++;
        T v = 0, va = 0;
        for (int i = p; i > 0; i -= i & -i){
            v += tree[i][0];
            va += tree[i][1];
        }

        return v * p - va;
    }

    T query(int l, int r){
        if (l > r) return 0;
        assert(0 <= l && r < n);
        return prefix(r) - prefix(l - 1);
    }

    void add_suffix(int a, T v){
        for (int i = a + 1; i <= n; i += i & -i){
            tree[i][0] += v;
            tree[i][1] += v * a;
        }
    }
};

int main(){
    /// Point add, range sum, and the first prefix reaching a sum
    FenwickPointUpdate<int> fen(10);
    fen.update(0, 5);
    fen.update(2, 7);
    fen.update(4, 3);
    assert(fen.query(2, 4) == 10);
    assert(fen.query(0, 9) == 15);
    assert(fen.prefix(3) == 12);
    assert(fen.lower_bound(6) == 2);  /// prefix(1) = 5, prefix(2) = 12
    assert(fen.lower_bound(16) == 10);

    vector<int> a = {5, 0, 7, 0, 3};
    FenwickPointUpdate<int> built(a);
    assert(built.query(1, 4) == 10);

    /// Range add, point value
    FenwickRangeUpdate<int> range(10);
    range.update(0, 4, 3);
    range.update(2, 6, 2);
    assert(range.query(2) == 5);
    assert(range.query(6) == 2);
    assert(range.query(7) == 0);

    /// Range add, range sum: a = {3, 3, 5, 5, 5, 2, 2, 0, 0, 4}
    FenwickFull<long long> full(10);
    full.update(0, 4, 3);
    full.update(2, 6, 2);
    full.update(9, 9, 4);
    assert(full.query(2, 4) == 15);
    assert(full.query(0, 9) == 29);
    assert(full.prefix(1) == 6);

    return 0;
}
