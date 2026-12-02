/***
 *
 * Mo's Algorithm
 * Answers offline range queries on an array by moving a window over it
 *
 * Complexity: O(n sqrt(q) + q) calls to add and remove, plus O(q log q) sorting
 *
 * mo(n, queries, add, remove, get): res[i] = get(i) taken while the window holds exactly queries[i] = {l, r}
 *
 * Notes:
 *   - 0 <= l <= r + 1 <= n, r = l - 1 is an empty range
 *   - add(i) and remove(i) move position i into and out of the window, get(i) answers for the current window
 *   - The window starts and ends empty, so the same callbacks and state can serve several runs
 *   - Index value counts by compress_by_appearance ids, which follow positions: 2x faster than raw values on Codeforces
 *   - Use mo_with_updates.cpp for assignments, mo_with_rollback.cpp for add-only state, tree_path_mo.cpp for tree paths
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

/// BEGIN SHARED mo
template <typename Add, typename Remove, typename Get>
auto mo(int n, const vector<pair<int, int>>& queries, Add add, Remove remove, Get get){
    int q = queries.size();
    vector<decay_t<decltype(get(0))>> res(q);
    if (q == 0) return res;
    int block = max(1, (int)(n / sqrt((double)q)));

    /// Odd-even block order: Hilbert curve order measured about 5% more add / remove calls on random n = q = 5e5
    vector<pair<long long, int>> key(q);
    for (int i = 0; i < q; i++){
        auto [l, r] = queries[i];
        long long b = l / block;
        key[i] = {b << 32 | (b & 1 ? n - r : r + 1), i};  /// r + 1 and n - r stay in [0, n + 1]
    }
    sort(key.begin(), key.end());  /// 2x faster than a comparator dividing by block on every call

    /// Growing before shrinking keeps every removed position inside the window, empty targets included
    int cur_l = 0, cur_r = -1;
    for (auto [sort_key, qi] : key){
        auto [l, r] = queries[qi];
        assert(0 <= l && l <= r + 1 && r < n);
        while (cur_l > l) add(--cur_l);
        while (cur_r < r) add(++cur_r);
        while (cur_l < l) remove(cur_l++);
        while (cur_r > r) remove(cur_r--);
        res[qi] = get(qi);
    }

    while (cur_r >= cur_l) remove(cur_r--);
    return res;
}
/// END SHARED mo

int main(){
    /// Distinct values per range: the callbacks keep a frequency table and a running count
    vector<int> a = {1, 2, 1, 3, 2, 2, 4};
    vector<pair<int, int>> queries = {{0, 6}, {0, 2}, {3, 5}, {4, 3}};
    vector<int> freq(5, 0);
    int count = 0;
    auto distinct = mo((int)a.size(), queries,
        [&](int i){ count += freq[a[i]]++ == 0; },
        [&](int i){ count -= --freq[a[i]] == 0; },
        [&](int){ return count; });
    assert((distinct == vector<int>{4, 2, 2, 0}));  /// {4, 3} is empty
    return 0;
}
