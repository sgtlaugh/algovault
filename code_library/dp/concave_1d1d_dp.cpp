/***
 *
 * Concave 1D1D DP (quadrangle inequality / Monge cost)
 * dp[x] = min over 0 <= i < x of dp[i] + w(i, x), for x = 1..n, with dp[0] given
 *
 * Complexity: O(n log n) evaluations of w, O(n) memory
 *
 * concave_1d1d_dp(n, dp0, w): dp[0..n]
 * concave_1d1d_dp_opt(n, dp0, w): {dp, opt}, the same dp and opt[x] an argmin i for every x >= 1, opt[0] = -1
 *
 * Notes:
 *   - w(i, x) is called only with 0 <= i < x <= n
 *   - Values have the common type of dp0 and w(i, x), so a literal 0 for dp0 with an int64 cost computes in int64
 *   - Any value type with +, < and copy works: int64, double, ...
 *   - Requires the quadrangle inequality w(a, c) + w(b, d) <= w(a, d) + w(b, c) for all a <= b <= c <= d
 *   - It holds for g(x - i) with g convex, -A[x] * B[i] with A and B nondecreasing, terms in only i or only x, and sums
 *   - Checking the inequality on a few values by brute force is the practical test
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template <typename T>
struct Concave1D1D{
    vector<T> dp;
    vector<int> opt;
};

/// KEEP_OPT false skips the opt array: 8-10% faster at n = 2e6 with an O(1) cost
template <bool KEEP_OPT, typename D, typename Cost, typename T = common_type_t<D, invoke_result_t<Cost, int, int>>>
Concave1D1D<T> concave_1d1d_solve(int n, D dp0, Cost w){
    vector<T> dp(n + 1, dp0);
    vector<int> opt(KEEP_OPT ? n + 1 : 0, -1);

    auto value = [&](int i, int x){ return dp[i] + w(i, x); };

    deque<pair<int, int>> segments = {{1, 0}};
    for (int x = 1; x <= n; x++){
        while (segments.size() > 1 && segments[1].first <= x) segments.pop_front();
        int k = segments.front().second;
        dp[x] = value(k, x);
        if (KEEP_OPT) opt[x] = k;

        while (segments.back().first > x){
            auto [start, old] = segments.back();
            if (value(old, start) < value(x, start)) break;
            segments.pop_back();
        }

        int old = segments.back().second, lo = max(segments.back().first, x + 1), hi = n + 1;
        while (lo < hi){
            int mid = lo + (hi - lo) / 2;
            if (!(value(old, mid) < value(x, mid))) hi = mid;
            else lo = mid + 1;
        }
        if (lo <= n) segments.push_back({lo, x});
    }

    return {move(dp), move(opt)};
}

template <typename D, typename Cost>
auto concave_1d1d_dp(int n, D dp0, Cost w){
    return concave_1d1d_solve<false>(n, dp0, w).dp;
}

template <typename D, typename Cost>
auto concave_1d1d_dp_opt(int n, D dp0, Cost w){
    return concave_1d1d_solve<true>(n, dp0, w);
}

int main(){
    auto squares = [](long long C){
        return [C](int i, int x){ return 1LL * (x - i) * (x - i) + C; };
    };

    Concave1D1D<long long> res = concave_1d1d_dp_opt(6, 0LL, squares(5));
    assert((res.dp == vector<long long>{0, 6, 9, 14, 18, 23, 27}));
    assert(res.opt[6] == 4);
    assert(res.opt[4] == 2);
    assert(res.opt[2] == 0);

    assert((concave_1d1d_dp(4, 0LL, squares(100)) == vector<long long>{0, 101, 104, 109, 116}));
    assert((concave_1d1d_dp(0, 7LL, squares(1)) == vector<long long>{7}));
    assert((concave_1d1d_dp(1, -3LL, squares(1)) == vector<long long>{-3, -1}));
    auto big = concave_1d1d_dp(2, 0, squares(3000000000LL));  /// int dp0 still computes in int64
    static_assert(is_same_v<decltype(big), vector<long long>>);
    assert((big == vector<long long>{0, 3000000001, 3000000004}));

    int n = 5, s = 1;
    vector<long long> T = {0, 1, 3, 4, 2, 1}, F = {0, 3, 2, 3, 3, 4};
    for (int i = 1; i <= n; i++) T[i] += T[i - 1], F[i] += F[i - 1];
    auto batch = [&](int i, int x){ return s * (F[n] - F[i]) + T[x] * (F[x] - F[i]); };
    assert(concave_1d1d_dp(n, 0LL, batch)[n] == 153);

    auto halves = concave_1d1d_dp(4, 0.0, [](int i, int x){ return (x - i) * (x - i) * 0.5 + 1.25; });
    assert(abs(halves[4] - 6.5) < 1e-9);

    return 0;
}
