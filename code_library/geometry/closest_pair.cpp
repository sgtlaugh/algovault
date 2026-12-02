/***
 *
 * Closest Pair of Points
 * Finds two points with the minimum Euclidean distance, using exact integer squared distances
 *
 * Complexity: O(n log n)
 *
 * closest_pair(points): {dist2, i, j}, the squared distance and the indices i < j of one closest pair, n >= 2
 *
 * Notes:
 *   - |x|, |y| <= 1e9, so a squared distance (at most 8e18) fits in a long long
 *   - Duplicate points are allowed and give dist2 = 0
 *   - Real coordinates with at most k decimals: llround(x * 10^k), then recompute the pair's distance from the input
 *   - Manhattan or Chebyshev distance needs its own sweep; (x, y) -> (x + y, x - y) turns Manhattan into Chebyshev
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct Point{
    long long x, y;
};

struct ClosestPairResult{
    long long dist2;
    int i, j;
};

ClosestPairResult closest_pair(const vector<Point>& points){
    int n = points.size();

    assert(n >= 2);

    /// Sorting (y, i) pairs runs 2x faster than sorting indices by points[i].y
    vector<pair<long long, int>> by_y(n);
    for (int i = 0; i < n; i++) by_y[i] = {points[i].y, i};
    sort(by_y.begin(), by_y.end());

    vector<int> order(n);
    for (int i = 0; i < n; i++) order[i] = by_y[i].second;

    ClosestPairResult res = {LLONG_MAX, -1, -1};
    set<tuple<long long, long long, int>> window;
    for (int k = 0, tail = 0; k < n && res.dist2 > 0; k++){
        const Point& p = points[order[k]];
        /// Strictly above the true distance even when sqrtl rounds, so no closer point is pruned
        long long d = (long long)sqrtl((long double)res.dist2) + 1;
        while (points[order[tail]].y <= p.y - d){
            const Point& q = points[order[tail]];
            window.erase({q.x, q.y, order[tail++]});
        }

        auto it = window.lower_bound({p.x - d + 1, LLONG_MIN, INT_MIN});
        for (; it != window.end() && get<0>(*it) < p.x + d; it++){
            long long dx = get<0>(*it) - p.x, dy = get<1>(*it) - p.y;
            if (dx * dx + dy * dy < res.dist2) res = {dx * dx + dy * dy, get<2>(*it), order[k]};
        }
        window.insert({p.x, p.y, order[k]});
    }

    if (res.i > res.j) swap(res.i, res.j);
    return res;
}

int main(){
    auto check = [](const vector<Point>& points, long long dist2, int i, int j){
        ClosestPairResult res = closest_pair(points);
        return res.dist2 == dist2 && res.i == i && res.j == j;
    };

    assert(check({{0, 0}, {3, 4}}, 25, 0, 1));
    assert(check({{0, 0}, {5, 5}, {1, 2}}, 5, 0, 2));
    assert(check({{2, 3}, {12, 30}, {40, 50}, {5, 1}, {12, 10}, {3, 4}}, 2, 0, 5));
    assert(check({{0, 0}, {0, 7}, {0, 3}, {0, 12}}, 9, 0, 2));
    assert(check({{-4, 9}, {6, 9}, {21, 9}, {13, 9}}, 49, 1, 3));
    assert(check({{5, 5}, {1, 2}, {5, 5}}, 0, 0, 2));
    assert(check({{-1000000000, -1000000000}, {1000000000, 1000000000}}, 8000000000000000000LL, 0, 1));
    assert(check({{-1000000000, 1000000000}, {1000000000, -1000000000}, {1000000000, 999999999}}, 3999999996000000001LL, 1, 2));

    return 0;
}
