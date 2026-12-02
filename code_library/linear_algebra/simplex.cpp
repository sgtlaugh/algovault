/***
 *
 * Simplex
 * Maximizes or minimizes a linear objective subject to linear constraints on variables x_j >= 0
 *
 * Complexity: O(n m) time per pivot and O(n m) memory, the pivot count is exponential in the worst case
 *
 * Simplex lp(objective, sense): an LP in n = objective.size() variables, sense Simplex::MAXIMIZE or Simplex::MINIMIZE
 * BasicSimplex<long double> lp(objective, sense): the same in long double, 2-3x slower, resolving 1e-13 instead of 1e-9
 * lp.add_constraint(coef, lim, cmp): adds coef . x <= lim, >= lim or == lim for cmp Simplex::LESSEQ, GREATEQ or EQUAL
 * lp.resolve(objective): solve() for a new objective of the same sense, after solve() returned FEASIBLE or UNBOUNDED
 * lp.solve(): Simplex::FEASIBLE, INFEASIBLE or UNBOUNDED, once per instance
 * lp.value: the optimum after FEASIBLE
 * lp.val[j]: the value of x_j at the optimum
 *
 * Notes:
 *   - resolve starts from the feasible corner the last solve left, so many objectives over one LP skip phase 1
 *   - An LP over difference constraints x_v - x_u <= c is the dual of a min cost flow, which is exact and faster
 *   - A free variable x becomes x1 - x2 with x1, x2 >= 0
 *   - |x| <= M becomes the two rows x <= M and -x <= M
 *   - A ratio objective with a denominator positive on every feasible x is linear in t = 1 / denominator and y = t x:
 *
 *         max (3x1 + 2x2 + 4x3 + 6) / (3x1 + 3x2 + 2x3 + 5)    ->    max 3y1 + 2y2 + 4y3 + 6t
 *         2x1 + 3x2 + 5x3 >= 23                                      3y1 + 3y2 + 2y3 + 5t == 1
 *         3x1 + 5x2 + 4x3 <= 30                                      2y1 + 3y2 + 5y3 - 23t >= 0
 *                                                                    3y1 + 5y2 + 4y3 - 30t <= 0
 *
 *     then x = y / t
 *
 *   - Rows are rescaled, columns are not: in double keep variable scales within 1e4, long double held 1e6
 *   - The answer is unreliable only when moving a limit by about 1e-7 of its row changes it, like nearly parallel rows
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

/// Outside the template so Simplex::MAXIMIZE also serves BasicSimplex<long double>
struct SimplexOptions{
    enum Cmp{LESSEQ, EQUAL, GREATEQ};
    enum Sense{MINIMIZE = -1, MAXIMIZE = 1};
    enum Status{INFEASIBLE, FEASIBLE, UNBOUNDED};
};

template <typename Float>
struct BasicSimplex : SimplexOptions{
    static constexpr bool WIDE = is_same<Float, long double>::value;
    /// EPS decides pivots and feasibility, DROP only prunes elimination: pruning at EPS broke rows for large variables
    static constexpr Float EPS = WIDE ? 1e-13L : 1e-9, DROP = WIDE ? 1e-16L : 1e-12;
    /// Smallest ratio-test pivot: roundoff pivots reached 8e-12 (long double), skipped genuine entries 1.5e-10
    static constexpr Float PIVOT = WIDE ? 3e-11L : 1e-7;

    Float value = 0;
    vector<Float> val;
    int n, m, pivot_width;
    Sense sense;
    vector<vector<Float>> ar;
    vector<Float> rhs;
    vector<int> nonzero, nonbasic, basic;
    bool feasible = false;

    BasicSimplex(const vector<Float>& objective, Sense sense)
        : val(objective.size(), 0), n(objective.size()), m(0), pivot_width(n + 1), sense(sense), ar(1, vector<Float>(n + 1, 0)), rhs(1, 0), nonzero(n + 1), nonbasic(n + 1){
        for (int j = 0; j < n; j++) ar[0][j + 1] = objective[j] * sense;
    }

    void add_constraint(const vector<Float>& coef, Float lim, Cmp cmp){
        assert((int)coef.size() == n);
        if (cmp != GREATEQ) add_row(coef, lim, 1);
        if (cmp != LESSEQ) add_row(coef, lim, -1);
    }

    Status resolve(const vector<Float>& objective){
        assert(feasible && (int)objective.size() == n);

        /// Row 0 is objective . x rewritten over the nonbasic columns, basic variables substituted from their rows
        auto cost = [&](int id){ return 1 <= id && id <= n ? objective[id - 1] * sense : Float(0); };
        rhs[0] = 0;
        for (int j = 0; j <= n; j++) ar[0][j] = cost(nonbasic[j]);
        for (int i = 1; i <= m; i++){
            Float c = cost(basic[i]);
            if (c == 0) continue;
            rhs[0] -= c * rhs[i];
            for (int j = 0; j <= n; j++) ar[0][j] -= c * ar[i][j];
        }

        return finish();
    }

    Status solve(){
        assert(basic.empty());  /// the tableau is pivoted in place, so a second call would read garbage

        /// Variable ids: 0 is the phase 1 artificial, 1..n the inputs, n + i the slack of row i
        basic.assign(m + 1, 0);
        for (int j = 0; j <= n; j++) nonbasic[j] = j;
        for (int i = 1; i <= m; i++) basic[i] = i + n;

        /// Phase 1: an artificial x0 in column 0 relaxes every row, maximizing -x0 reaches a feasible basis
        int x = 1;
        for (int i = 2; i <= m; i++){
            if (rhs[i] < rhs[x]) x = i;
        }
        if (m > 0 && rhs[x] < -EPS){
            ar.emplace_back(n + 1, 0), rhs.push_back(0);
            for (int i = 1; i <= m + 1; i++) ar[i][0] = -1;

            pivot(x, 0);
            optimize(m + 1);
            if (rhs[m + 1] > EPS) return INFEASIBLE;

            /// x0 can stay basic within EPS and grow in phase 2, so pivot it out; a row with no pivot is redundant
            for (int i = 1; i <= m; i++){
                if (basic[i] != 0) continue;
                int y = 0;
                for (int j = 1; j <= n; j++){
                    if (abs(ar[i][j]) > abs(ar[i][y])) y = j;
                }
                if (abs(ar[i][y]) > EPS) pivot(i, y);
            }
            for (int j = 0; j <= n; j++){
                if (nonbasic[j] == 0) for (auto& row : ar) row[j] = 0;
            }
            ar.pop_back(), rhs.pop_back();
        }

        feasible = true;
        return finish();
    }

    void add_row(const vector<Float>& coef, Float lim, int sign){
        Float scale = 0;
        for (Float c : coef) scale = max(scale, abs(c));
        if (scale == 0) scale = 1;
        m++;
        rhs.push_back(lim * sign / scale);
        ar.emplace_back(n + 1, 0);
        for (int j = 0; j < n; j++) ar[m][j + 1] = coef[j] * sign / scale;
    }

    Status finish(){
        if (!optimize(0)) return UNBOUNDED;

        value = -rhs[0] * sense;
        vector<int> row_of(n + 1, 0);
        for (int i = 1; i <= m; i++){
            if (basic[i] <= n) row_of[basic[i]] = i;
        }
        for (int j = 1; j <= n; j++) val[j - 1] = row_of[j] ? rhs[row_of[j]] : 0;
        return FEASIBLE;
    }

    void pivot(int x, int y){
        int len = 0;
        vector<Float>& row = ar[x];
        Float v = row[y];

        swap(basic[x], nonbasic[y]);
        rhs[x] /= v, row[y] = 1;
        for (int j = 0; j <= n; j++){
            row[j] /= v;
            if (abs(row[j]) > DROP) nonzero[len++] = j;
        }
        pivot_width = len;

        /// Row 0 is the objective and row m + 1 the phase 1 objective while it exists, each rhs holds minus its value
        for (int i = 0; i < (int)ar.size(); i++){
            vector<Float>& cur = ar[i];
            if (i == x || abs(cur[y]) <= DROP) continue;
            rhs[i] -= cur[y] * rhs[x], v = cur[y], cur[y] = 0;
            for (int k = 0; k < len; k++) cur[nonzero[k]] -= v * row[nonzero[k]];
        }
    }

    bool optimize(int z){
        /// Bland's rule after a degenerate pivot, since only degenerate pivots can cycle
        for (bool bland = false; ; ){
            int x = 0, y = -1;
            Float v = 0;
            if (bland){
                for (int j = 0; j <= n; j++){
                    if (ar[z][j] > EPS && (y < 0 || nonbasic[j] < nonbasic[y])) y = j;
                }
            }
            else{
                /// Steepest edge costs O(m) per candidate, so only while cheaper than the last pivot, else Dantzig
                int candidates = 0;
                for (int j = 0; j <= n; j++) candidates += ar[z][j] > EPS;
                bool steepest = candidates <= pivot_width;
                Float best = 0;
                for (int j = 0; j <= n; j++){
                    if (ar[z][j] <= EPS) continue;
                    Float len = 1;
                    for (int i = 1; i <= m && steepest; i++) len += ar[i][j] * ar[i][j];
                    if (ar[z][j] * ar[z][j] / len > best) best = ar[z][j] * ar[z][j] / len, y = j;
                }
            }
            if (y < 0) return true;

            for (int i = 1; i <= m; i++){
                if (ar[i][y] <= PIVOT) continue;
                /// A ratio is the entering value and can be tiny, so ties are relative; a roundoff limit is degenerate
                Float u = rhs[i] <= DROP ? 0 : rhs[i] / ar[i][y], tol = EPS * max(u, v);
                /// Near ties take the largest pivot to limit rounding, or the lowest id under Bland's rule
                bool better = bland ? basic[i] < basic[x] : ar[i][y] > ar[x][y];
                if (x == 0 || u < v - tol || (u <= v + tol && better)) x = i, v = u;
            }
            if (x == 0){
                /// A column with no limiting row is unbounded only if its gain beats roundoff in the objective row
                Float scale = 1;
                for (int j = 0; j <= n; j++) scale = max(scale, abs(ar[z][j]));
                if (ar[z][y] > EPS * scale) return false;
                ar[z][y] = 0;
                continue;
            }
            bland = v <= EPS;
            pivot(x, y);
        }
    }
};

using Simplex = BasicSimplex<double>;

int main(){
    /// Maximize 3x0 + 2x1 subject to x0 + x1 <= 4 and 2x0 + x1 <= 5, best at the corner (1, 3)
    Simplex lp({3, 2}, Simplex::MAXIMIZE);
    lp.add_constraint({1, 1}, 4, Simplex::LESSEQ);
    lp.add_constraint({2, 1}, 5, Simplex::LESSEQ);
    assert(lp.solve() == Simplex::FEASIBLE);
    assert(abs(lp.value - 9) < 1e-9);
    assert(abs(lp.val[0] - 1) < 1e-9);
    assert(abs(lp.val[1] - 3) < 1e-9);

    /// Same constraints, objective x0 + 3x1: of the corners (0, 4), (1, 3) and (2.5, 0) the best is (0, 4) with 12
    assert(lp.resolve({1, 3}) == Simplex::FEASIBLE);
    assert(abs(lp.value - 12) < 1e-9);
    assert(abs(lp.val[0] - 0) < 1e-9);
    assert(abs(lp.val[1] - 4) < 1e-9);

    /// Minimize x0 + 2x1 with x0 + x1 >= 3 and x0 - x1 == 1: x0 = x1 + 1, so the cost 3x1 + 1 is least at x1 = 1
    Simplex diet({1, 2}, Simplex::MINIMIZE);
    diet.add_constraint({1, 1}, 3, Simplex::GREATEQ);
    diet.add_constraint({1, -1}, 1, Simplex::EQUAL);
    assert(diet.solve() == Simplex::FEASIBLE);
    assert(abs(diet.value - 4) < 1e-9);
    assert(abs(diet.val[0] - 2) < 1e-9);
    assert(abs(diet.val[1] - 1) < 1e-9);

    Simplex contradiction({1, 1}, Simplex::MAXIMIZE);
    contradiction.add_constraint({1, 1}, 10, Simplex::LESSEQ);
    contradiction.add_constraint({1, 1}, 20, Simplex::GREATEQ);
    assert(contradiction.solve() == Simplex::INFEASIBLE);

    Simplex runaway({1, 0}, Simplex::MAXIMIZE);
    runaway.add_constraint({1, -1}, 1, Simplex::LESSEQ);
    assert(runaway.solve() == Simplex::UNBOUNDED);

    /// Long double takes the same options: x0 + 2x1 <= 4 and 3x0 + x1 <= 6 meet at (8/5, 6/5), where x0 + x1 = 14/5
    BasicSimplex<long double> wide({1, 1}, Simplex::MAXIMIZE);
    wide.add_constraint({1, 2}, 4, Simplex::LESSEQ);
    wide.add_constraint({3, 1}, 6, Simplex::LESSEQ);
    assert(wide.solve() == Simplex::FEASIBLE);
    assert(abs(wide.value - 2.8L) < 1e-12);
    assert(abs(wide.val[0] - 1.6L) < 1e-12);
    assert(abs(wide.val[1] - 1.2L) < 1e-12);

    return 0;
}
