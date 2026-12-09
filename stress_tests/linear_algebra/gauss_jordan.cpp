#include "../common.h"

#define main library_main
#include "../../code_library/linear_algebra/gauss_jordan.cpp"
#undef main

/// Exact rank via elimination modulo a large prime, it matches the rational rank unless the prime divides a minor
int rank_mod(const vector<vector<long long>>& a, int cols, long long p){
    int rows = a.size(), rank = 0;
    vector<vector<long long>> b(rows, vector<long long>(cols));
    for (int i = 0; i < rows; i++) for (int j = 0; j < cols; j++) b[i][j] = ((a[i][j] % p) + p) % p;
    auto mul = [&](long long x, long long y){ return (long long)((__int128)x * y % p); };
    auto inv = [&](long long x){ long long r = 1; for (long long e = p - 2; e; e >>= 1, x = mul(x, x)) if (e & 1) r = mul(r, x); return r; };

    for (int c = 0; c < cols && rank < rows; c++){
        int piv = rank;
        while (piv < rows && b[piv][c] == 0) piv++;
        if (piv == rows) continue;
        swap(b[piv], b[rank]);
        long long f = inv(b[rank][c]);
        for (int r = rank + 1; r < rows; r++){
            long long t = mul(b[r][c], f);
            for (int k = c; k < cols; k++) b[r][k] = (b[r][k] - mul(t, b[rank][k]) + p) % p;
        }
        rank++;
    }

    return rank;
}

int exact_rank(const vector<vector<long long>>& a, int cols){
    int r1 = rank_mod(a, cols, (1LL << 61) - 1), r2 = rank_mod(a, cols, 1000000000000000003LL);
    assert(r1 == r2);
    return r1;
}

/// Residual of x * y - I against the rounding scale sum |x_ik| |y_kj| of each entry
bool near_identity_product(const vector<vector<double>>& x, const vector<vector<double>>& y){
    int n = x.size();
    for (int i = 0; i < n; i++){
        for (int j = 0; j < n; j++){
            double v = 0, scale = 1;
            for (int k = 0; k < n; k++) v += x[i][k] * y[k][j], scale += fabs(x[i][k] * y[k][j]);
            if (fabs(v - (i == j)) > 1e-9 * scale) return false;
        }
    }

    return true;
}

/// Integer matrix whose rows are random, multiples of row 0 or sums of the two rows above
vector<vector<long long>> random_dependent(int n, int m){
    long long big = stress::rand_int(0, 2) ? 10 : 1000000;
    vector<vector<long long>> a(n, vector<long long>(m));
    for (int i = 0; i < n; i++){
        int kind = i ? stress::rand_int(0, 3) : 0;
        for (int j = 0; j < m; j++){
            if (kind <= 1) a[i][j] = stress::rand_int(-big, big);
            else if (kind == 2) a[i][j] = a[0][j] * stress::rand_int(-3, 3);
            else a[i][j] = a[i - 1][j] + a[i >= 2 ? i - 2 : 0][j];
        }
    }

    return a;
}

vector<vector<double>> to_double(const vector<vector<long long>>& a){
    vector<vector<double>> res;
    for (const auto& row : a) res.emplace_back(row.begin(), row.end());
    return res;
}

int main(){
    /// Consistent (row 5 = row 1 + row 4) but rejected by a fixed 1e-12 tolerance
    vector<vector<double>> regression = {{461376, -874886, 67590, 302992, 246673}, {257837, 571397, 503158, -220469, 555968},
                                         {-906930, 685565, -202946, 547555, 179852}, {-16614, 203028, -207928, -632214, 573819},
                                         {444762, -671858, -140338, -329222, 820492}};
    assert(gauss(regression).free_variables == 0);
    assert(gauss(regression).solvable);

    /// A row of small numbers next to a row of large ones keeps its pivot: a whole-matrix tolerance read it as 0
    GaussSolution<double> mixed = gauss(vector<vector<double>>{{1e9, 0, 1e9}, {0, 1e-3, 1e-3}});
    assert(mixed.solvable && mixed.free_variables == 0);
    assert(fabs(mixed.x[0] - 1) < 1e-9 && fabs(mixed.x[1] - 1) < 1e-9);
    assert(matrix_rank(vector<vector<double>>{{1e9, 0}, {0, 1e-3}}) == 2);
    assert(matrix_inverse(vector<vector<double>>{{1e9, 0}, {0, 1e-3}}).has_value());
    stress::expect_assert("linear_algebra/gauss_jordan.cpp", []{ gauss(vector<vector<double>>{}); });

    /// Unique solutions near 1e9 with small coefficients, which a tolerance scaled by the right-hand side rejects as -1
    auto lone = gauss(vector<vector<double>>{{1, 1e9}});
    assert(lone.solvable && lone.free_variables == 0 && lone.x[0] == 1e9);
    assert(gauss(vector<vector<double>>{{1, 1, 2e9}, {1, -1, 0}}).solvable);
    assert(gauss(vector<vector<double>>{{1000, 1, 1e13}, {1, 1000, 1e13}}).solvable);
    assert(gauss(vector<vector<long double>>{{1, 1e9L}}).solvable);

    /// 0 = 999 and 0 = 1 next to x = 1e12, which a tolerance scaled by the largest right side of any row accepted
    assert(!gauss(vector<vector<double>>{{1, 0, 1e12}, {0, 0, 999}}).solvable);
    assert(!gauss(vector<vector<double>>{{1, 0, 1e12}, {0, 0, 1}}).solvable);
    assert(gauss(vector<vector<double>>{{1, 0, 1e12}, {0, 0, 0}}).solvable);
    /// 0 = 1e-12 is within eps of 0, which a scale not floored at 1 rejects
    assert(gauss(vector<vector<double>>{{1, 1, 1e-12}, {2, 2, 3e-12}}).solvable);

    /// Rows orthogonal to a large solution: right side 0, reduced through large ones, so their own scale rejects them
    for (long long it = 0; it < stress::scaled(20000); it++){
        int n = stress::rand_int(2, 6), m = stress::rand_int(2, 5);
        long long s = stress::rand_int(1, 100000000), ww = 0;
        vector<long long> w(m);
        for (auto& v : w) v = stress::rand_int(-11, 11), ww += v * v;
        if (ww == 0) continue;

        vector<vector<long long>> a(n, vector<long long>(m + 1, 0));
        for (auto& row : a){
            long long rw = 0;
            for (int j = 0; j < m; j++) row[j] = stress::rand_int(-11, 11), rw += row[j] * w[j];
            if (stress::rand_int(0, 1)) for (int j = 0; j < m; j++) row[j] = row[j] * ww - rw * w[j];
            for (int j = 0; j < m; j++) row[m] += row[j] * w[j] * s;
        }

        auto [solvable, res, free_variables] = gauss(to_double(a));
        assert(solvable && free_variables == m - exact_rank(a, m));
    }

    /// Small coefficients and a planted solution up to 1e9, so the right-hand side dwarfs every coefficient
    for (long long it = 0; it < stress::scaled(20000); it++){
        int n = stress::rand_int(1, 5), m = stress::rand_int(1, 5);
        vector<long long> x(m);
        for (auto& v : x) v = stress::rand_int(-1000000000, 1000000000);
        vector<vector<long long>> a = random_dependent(n, m + 1);
        for (auto& row : a){
            row[m] = 0;
            for (int j = 0; j < m; j++) row[j] %= 11, row[m] += row[j] * x[j];
        }

        vector<vector<double>> eq = to_double(a);
        auto [solvable, res, free_variables] = gauss(eq);
        assert(solvable && free_variables == m - exact_rank(a, m) && (int)res.size() == m);
        for (int i = 0; i < n; i++){
            double lhs = 0, scale = fabs(eq[i][m]);
            for (int j = 0; j < m; j++) lhs += eq[i][j] * res[j], scale = max(scale, fabs(eq[i][j] * res[j]));
            assert(fabs(lhs - eq[i][m]) <= 1e-9 * max(1.0, scale));
        }
    }

    for (long long it = 0; it < stress::scaled(20000); it++){
        int n = stress::rand_int(1, 5), m = stress::rand_int(1, 5);
        long long big = stress::rand_int(0, 2) ? 10 : 1000000;
        vector<vector<long long>> a(n, vector<long long>(m + 1));
        for (int i = 0; i < n; i++){
            int kind = i ? stress::rand_int(0, 3) : 0;
            for (int j = 0; j <= m; j++){
                if (kind == 0 || kind == 1) a[i][j] = stress::rand_int(-big, big);         /// independent row
                else if (kind == 2) a[i][j] = a[0][j] * 3;                                  /// dependent row
                else a[i][j] = a[0][j] + a[i - 1][j];                                       /// combination of rows
            }
            if (kind >= 2 && stress::rand_int(0, 2) == 0) a[i][m] += stress::rand_int(1, 5);  /// breaks consistency
        }

        vector<vector<double>> eq(n, vector<double>(m + 1));
        for (int i = 0; i < n; i++) for (int j = 0; j <= m; j++) eq[i][j] = a[i][j];
        int rank = exact_rank(a, m), expected = rank == exact_rank(a, m + 1) ? m - rank : -1;
        /// An extra equation y = 1e12 on a new variable, which a tolerance shared by all rows let hide a broken row
        if (stress::rand_int(0, 1)){
            for (auto& row : eq) row.insert(row.end() - 1, 0);
            eq.push_back(vector<double>(m + 2, 0));
            eq[n][m] = 1, eq[n][m + 1] = 1e12;
            n++, m++, rank++;
        }

        auto [solvable, res, free_variables] = gauss(eq);
        assert(free_variables == m - rank);
        assert(solvable == (expected >= 0));
        assert((int)res.size() == (solvable ? m : 0));
        if (solvable){
            for (int i = 0; i < n; i++){
                double lhs = 0, scale = fabs(eq[i][m]);
                for (int j = 0; j < m; j++) lhs += eq[i][j] * res[j], scale = max(scale, fabs(eq[i][j] * res[j]));
                assert(fabs(lhs - eq[i][m]) <= 1e-9 * max(1.0, scale));
            }
        }
    }

    /// Rank and inverse against the exact rank of integer matrices
    for (long long it = 0; it < stress::scaled(20000); it++){
        int n = stress::rand_int(0, 6), m = stress::rand_int(1, 6);
        vector<vector<long long>> a = random_dependent(n, m);
        assert(matrix_rank(to_double(a)) == exact_rank(a, m));

        vector<vector<long long>> square = random_dependent(n, n);
        vector<vector<double>> d = to_double(square);
        auto inv = matrix_inverse(d);
        assert(inv.has_value() == (exact_rank(square, n) == n));
        if (inv) assert((int)inv->size() == n && near_identity_product(d, *inv) && near_identity_product(*inv, d));
    }

    /// Rows multiplied by powers of ten from 1e-6 to 1e9 keep the rank, the solution and the inverse
    for (long long it = 0; it < stress::scaled(5000); it++){
        int n = stress::rand_int(1, 6), m = stress::rand_int(1, 6);
        vector<vector<long long>> a = random_dependent(n, m + 1);
        vector<long long> x(m);
        for (auto& v : x) v = stress::rand_int(-1000, 1000);
        for (auto& row : a){
            row[m] = 0;
            for (int j = 0; j < m; j++) row[m] += row[j] * x[j];
        }

        vector<vector<double>> eq = to_double(a);
        vector<double> factor(n);
        for (int i = 0; i < n; i++){
            factor[i] = pow(10.0, stress::rand_int(-6, 9));
            for (auto& v : eq[i]) v *= factor[i];
        }
        int rank = exact_rank(a, m);
        GaussSolution<double> sol = gauss(eq);
        assert(sol.solvable && sol.free_variables == m - rank);
        for (int i = 0; i < n; i++){
            double lhs = 0, scale = fabs(a[i][m]);
            for (int j = 0; j < m; j++) lhs += a[i][j] * sol.x[j], scale = max(scale, fabs(a[i][j] * sol.x[j]));
            assert(fabs(lhs - a[i][m]) <= 1e-9 * max(1.0, scale));
        }

        vector<vector<double>> coef(n, vector<double>(m));
        for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) coef[i][j] = eq[i][j];
        assert(matrix_rank(coef) == rank);

        vector<vector<long long>> square = random_dependent(n, n);
        vector<vector<double>> d = to_double(square);
        for (int i = 0; i < n; i++) for (auto& v : d[i]) v *= factor[i];
        auto inv = matrix_inverse(d);
        assert(inv.has_value() == (exact_rank(square, n) == n));
        if (inv) assert(near_identity_product(*inv, d));  /// d * inv scales entry (i, j) by factor[i] / factor[j]
    }

    /// Large random real matrices are invertible almost surely, and lose exactly one rank when a row is a combination
    for (long long it = 0; it < stress::scaled(40); it++){
        int n = stress::rand_int(1, 80);
        vector<vector<double>> a(n, vector<double>(n));
        for (auto& row : a) for (auto& x : row) x = stress::rand_int(-1000000, 1000000) / 1000.0;

        auto inv = matrix_inverse(a);
        assert(inv && near_identity_product(a, *inv) && near_identity_product(*inv, a));
        assert(matrix_rank(a) == n);

        if (n >= 2){
            int r = stress::rand_int(1, n - 1);
            for (int j = 0; j < n; j++) a[r][j] = a[0][j] * 2 - a[r - 1][j] * 0.5;
            assert(!matrix_inverse(a) && matrix_rank(a) == n - 1);
        }
    }

    return 0;
}
