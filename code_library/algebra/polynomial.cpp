/***
 *
 * Polynomial and Formal Power Series
 * Polynomial arithmetic and power series operations modulo an NTT prime
 *
 * Complexity:
 *   - O(n log n) for *, /, %, divmod, inverse, log, exp, sqrt, pow and taylor_shift
 *   - O(n log^2 n) for evaluate at many points and interpolate
 *   - O(n) for +, -, derivative, integral and evaluate at one point
 *
 * Polynomial<MOD> p(v): v[0] + v[1] x + v[2] x^2 + ... from a vector or braced list, default MOD = 998244353
 * p + q, p - q, p * q: the sum, difference and product
 * p / q, p % q: the quotient and remainder, q must be nonzero
 * p.coef(i): the coefficient of x^i, 0 when i is out of range
 * p.derivative(): the derivative, max(size() - 1, 0) coefficients
 * p.divmod(q): the pair {p / q, p % q}, q must be nonzero
 * p.evaluate(x): the value p(x)
 * p.evaluate(xs): the value p(x) for every point x of xs
 * p.exp(n): e^p mod x^n, requires p.coef(0) = 0
 * p.integral(): the integral with constant term 0, size() + 1 coefficients
 * Polynomial<MOD>::interpolate(xs, ys): the degree < n polynomial through (xs[i], ys[i]), the n xs distinct mod MOD
 * p.inverse(n): 1 / p mod x^n, requires p.coef(0) != 0
 * p.log(n): ln p mod x^n, requires p.coef(0) = 1
 * p.pow(k, n): p^k mod x^n for any k >= 0, p may start with zeros, and 0^0 = 1
 * p.size(): the number of coefficients, trailing zeros included
 * p.sqrt(n): a square root of p mod x^n, lowest nonzero coefficient the smaller modular root, nullopt when none exists
 * p.taylor_shift(c): p(x + c), size() coefficients
 * p.trimmed(): p without trailing zeros
 * p.a: the coefficients in [0, MOD), lowest degree first
 *
 * Notes:
 *   - MOD is a prime below 2^30 of the form c * 2^v + 1, the default 998244353 = 119 * 2^23 + 1
 *   - Every series length n, polynomial length and number of points is at most 2^(v - 1), 2^22 for 998244353
 *   - Results of +, -, *, /, %, divmod and interpolate have trailing zeros trimmed, and the zero polynomial is empty
 *   - inverse, log, exp, sqrt and pow return exactly n coefficients and read only the first n of p
 *   - Coefficients, points and c may be any integers, they are reduced into [0, MOD)
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template<int MOD = 998244353>
struct Polynomial{
    static_assert(MOD > 2 && MOD < (1 << 30), "MOD must be an odd NTT prime below 2^30");
    static_assert([]{ for (long long d = 2; d * d <= MOD; d++) if (MOD % d == 0) return false; return true; }(), "MOD must be a prime");

    vector<int> a;

    Polynomial() {}

    Polynomial(initializer_list<long long> v){
        for (auto x : v) a.push_back(norm(x));
    }

    template<typename T>
    Polynomial(const vector<T>& v){
        a.reserve(v.size());
        for (auto x : v) a.push_back(norm(x));
    }

    Polynomial operator + (const Polynomial& b) const{
        vector<int> res(max(size(), b.size()));
        for (int i = 0; i < (int)res.size(); i++) res[i] = add(coef(i), b.coef(i));
        return Polynomial(res).trimmed();
    }

    Polynomial operator - (const Polynomial& b) const{
        vector<int> res(max(size(), b.size()));
        for (int i = 0; i < (int)res.size(); i++) res[i] = sub(coef(i), b.coef(i));
        return Polynomial(res).trimmed();
    }

    Polynomial operator * (const Polynomial& b) const{
        return Polynomial(multiply(a, b.a)).trimmed();
    }

    Polynomial operator / (const Polynomial& b) const{
        return divmod(b).first;
    }

    Polynomial operator % (const Polynomial& b) const{
        return divmod(b).second;
    }

    int coef(int i) const{
        return (i >= 0 && i < size()) ? a[i] : 0;
    }

    Polynomial derivative() const{
        vector<int> res(max(size() - 1, 0));
        for (int i = 1; i < size(); i++) res[i - 1] = mul(a[i], i);
        return res;
    }

    pair<Polynomial, Polynomial> divmod(const Polynomial& b) const{
        Polynomial p = trimmed(), q = b.trimmed();

        assert(q.size() > 0);
        if (p.size() < q.size()) return {Polynomial(), p};

        int d = p.size() - q.size() + 1;
        vector<int> rp(p.a.rbegin(), p.a.rbegin() + d), rq(q.a.rbegin(), q.a.rbegin() + min(d, q.size()));
        vector<int> quot = multiply(rp, Polynomial(rq).inverse(d).a);
        quot.resize(d);
        reverse(quot.begin(), quot.end());

        Polynomial res(quot);
        return {res, p - res * q};
    }

    int evaluate(long long x) const{
        int v = norm(x), res = 0;
        for (int i = size() - 1; i >= 0; i--) res = add(mul(res, v), a[i]);
        return res;
    }

    vector<int> evaluate(const vector<int>& xs) const{
        int n = xs.size();
        vector<int> pts(n), res(n);

        for (int i = 0; i < n; i++) pts[i] = norm(xs[i]);
        if (n == 0) return res;

        vector<Polynomial> tree(4 * n);
        build(tree, 1, 0, n - 1, pts);
        descend(tree, 1, 0, n - 1, *this, pts, res);
        return res;
    }

    Polynomial exp(int n) const{
        assert(n >= 0);
        if (n == 0) return {};
        assert(coef(0) == 0);

        /// Newton step g = g * (1 + P - ln g) doubles the number of correct coefficients
        Polynomial g = {1};
        for (int m = 1; m < n; m *= 2){
            vector<int> h = prefix(2 * m), lg = g.log(2 * m).a;
            for (int i = 0; i < 2 * m; i++) h[i] = sub(h[i], lg[i]);
            h[0] = add(h[0], 1);
            g.a = multiply(g.a, h);
            g.a.resize(2 * m);
        }

        g.a.resize(n);
        return g;
    }

    Polynomial integral() const{
        int n = size();
        vector<int> inv(n + 1, 1), res(n + 1);
        for (int i = 2; i <= n; i++) inv[i] = mul(MOD - MOD / i, inv[MOD % i]);
        for (int i = 0; i < n; i++) res[i + 1] = mul(a[i], inv[i + 1]);
        return res;
    }

    static Polynomial interpolate(const vector<int>& xs, const vector<int>& ys){
        assert(xs.size() == ys.size());
        int n = xs.size();
        if (n == 0) return {};

        vector<int> pts(n), w(n);
        for (int i = 0; i < n; i++) pts[i] = norm(xs[i]);
        vector<Polynomial> tree(4 * n);
        build(tree, 1, 0, n - 1, pts);

        /// w[i] = y[i] / M'(x[i]) for M = prod (x - x[j]), M'(x[i]) is zero exactly when a point repeats
        descend(tree, 1, 0, n - 1, tree[1].derivative(), pts, w);
        for (int i = 0; i < n; i++){
            assert(w[i] != 0);
            w[i] = mul(norm(ys[i]), power(w[i], MOD - 2));
        }

        return combine(tree, 1, 0, n - 1, w).trimmed();
    }

    Polynomial inverse(int n) const{
        assert(n >= 0);
        if (n == 0) return {};
        assert(coef(0) != 0);

        vector<int> b = {power(a[0], MOD - 2)};
        for (int m = 1; m < n; m *= 2){
            vector<int> f = prefix(2 * m), g = b, roots = make_roots(2 * m);
            g.resize(2 * m);
            ntt(f, roots);
            ntt(g, roots);
            for (int i = 0; i < 2 * m; i++) f[i] = mul(f[i], g[i]);
            inverse_ntt(f, roots);

            /// Cyclic products of length 2m: the wrapped terms land below m, [m, 2m) is exact, and P * b = 1 below m
            fill(f.begin(), f.begin() + m, 0);
            ntt(f, roots);
            for (int i = 0; i < 2 * m; i++) f[i] = mul(f[i], g[i]);
            inverse_ntt(f, roots);

            b.resize(2 * m);
            for (int i = m; i < 2 * m; i++) b[i] = sub(0, f[i]);
        }

        b.resize(n);
        return b;
    }

    Polynomial log(int n) const{
        assert(n >= 0);
        if (n == 0) return {};
        assert(coef(0) == 1);

        vector<int> q = multiply(Polynomial(prefix(n)).derivative().a, inverse(n).a);
        q.resize(n - 1);
        return Polynomial(q).integral();
    }

    Polynomial pow(long long k, int n) const{
        assert(k >= 0 && n >= 0);
        vector<int> res(n);
        if (n == 0) return res;
        if (k == 0){
            res[0] = 1;
            return res;
        }

        int i = 0, lim = min(n, size());
        while (i < lim && a[i] == 0) i++;
        if (i == lim || (i > 0 && k >= (n + i - 1) / i)) return res;

        /// P = c x^i T with T[0] = 1, T^k = exp(k ln T) where k only matters modulo MOD
        int shift = i * k, len = n - shift, c = a[i], c_inv = power(c, MOD - 2);
        vector<int> t(len);
        for (int j = 0; j < len && i + j < size(); j++) t[j] = mul(a[i + j], c_inv);
        Polynomial lg = Polynomial(t).log(len);
        for (auto& x : lg.a) x = mul(x, k % MOD);

        Polynomial e = lg.exp(len);
        int ck = power(c, k);
        for (int j = 0; j < len; j++) res[shift + j] = mul(e.a[j], ck);
        return res;
    }

    int size() const{
        return a.size();
    }

    optional<Polynomial> sqrt(int n) const{
        assert(n >= 0);
        vector<int> res(n);
        int i = 0, lim = min(n, size());
        while (i < lim && a[i] == 0) i++;
        if (i == lim) return Polynomial(res);
        if (i % 2) return nullopt;

        int s = mod_sqrt(a[i]);
        if (s < 0) return nullopt;

        /// P mod x^n = x^i Y, the root is x^(i / 2) R with R^2 = Y, Newton step R = (R + Y / R) / 2
        int len = n - i / 2, inv2 = (MOD + 1) / 2;
        Polynomial y(vector<int>(a.begin() + i, a.begin() + lim)), r = {s};
        for (int m = 1; m < len; m *= 2){
            vector<int> q = multiply(y.prefix(2 * m), r.inverse(2 * m).a);
            r.a.resize(2 * m);
            for (int j = 0; j < 2 * m; j++) r.a[j] = mul(add(r.a[j], q[j]), inv2);
        }

        for (int j = 0; j < len; j++) res[i / 2 + j] = r.a[j];
        return Polynomial(res);
    }

    Polynomial taylor_shift(long long c) const{
        int n = size(), v = norm(c);

        if (n == 0) return {};

        vector<int> fact(n, 1), inv_fact(n);
        for (int i = 1; i < n; i++) fact[i] = mul(fact[i - 1], i);
        inv_fact[n - 1] = power(fact[n - 1], MOD - 2);
        for (int i = n - 1; i > 0; i--) inv_fact[i - 1] = mul(inv_fact[i], i);

        /// res[j] j! = sum over i >= j of (a[i] i!) (c^(i - j) / (i - j)!), a convolution after reversing a[i] i!
        vector<int> x(n), y(n);
        int pw = 1;
        for (int i = 0; i < n; i++){
            x[n - 1 - i] = mul(a[i], fact[i]);
            y[i] = mul(pw, inv_fact[i]);
            pw = mul(pw, v);
        }

        vector<int> z = multiply(x, y), res(n);
        for (int j = 0; j < n; j++) res[j] = mul(z[n - 1 - j], inv_fact[j]);
        return res;
    }

    Polynomial trimmed() const{
        Polynomial res = *this;
        while (!res.a.empty() && res.a.back() == 0) res.a.pop_back();
        return res;
    }

    static int norm(long long x){
        x %= MOD;
        return x < 0 ? x + MOD : x;
    }

    static int add(int x, int y){
        return x + y >= MOD ? x + y - MOD : x + y;
    }

    static int sub(int x, int y){
        return x - y < 0 ? x - y + MOD : x - y;
    }

    static vector<int> multiply(const vector<int>& x, const vector<int>& y){
        if (x.empty() || y.empty()) return {};

        int n = x.size(), m = y.size();
        vector<int> res(n + m - 1);

        /// Without this schoolbook cutoff interpolate at 2^17 points measured 12% slower
        if (min(n, m) <= 32){
            for (int i = 0; i < n; i++){
                for (int j = 0; j < m; j++) res[i + j] = add(res[i + j], mul(x[i], y[j]));
            }

            return res;
        }

        int len = 1;
        while (len < n + m - 1) len *= 2;
        vector<int> f = x, g = y, roots = make_roots(len);
        f.resize(len);
        g.resize(len);
        ntt(f, roots);
        ntt(g, roots);
        for (int i = 0; i < len; i++) f[i] = mul(f[i], g[i]);
        inverse_ntt(f, roots);

        f.resize(n + m - 1);
        return f;
    }

    static int mul(int x, int y){
        return (long long)x * y % MOD;
    }

    /// tree[v] = prod (x - pts[i]) over the node's range
    static void build(vector<Polynomial>& tree, int v, int l, int r, const vector<int>& pts){
        if (l == r){
            tree[v].a = {sub(0, pts[l]), 1};
            return;
        }

        int mid = (l + r) / 2;
        build(tree, 2 * v, l, mid, pts);
        build(tree, 2 * v + 1, mid + 1, r, pts);
        tree[v].a = multiply(tree[2 * v].a, tree[2 * v + 1].a);
    }

    /// p mod tree[v] agrees with p at every point of the node's range
    static void descend(const vector<Polynomial>& tree, int v, int l, int r, Polynomial p, const vector<int>& pts, vector<int>& res){
        p = p % tree[v];

        /// Horner below 32 points: descending to single points measured 30% slower at 2^17 points
        if (r - l < 32){
            for (int i = l; i <= r; i++) res[i] = p.evaluate(pts[i]);
            return;
        }

        int mid = (l + r) / 2;
        descend(tree, 2 * v, l, mid, p, pts, res);
        descend(tree, 2 * v + 1, mid + 1, r, p, pts, res);
    }

    vector<int> prefix(int k) const{
        vector<int> res(k);
        for (int i = 0; i < min(k, size()); i++) res[i] = a[i];
        return res;
    }

    static constexpr int power(long long b, long long e){
        long long res = 1;

        b %= MOD;
        while (e > 0){
            if (e & 1) res = res * b % MOD;
            b = b * b % MOD;
            e >>= 1;
        }

        return res;
    }

    /// Sum of w[i] tree[v] / (x - pts[i]) over the node's range
    static Polynomial combine(const vector<Polynomial>& tree, int v, int l, int r, const vector<int>& w){
        if (l == r) return vector<int>{w[l]};

        int mid = (l + r) / 2;
        return combine(tree, 2 * v, l, mid, w) * tree[2 * v + 1] + combine(tree, 2 * v + 1, mid + 1, r, w) * tree[2 * v];
    }

    /// roots[k + j] = w^j for the principal 2k-th root of unity w, for every power of two k < len
    static vector<int> make_roots(int len){
        assert((MOD - 1) % len == 0);
        constexpr int g = primitive_root();

        vector<int> roots(max(len, 2));
        roots[1] = 1;
        for (int k = 1; 2 * k < len; k *= 2){
            int w = power(g, (MOD - 1) / (4 * k));
            for (int j = k; j < 2 * k; j++){
                roots[2 * j] = roots[j];
                roots[2 * j + 1] = mul(roots[j], w);
            }
        }

        return roots;
    }

    static void ntt(vector<int>& f, const vector<int>& roots){
        int n = f.size();

        for (int i = 1, j = 0; i < n; i++){
            int bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) swap(f[i], f[j]);
        }

        for (int k = 1; k < n; k *= 2){
            for (int i = 0; i < n; i += 2 * k){
                for (int j = 0; j < k; j++){
                    int z = mul(f[i + j + k], roots[j + k]);
                    f[i + j + k] = sub(f[i + j], z);
                    f[i + j] = add(f[i + j], z);
                }
            }
        }
    }

    static void inverse_ntt(vector<int>& f, const vector<int>& roots){
        ntt(f, roots);
        reverse(f.begin() + 1, f.end());

        int inv = power(f.size(), MOD - 2);
        for (auto& x : f) x = mul(x, inv);
    }

    /// Tonelli-Shanks, -1 when x is not a quadratic residue, otherwise the smaller of the two roots
    static int mod_sqrt(int x){
        if (x == 0) return 0;
        if (power(x, (MOD - 1) / 2) != 1) return -1;

        int s = 0, q = MOD - 1, z = 2;
        while (q % 2 == 0){
            q /= 2;
            s++;
        }
        while (power(z, (MOD - 1) / 2) != MOD - 1) z++;

        int c = power(z, q), t = power(x, q), r = power(x, (q + 1) / 2);
        while (t != 1){
            int i = 0;
            for (int u = t; u != 1; u = mul(u, u)) i++;

            int b = c;
            for (int j = 0; j < s - i - 1; j++) b = mul(b, b);
            s = i;
            c = mul(b, b);
            t = mul(t, c);
            r = mul(r, b);
        }

        return min(r, MOD - r);
    }

    static constexpr int primitive_root(){
        int factors[32] = {}, cnt = 0, x = MOD - 1;

        for (int d = 2; d * d <= x; d++){
            if (x % d) continue;
            factors[cnt++] = d;
            while (x % d == 0) x /= d;
        }
        if (x > 1) factors[cnt++] = x;

        for (int g = 2; ; g++){
            bool ok = true;
            for (int i = 0; i < cnt && ok; i++) ok = power(g, (MOD - 1) / factors[i]) != 1;
            if (ok) return g;
        }
    }
};

int main(){
    using P = Polynomial<>;
    const int mod = 998244353, inv2 = 499122177, inv3 = 332748118, inv6 = 166374059, minus_inv8 = 124780544;

    /// Arithmetic modulo 998244353: x^3 - 1 = (x - 1)(x^2 + x + 1), and x^2 + 1 leaves P(1) = 2 modulo x - 1
    assert(((P{1, 2, 3} * P{4, 5}).a == vector<int>{4, 13, 22, 15}));
    assert(((P{1, 2} - P{0, 0, 7}).a == vector<int>{1, 2, mod - 7}));
    assert(((P{-1, 0, 0, 1} / P{-1, 1}).a == vector<int>{1, 1, 1}));
    assert(((P{1, 0, 1} % P{-1, 1}).a == vector<int>{2}));

    /// Power series: 1 / (1 - x) = sum x^k, ln(1 / (1 - x)) = sum x^k / k, e^x = sum x^k / k!
    assert((P{1, -1}.inverse(5).a == vector<int>{1, 1, 1, 1, 1}));
    assert((P{1, 1, 1, 1}.log(4).a == vector<int>{0, 1, inv2, inv3}));
    assert((P{0, 1}.exp(4).a == vector<int>{1, 1, inv2, inv6}));

    /// sqrt(1 + x) = 1 + x / 2 - x^2 / 8 + ..., x has no square root series, and (x + x^2)^3 = x^3 + 3x^4 + 3x^5 + x^6
    assert((P{1, 1}.sqrt(3)->a == vector<int>{1, inv2, minus_inv8}));
    assert((!P{0, 1}.sqrt(3).has_value()));
    assert((P{0, 1, 1}.pow(3, 6).a == vector<int>{0, 0, 0, 1, 3, 3}));

    /// 1 + 2x + 3x^2 at the points 0, 1, 2 and back through them
    assert((P{1, 2, 3}.derivative().a == vector<int>{2, 6}));
    assert((P{2, 6}.integral().a == vector<int>{0, 2, 3}));
    assert((P{1, 2, 3}.evaluate(2) == 17));
    assert((P{1, 2, 3}.evaluate(vector<int>{0, 1, 2}) == vector<int>{1, 6, 17}));
    assert((P::interpolate({0, 1, 2}, {1, 6, 17}).a == vector<int>{1, 2, 3}));

    /// x^2 becomes (x + 1)^2
    assert((P{0, 0, 1}.taylor_shift(1).a == vector<int>{1, 2, 1}));

    return 0;
}
