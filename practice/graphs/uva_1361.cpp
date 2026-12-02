/***
 *
 * Cactus Graph
 * Recognizes edge and vertex cacti, lists their cycles and builds the cactus tree
 *
 * Complexity: O(n + m)
 *
 * Cactus g(n): nodes are 0 to n - 1
 * g.add_edge(u, v): adds an edge and returns its id, ids count up from 0
 * g.build(): returns g.edge_cactus and sets g.vertex_cactus, the fields below are valid only when it returns true
 * g.cycles[i]: vertices around cycle i, starting at the one closest to its DFS root
 * g.cycle_edges[i][j]: index of the edge joining cycles[i][j] and cycles[i][(j + 1) % len]
 * g.cycle_of[e]: cycle holding edge e, -1 when e lies on no cycle (a bridge)
 * g.tree: forest on n + cycles.size() nodes, node n + i joined to every vertex of cycle i, each bridge kept as is
 *
 * Notes:
 *   - Edge cactus: every edge lies on at most one simple cycle
 *   - Vertex cactus: every vertex lies on at most one simple cycle, so every vertex cactus is an edge cactus
 *   - A disconnected graph qualifies when every component does, check connectivity separately if needed
 *   - Parallel edges and self loops are allowed: a doubled edge is a cycle of length 2, a self loop one of length 1
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct Cactus{
    int n;
    bool edge_cactus = false, vertex_cactus = false;
    vector<vector<pair<int, int>>> adj; /// (neighbor, edge index)
    vector<pair<int, int>> edges;
    vector<vector<int>> cycles, cycle_edges, tree;
    vector<int> cycle_of;

    Cactus(int n) : n(n), adj(n) {}

    int add_edge(int u, int v){
        adj[u].push_back({v, (int)edges.size()});
        adj[v].push_back({u, (int)edges.size()});
        edges.push_back({u, v});
        return edges.size() - 1;
    }

    bool build(){
        edge_cactus = vertex_cactus = false;
        cycles.clear(), cycle_edges.clear(), tree.clear();
        cycle_of.assign(edges.size(), -1);
        if (!find_cycles()) return false;

        edge_cactus = vertex_cactus = true;
        vector<int> on_cycles(n, 0);
        for (auto& cycle : cycles){
            for (int x : cycle) vertex_cactus &= ++on_cycles[x] <= 1;
        }

        tree.assign(n + cycles.size(), {});
        for (int i = 0; i < (int)cycles.size(); i++){
            for (int x : cycles[i]) tree[x].push_back(n + i), tree[n + i].push_back(x);
        }
        for (int e = 0; e < (int)edges.size(); e++){
            int u = edges[e].first, v = edges[e].second;
            if (cycle_of[e] == -1) tree[u].push_back(v), tree[v].push_back(u);
        }

        return true;
    }

    /// Every non-tree edge closes exactly one cycle with tree edges, a tree edge claimed twice breaks the edge cactus
    bool find_cycles(){
        vector<int> parent_edge(n, -1), it(n, 0), stack;
        vector<char> state(n, 0), used(edges.size(), 0);

        for (int s = 0; s < n; s++){
            if (state[s]) continue;
            state[s] = 1;
            stack.push_back(s);
            while (!stack.empty()){
                int u = stack.back();
                if (it[u] == (int)adj[u].size()){
                    state[u] = 2;
                    stack.pop_back();
                    continue;
                }

                int v, id;
                tie(v, id) = adj[u][it[u]++];
                if (used[id]) continue;
                used[id] = 1;
                if (!state[v]){
                    parent_edge[v] = id, state[v] = 1;
                    stack.push_back(v);
                }
                /// A finished v has already used all its edges, so an unused edge always leads up to an ancestor
                else if (!close_cycle(u, v, id, parent_edge)) return false;
            }
        }

        return true;
    }

    bool close_cycle(int u, int v, int id, const vector<int>& parent_edge){
        int c = cycles.size();
        vector<int> cycle = {u}, path;

        for (int x = u; x != v; ){
            int e = parent_edge[x];
            if (cycle_of[e] != -1) return false;
            cycle_of[e] = c;
            path.push_back(e);
            x = edges[e].first ^ edges[e].second ^ x;
            cycle.push_back(x);
        }

        reverse(cycle.begin(), cycle.end());
        reverse(path.begin(), path.end());
        cycle_of[id] = c;
        path.push_back(id);
        cycles.push_back(cycle);
        cycle_edges.push_back(path);
        return true;
    }
};

/***
 *
 * Big Integer
 * Arbitrary precision signed integers that behave like C++ integers
 *
 * Complexity, for numbers of n and m digits:
 *   - +, -, comparisons, to_string and stream I/O: O(n + m)
 *   - *: O(n m) below about 860 digits, O(n^1.58) above, O((n + m) log(n + m)) once both have about 6300 digits
 *   - / and %: O(n) for a divisor below 10^9, else O((n - m) m), O(n log n) once divisor and quotient pass 3600 digits
 *
 * Bignum x(v): the long long v, 0 by default
 * Bignum x(s): the decimal string s, an optional sign then at least one digit, leading zeros allowed
 *
 * x + y: the sum, either side may be a long long
 * x - y: the difference
 * x * y: the product
 * x / y: the quotient truncated toward zero, y != 0
 * x % y: the remainder with the sign of x, y != 0
 * -x: the negation
 * x += y: x + y stored in x, likewise -=, *=, /= and %=
 * x < y: the comparison, likewise <=, >, >=, == and !=
 *
 * x.to_string(): the decimal digits, with a leading - when x is negative
 * cin >> x: reads one whitespace separated decimal token
 * cout << x: writes x.to_string()
 *
 * Notes:
 *   - Prefer compound operators in loops: x += y reuses storage, *=, /= and %= by a long long below 10^9 never allocate
 *   - x / y and x % y each run the full division, so needing both costs two
 *   - At -O2, multiplying two 2 * 10^6 digit numbers takes ~0.15 s and dividing 2 * 10^6 digits by 10^6 digits ~0.5 s
 *   - Requires __int128 (64-bit GCC or Clang)
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct Bignum{
    static const uint32_t BASE = 1000000000;
    static const size_t NTT_MAX = 1 << 23;

    static const int KARATSUBA_CUTOFF = 96;
    static const int NTT_CUTOFF = 700;
    static const int NEWTON_CUTOFF = 400;

    typedef vector<uint32_t> Limbs;

    bool neg = false;      /// false for zero, so 0 has one representation and == can compare fields
    Limbs limbs;           /// 9 decimal digits each, value = sum limbs[i] * 10^(9i), no zero limbs at the top

    Bignum(long long v = 0){
        neg = v < 0;
        for (unsigned long long x = neg ? 0ULL - v : v; x; x /= BASE) limbs.push_back(x % BASE);
    }

    explicit Bignum(const string& s){
        size_t i = 0;

        if (i < s.size() && (s[i] == '+' || s[i] == '-')) neg = s[i++] == '-';
        assert(i < s.size());

        for (size_t j = s.size(); j > i; j -= min<size_t>(9, j - i)){
            uint32_t limb = 0;
            for (size_t k = j - min<size_t>(9, j - i); k < j; k++){
                assert(isdigit(s[k]));
                limb = limb * 10 + (s[k] - '0');
            }
            limbs.push_back(limb);
        }

        trim();
    }

    Bignum(Limbs&& x, bool negative) : neg(negative), limbs(move(x)){
        trim();
    }

    friend Bignum operator + (const Bignum& x, const Bignum& y){
        if (x.neg == y.neg) return Bignum(add(x.limbs, y.limbs), x.neg);
        if (cmp(x.limbs, y.limbs) >= 0) return Bignum(sub(x.limbs, y.limbs), x.neg);
        return Bignum(sub(y.limbs, x.limbs), y.neg);
    }

    friend Bignum operator - (const Bignum& x, const Bignum& y){
        return x + (-y);
    }

    friend Bignum operator * (const Bignum& x, const Bignum& y){
        return Bignum(mul(x.limbs, y.limbs), x.neg != y.neg);
    }

    friend Bignum operator / (const Bignum& x, const Bignum& y){
        return Bignum(divmod(x.limbs, y.limbs).first, x.neg != y.neg);
    }

    friend Bignum operator % (const Bignum& x, const Bignum& y){
        return Bignum(divmod(x.limbs, y.limbs).second, x.neg);
    }

    Bignum operator - () const{
        Bignum res = *this;
        if (!res.limbs.empty()) res.neg = !res.neg;
        return res;
    }

    Bignum& operator += (const Bignum& y){ return add_signed(y.limbs, y.neg); }
    Bignum& operator -= (const Bignum& y){ return add_signed(y.limbs, !y.neg); }
    Bignum& operator *= (const Bignum& y){ return *this = *this * y; }
    Bignum& operator /= (const Bignum& y){ return *this = *this / y; }
    Bignum& operator %= (const Bignum& y){ return *this = *this % y; }

    Bignum& operator *= (long long y){
        if (y <= -(long long)BASE || y >= (long long)BASE) return *this *= Bignum(y);
        if (y < 0) neg = !neg, y = -y;
        mul_small(limbs, y);
        trim();
        return *this;
    }

    Bignum& operator /= (long long y){
        assert(y != 0);
        if (y <= -(long long)BASE || y >= (long long)BASE) return *this /= Bignum(y);
        if (y < 0) neg = !neg, y = -y;
        divmod_small(limbs, y);
        trim();
        return *this;
    }

    Bignum& operator %= (long long y){
        assert(y != 0);
        if (y <= -(long long)BASE || y >= (long long)BASE) return *this %= Bignum(y);
        uint32_t r = divmod_small(limbs, y < 0 ? -y : y);
        limbs.assign(r ? 1 : 0, r);
        trim();
        return *this;
    }

    friend bool operator == (const Bignum& x, const Bignum& y){ return x.neg == y.neg && x.limbs == y.limbs; }
    friend bool operator != (const Bignum& x, const Bignum& y){ return !(x == y); }
    friend bool operator < (const Bignum& x, const Bignum& y){
        if (x.neg != y.neg) return x.neg;
        return x.neg ? cmp(y.limbs, x.limbs) < 0 : cmp(x.limbs, y.limbs) < 0;
    }
    friend bool operator > (const Bignum& x, const Bignum& y){ return y < x; }
    friend bool operator <= (const Bignum& x, const Bignum& y){ return !(y < x); }
    friend bool operator >= (const Bignum& x, const Bignum& y){ return !(x < y); }

    string to_string() const{
        if (limbs.empty()) return "0";
        string s = (neg ? "-" : "") + std::to_string(limbs.back());
        size_t pos = s.size();
        s.resize(pos + 9 * (limbs.size() - 1));

        for (int i = (int)limbs.size() - 2; i >= 0; i--){
            uint32_t v = limbs[i];
            for (int k = 8; k >= 0; k--){
                s[pos + k] = '0' + v % 10;
                v /= 10;
            }
            pos += 9;
        }

        return s;
    }

    friend istream& operator >> (istream& is, Bignum& x){
        string s;
        if (is >> s) x = Bignum(s);
        return is;
    }

    friend ostream& operator << (ostream& os, const Bignum& x){
        return os << x.to_string();
    }

    Bignum& add_signed(const Limbs& y, bool y_neg){
        if (neg == y_neg){
            limbs.resize(max(limbs.size(), y.size()) + 1);
            add_to(limbs, y, 0);
        }
        else if (cmp(limbs, y) >= 0) sub_from(limbs, y);
        else{
            Limbs d = y;
            sub_from(d, limbs);
            limbs = move(d), neg = y_neg;
        }

        trim();
        return *this;
    }

    void trim(){
        trim(limbs);
        if (limbs.empty()) neg = false;
    }

    static void trim(Limbs& x){
        while (!x.empty() && !x.back()) x.pop_back();
    }

    static int cmp(const Limbs& x, const Limbs& y){
        if (x.size() != y.size()) return x.size() < y.size() ? -1 : 1;
        for (int i = (int)x.size() - 1; i >= 0; i--){
            if (x[i] != y[i]) return x[i] < y[i] ? -1 : 1;
        }

        return 0;
    }

    static Limbs add(const Limbs& x, const Limbs& y){
        Limbs res(max(x.size(), y.size()) + 1);
        add_to(res, x, 0), add_to(res, y, 0);
        trim(res);
        return res;
    }

    /// Requires x >= y
    static Limbs sub(Limbs x, const Limbs& y){
        sub_from(x, y);
        trim(x);
        return x;
    }

    static void add_to(Limbs& res, const Limbs& y, size_t offset){
        uint32_t carry = 0;
        size_t i = offset;

        for (uint32_t v : y){
            uint32_t s = res[i] + v + carry;
            carry = s >= BASE;
            res[i++] = carry ? s - BASE : s;
        }

        for (; carry; i++){
            carry = res[i] == BASE - 1;
            res[i] = carry ? 0 : res[i] + 1;
        }
    }

    /// Requires x >= y
    static void sub_from(Limbs& x, const Limbs& y){
        int borrow = 0;
        size_t i = 0;

        for (uint32_t v : y){
            long long d = (long long)x[i] - v - borrow;
            borrow = d < 0;
            x[i++] = borrow ? d + BASE : d;
        }

        for (; borrow; i++){
            borrow = x[i] == 0;
            x[i] = borrow ? BASE - 1 : x[i] - 1;
        }
    }

    static Limbs mul(const Limbs& x, const Limbs& y){
        if (x.size() < y.size()) return mul(y, x);
        size_t n = x.size(), m = y.size();
        if (m <= 1){
            if (!m) return {};
            Limbs res = x;
            mul_small(res, y[0]);
            trim(res);
            return res;
        }
        if (m < KARATSUBA_CUTOFF) return mul_schoolbook(x, y);
        if (m >= NTT_CUTOFF && n + m - 1 <= NTT_MAX) return mul_ntt(x, y);

        /// Beyond NTT_MAX the split below keeps recursing until the pieces fit the transform
        Limbs res(n + m + 1);
        if (n >= 2 * m){
            for (size_t i = 0; i < n; i += m){
                Limbs chunk(x.begin() + i, x.begin() + min(n, i + m));
                trim(chunk);
                add_to(res, mul(chunk, y), i);
            }
            trim(res);
            return res;
        }

        /// Karatsuba: x * y = z2 * B^2h + z1 * B^h + z0 with z1 = (x0 + x1)(y0 + y1) - z0 - z2
        size_t h = n / 2;
        Limbs x0(x.begin(), x.begin() + h), x1(x.begin() + h, x.end());
        Limbs y0(y.begin(), y.begin() + h), y1(y.begin() + h, y.end());
        trim(x0), trim(y0);

        Limbs z0 = mul(x0, y0), z2 = mul(x1, y1), z1 = mul(add(x0, x1), add(y0, y1));
        sub_from(z1, z0), sub_from(z1, z2);
        trim(z1);

        add_to(res, z0, 0), add_to(res, z1, h), add_to(res, z2, 2 * h);
        trim(res);
        return res;
    }

    /// Always appends the carry limb, even 0, since Knuth D's normalized dividend needs that extra top limb
    static void mul_small(Limbs& x, uint32_t f){
        unsigned long long carry = 0;
        for (auto& limb : x){
            unsigned long long cur = (unsigned long long)limb * f + carry;
            limb = cur % BASE, carry = cur / BASE;
        }

        x.push_back(carry);
    }

    /// 64-bit rows fold carries every 18 rows as 18 * (BASE - 1)^2 < 2^64, ~1.5x faster than 128-bit column sums
    static Limbs mul_schoolbook(const Limbs& x, const Limbs& y){
        if (x.empty() || y.empty()) return {};
        size_t n = x.size(), m = y.size();
        vector<unsigned long long> acc(n + m + 1);

        for (size_t i = 0, last = 0; i < n; i++){
            unsigned long long xi = x[i], *r = acc.data() + i;
            for (size_t j = 0; j < m; j++) r[j] += xi * y[j];
            if (i - last == 17 || i == n - 1){
                unsigned long long carry = 0;
                for (size_t k = last; k < i + m || carry; k++){
                    unsigned long long t = acc[k] + carry;
                    acc[k] = t % BASE, carry = t / BASE;
                }
                last = i + 1;
            }
        }

        Limbs res(acc.begin(), acc.end() - 1);
        trim(res);
        return res;
    }

    /// Primes with root 3 and 2^23 | p - 1, CRT exact as coefficients < 2^22 * 10^18 < P1 * P2 * P3 ~ 7.9 * 10^25
    static Limbs mul_ntt(const Limbs& x, const Limbs& y){
        const uint32_t P1 = 998244353, P2 = 167772161, P3 = 469762049;
        size_t len = x.size() + y.size() - 1, n = 1;

        while (n < len) n <<= 1;

        vector<uint32_t> r1 = convolve_mod<P1>(x, y, n), r2 = convolve_mod<P2>(x, y, n), r3 = convolve_mod<P3>(x, y, n);

        const unsigned long long inv1 = pow_mod<P2>(P1, P2 - 2), p12 = (unsigned long long)P1 * P2;
        const unsigned long long inv12 = pow_mod<P3>(p12, P3 - 2);
        Limbs res(len + 1);
        unsigned __int128 carry = 0;
        for (size_t i = 0; i < len; i++){
            unsigned long long a1 = r1[i];
            unsigned long long a2 = (r2[i] + P2 - a1 % P2) * inv1 % P2;
            unsigned long long a3 = (r3[i] + P3 - (a1 + a2 * P1) % P3) * inv12 % P3;
            carry += a1 + a2 * P1 + (unsigned __int128)a3 * p12;
            res[i] = carry % BASE, carry /= BASE;
        }

        res[len] = carry;
        trim(res);
        return res;
    }

    /// Cyclic convolution of x and y modulo MOD with n points, n a power of 2 dividing MOD - 1
    template<uint32_t MOD>
    static vector<uint32_t> convolve_mod(const Limbs& x, const Limbs& y, size_t n){
        vector<uint32_t> fx(n), fy(n);

        for (size_t i = 0; i < x.size(); i++) fx[i] = x[i] % MOD;
        for (size_t i = 0; i < y.size(); i++) fy[i] = y[i] % MOD;

        vector<uint32_t> rt = ntt_roots<MOD>(n, false);
        ntt<MOD>(fx, rt, false), ntt<MOD>(fy, rt, false);

        unsigned long long inv_n = pow_mod<MOD>(n, MOD - 2);
        for (size_t i = 0; i < n; i++) fx[i] = (unsigned long long)fx[i] * fy[i] % MOD * inv_n % MOD;

        ntt<MOD>(fx, ntt_roots<MOD>(n, true), true);
        return fx;
    }

    /// rt[len + j] = w^j for the primitive 2 * len-th root of unity w (inverted if inverse), len = 1, 2, 4, ... < n
    template<uint32_t MOD>
    static vector<uint32_t> ntt_roots(size_t n, bool inverse){
        vector<uint32_t> rt(max<size_t>(n, 2));

        for (size_t len = 1; len < n; len <<= 1){
            unsigned long long w = pow_mod<MOD>(3, (MOD - 1) / (2 * len));
            if (inverse) w = pow_mod<MOD>(w, MOD - 2);

            rt[len] = 1;
            for (size_t j = 1; j < len; j++) rt[len + j] = rt[len + j - 1] * w % MOD;
        }

        return rt;
    }

    template<uint32_t MOD>
    static uint32_t pow_mod(unsigned long long b, unsigned long long e){
        unsigned long long res = 1;
        for (b %= MOD; e; e >>= 1, b = b * b % MOD){
            if (e & 1) res = res * b % MOD;
        }

        return res;
    }

    template<uint32_t MOD>
    static void ntt(vector<uint32_t>& f, const vector<uint32_t>& rt, bool inverse){
        size_t n = f.size();

        if (!inverse){
            for (size_t len = n >> 1; len; len >>= 1){
                for (size_t i = 0; i < n; i += 2 * len){
                    for (size_t j = 0; j < len; j++){
                        uint32_t u = f[i + j], v = f[i + j + len];
                        f[i + j] = u + v >= MOD ? u + v - MOD : u + v;
                        f[i + j + len] = (unsigned long long)(u + MOD - v) * rt[len + j] % MOD;
                    }
                }
            }

            return;
        }

        for (size_t len = 1; len < n; len <<= 1){
            for (size_t i = 0; i < n; i += 2 * len){
                for (size_t j = 0; j < len; j++){
                    uint32_t u = f[i + j], v = (unsigned long long)f[i + j + len] * rt[len + j] % MOD;
                    f[i + j] = u + v >= MOD ? u + v - MOD : u + v;
                    f[i + j + len] = u >= v ? u - v : u + MOD - v;
                }
            }
        }
    }

    /// Returns {|x| / |y|, |x| % |y|}
    static pair<Limbs, Limbs> divmod(const Limbs& x, const Limbs& y){
        assert(!y.empty());
        if (cmp(x, y) < 0) return {{}, x};
        if (y.size() == 1){
            Limbs q = x;
            uint32_t r = divmod_small(q, y[0]);
            return {q, r ? Limbs{r} : Limbs{}};
        }

        size_t quotient_limbs = x.size() - y.size() + 1;
        if (y.size() >= NEWTON_CUTOFF && quotient_limbs >= NEWTON_CUTOFF) return divmod_newton(x, y);
        return divmod_knuth(x, y);
    }

    static uint32_t divmod_small(Limbs& x, uint32_t d){
        /// A multiply by inv replaces each division: inv underestimates 2^64 / d, so q is low by at most 1
        unsigned long long inv = ~0ULL / d, rem = 0;

        for (int i = (int)x.size() - 1; i >= 0; i--){
            unsigned long long cur = rem * BASE + x[i], q = (unsigned __int128)cur * inv >> 64;
            rem = cur - q * d;
            if (rem >= d) q++, rem -= d;
            x[i] = q;
        }

        trim(x);
        return rem;
    }

    static pair<Limbs, Limbs> divmod_newton(const Limbs& x, const Limbs& y){
        size_t n = x.size(), m = y.size(), L = n - m + 2;

        if (m >= L){
            Limbs ys = shift_right(y, m - L);
            return fix_quotient(x, y, shift_right(mul(shift_right(x, m - L), reciprocal(ys)), 2 * L));
        }

        Limbs inv = reciprocal(y), q(n), r;
        for (size_t b = (n - 1) / m + 1; b-- > 0;){
            Limbs cur = shift_left(r, m);
            copy(x.begin() + b * m, x.begin() + min(n, (b + 1) * m), cur.begin());
            trim(cur);

            pair<Limbs, Limbs> step = fix_quotient(cur, y, shift_right(mul(cur, inv), 2 * m));
            copy(step.first.begin(), step.first.end(), q.begin() + b * m);
            r = move(step.second);
        }

        trim(q);
        return {q, r};
    }

    static Limbs reciprocal(const Limbs& y){
        size_t L = y.size();

        if (L <= NEWTON_CUTOFF){
            Limbs power(2 * L + 1);
            power[2 * L] = 1;
            return divmod_knuth(power, y).first;
        }

        size_t h = L / 2 + 2;
        Limbs r = reciprocal(shift_right(y, L - h));

        Limbs power(L + h + 1), t = mul(y, r);
        power[L + h] = 1;

        bool below = cmp(t, power) > 0;
        Limbs e = shift_right(below ? sub(t, power) : sub(power, t), h - 1);
        Limbs correction = shift_right(mul(r, e), h + 1);

        Limbs res = shift_left(r, L - h);
        return below ? sub(res, correction) : add(res, correction);
    }

    static Limbs shift_right(const Limbs& x, size_t k){
        return k >= x.size() ? Limbs{} : Limbs(x.begin() + k, x.end());
    }

    static Limbs shift_left(const Limbs& x, size_t k){
        Limbs res(k + x.size());
        copy(x.begin(), x.end(), res.begin() + k);
        return res;
    }

    static pair<Limbs, Limbs> fix_quotient(const Limbs& x, const Limbs& y, Limbs q){
        Limbs p = mul(q, y);

        while (cmp(p, x) > 0){
            sub_from(q, {1}), trim(q);
            sub_from(p, y), trim(p);
        }

        Limbs r = sub(x, p);
        while (cmp(r, y) >= 0){
            q = add(q, {1});
            sub_from(r, y), trim(r);
        }

        return {q, r};
    }

    /// Knuth's algorithm D, requires |x| >= |y| and y with at least 2 limbs
    static pair<Limbs, Limbs> divmod_knuth(const Limbs& x, const Limbs& y){
        uint32_t norm = BASE / (y.back() + 1ULL);
        Limbs u = x, v = y;

        mul_small(u, norm), mul_small(v, norm);
        v.pop_back();

        size_t n = v.size(), m = u.size() - n;
        Limbs q(m);
        for (size_t j = m; j-- > 0;){
            unsigned long long num = (unsigned long long)u[j + n] * BASE + u[j + n - 1];
            unsigned long long qhat = num / v[n - 1], rhat = num % v[n - 1];
            while (qhat >= BASE || qhat * v[n - 2] > rhat * BASE + u[j + n - 2]){
                qhat--, rhat += v[n - 1];
                if (rhat >= BASE) break;
            }

            long long borrow = 0;
            unsigned long long carry = 0;
            for (size_t i = 0; i < n; i++){
                unsigned long long p = qhat * v[i] + carry;
                carry = p / BASE;
                long long d = (long long)u[i + j] - (long long)(p % BASE) - borrow;
                borrow = d < 0;
                u[i + j] = borrow ? d + BASE : d;
            }
            long long top = (long long)u[j + n] - (long long)carry - borrow;

            if (top < 0){
                qhat--;
                uint32_t c = 0;
                for (size_t i = 0; i < n; i++){
                    uint32_t s = u[i + j] + v[i] + c;
                    c = s >= BASE;
                    u[i + j] = c ? s - BASE : s;
                }
                top += c;
            }
            u[j + n] = top;
            q[j] = qhat;
        }

        u.resize(n);
        trim(u), trim(q);
        divmod_small(u, norm);
        return {q, u};
    }
};

/***
 *
 * Fast I/O
 * Buffered stdin and stdout, about 5x faster than scanf for integers, interactive problems included
 *
 * Complexity: O(1) amortized per character, one system call per buffer of up to 8192 bytes
 *
 * fio::flush(): writes the pending output now, which also happens at normal exit
 * fio::read(a, b, ...): reads whitespace separated values into a, b, ..., returns the count read before the input ended
 * fio::read_char(): the next input byte, whitespace included, EOF at the end of input
 * fio::read_line(s): reads one line into s without its newline or a trailing \r, false only at the end of input
 * fio::write(a, b, ...): writes a, b, ... space separated and ends the line, a vector argument on its own line
 * fio::fixed(x, digits): a floating x with exactly digits digits after the point, the same text as printf("%.*f")
 *
 * Notes:
 *   - read takes any integer including __int128, float, double, long double, strings, chars and vectors of these
 *   - Reading into a char array does not compile: read a string, or a grid as vector<string>
 *   - write takes integers, strings, chars, vectors of these and fio::fixed values
 *   - Once fio handles a stream, use nothing else on it: scanf, printf, cin or cout would reorder the input or output
 *   - An integer read skips everything up to the next digit or -, words included, where scanf fails and reads nothing
 *   - A char reads one non-space character
 *   - A number or string read eats the byte after it: read_line next gets the next line after "9\n", "" after "9\r\n"
 *   - A text line after a number line, under any line ending: read_line(s), k = stoi(s), then read_line(text)
 *   - A loop over read_char() parses characters 2-3x faster than read(char) and about 4x faster than read(string)
 *   - A vector reads exactly its current size, so read a length first: read(n); a.resize(n); read(a);
 *   - read(u, ar[u], d) binds ar[u] before u is read, so read an index on its own first: read(u); read(ar[u], d);
 *   - Writing a float without fixed() does not compile, so its precision is always chosen
 *   - fixed() is about 8x faster than printf while |x| * 10^digits < 2^52 and digits <= 18, as fast as printf otherwise
 *   - A floating token read keeps its first 127 characters
 *   - A float, double or long double read gives strtof's, strtod's or strtold's value, 2-3x faster on short decimals
 *   - Interactive problems need no flush(): pending output is written each time the input buffer runs empty
 *   - Output is lost on abnormal termination such as abort() or _exit()
 *
***/

#include <bits/stdtr1c++.h>
#include <unistd.h>  /// read() and write(), which MinGW's unistd.h also declares, so Windows judges compile them too

using namespace std;

/// Global buffers on purpose: a second reader would split stdin between two buffers, a second writer reorder stdout
namespace fio{
    const int BUF_SIZE = 8192;

    int buf_len = 0, inptr = 0, outptr = 0;
    char inbuf[BUF_SIZE], outbuf[BUF_SIZE], tmpbuf[128];

    /// write, not fwrite: fwrite strands bytes in stdout's buffer, and fflush after it costs a second call, 7% slower
    void flush(){
        int done = 0;
        while (done < outptr){
            int len = ::write(1, outbuf + done, outptr - done);
            if (len <= 0) break;
            done += len;
        }
        outptr = 0;
    }

    /// Returns int so that EOF never collides with a 0xFF byte or with an unsigned char platform
    inline int read_char(){
        if (inptr >= buf_len){
            /// An interactive judge answers only after it has read our query, so the query leaves before we wait
            flush();

            /// read returns the bytes available, fread waits for all 8192 or EOF: a deadlock on an interactive pipe
            inptr = 0, buf_len = ::read(0, inbuf, BUF_SIZE);
            if (buf_len <= 0) return EOF;
        }

        return (unsigned char)inbuf[inptr++];
    }

    /// Catches every integer the overloads below miss, so __int128 needs no is_integral specialization (breaks C++20)
    template <typename T>
    bool read_one(T &x){
        int c = ' ', neg = 0;

        while (c != '-' && !isdigit(c) && c != EOF) c = read_char();
        if (c == '-') neg = 1, c = read_char();
        if (c == EOF) return false;

        /// A local, since an int x may alias inptr or buf_len and writing it per digit forces their reload from memory
        T v = 0;

        /// Accumulate as negative so that the minimum value (e.g. INT_MIN) does not overflow
        while (isdigit(c)){
            v = v * 10 - (c - '0');

            /// The digits already buffered are read through a local pointer, 15% faster than a read_char call per digit
            const char *p = inbuf + inptr, *end = inbuf + buf_len;
            while (p < end && (unsigned)(*p - '0') < 10) v = v * 10 - (*p++ - '0');
            inptr = p - inbuf;

            /// A buffered non-digit ends the number and is eaten, else the digits may go on after a refill
            if (p < end){
                inptr++;
                break;
            }
            c = read_char();
        }
        x = neg ? v : -v;

        return true;
    }

    /// The C locale's isspace set, false for EOF, and 1.4-1.7x faster for strings and chars than isspace's table lookup
    inline bool is_space(int c){
        return c == ' ' || (c >= '\t' && c <= '\r');
    }

    /// Returns the length kept in tmpbuf, 0 only at the end of input
    int read_token(){
        int c = ' ', len = 0;

        while (is_space(c)) c = read_char();
        if (c == EOF) return 0;

        for (; !is_space(c) && c != EOF; c = read_char()){
            if (len + 1 < (int)sizeof(tmpbuf)) tmpbuf[len++] = c;
        }
        tmpbuf[len] = 0;
        return len;
    }

    /// Digits m and 10^|e| both exact in F round once, as parse does: 2-3x faster than parse on short tokens
    template <typename F, F (*parse)(const char *, char **)>
    bool read_floating(F &x, int max_len, unsigned long long max_mantissa, int max_exp){
        int len = read_token();
        if (!len) return false;

        /// x87 arithmetic (FLT_EVAL_METHOD != 0) rounds float and double twice, long double once
        bool own_width = !FLT_EVAL_METHOD || is_same<F, long double>::value;

        /// A longer token skips the digit scan, which would make its parse about 10% slower
        if (len <= max_len && own_width){
            static const F p10[] = {1e0L, 1e1L, 1e2L, 1e3L, 1e4L, 1e5L, 1e6L, 1e7L, 1e8L, 1e9L,
                                    1e10L, 1e11L, 1e12L, 1e13L, 1e14L, 1e15L, 1e16L, 1e17L, 1e18L, 1e19L,
                                    1e20L, 1e21L, 1e22L, 1e23L, 1e24L, 1e25L, 1e26L, 1e27L};
            const unsigned char *s = (const unsigned char *)tmpbuf + (*tmpbuf == '-' || *tmpbuf == '+');
            unsigned long long m = 0;
            int digits = 0, e = 0;
            for (; isdigit(*s); s++) m = m * 10 + (*s - '0'), digits++;
            if (*s == '.'){
                for (s++; isdigit(*s); s++) m = m * 10 + (*s - '0'), digits++, e--;
            }

            /// No exponent digits after the e equals strtod, which then ignores the e
            if (*s == 'e' || *s == 'E'){
                int sign = s[1] == '-' ? -1 : 1, ex = 0;
                s += 1 + (s[1] == '-' || s[1] == '+');
                for (; isdigit(*s) && ex < 1000; s++) ex = ex * 10 + (*s - '0');
                e += sign * ex;
            }

            if (!*s && digits && digits <= 19 && m <= max_mantissa && e >= -max_exp && e <= max_exp){
                F v = e < 0 ? m / p10[-e] : m * p10[e];
                x = *tmpbuf == '-' ? -v : v;
                return true;
            }
        }

        x = parse(tmpbuf, nullptr);
        return true;
    }

    /// Each float parses at its own width, since strtold then a cast to double rounds twice and can miss by one ulp
    bool read_one(float &x){
        return read_floating<float, strtof>(x, 10, 1 << 24, 10);
    }

    /// 22 characters keep 16-digit scientific tokens like -1.234567890123456e-05 on the fast path
    bool read_one(double &x){
        return read_floating<double, strtod>(x, 22, 1ULL << 53, 22);
    }

    /// Only an x87 64-bit mantissa takes the fast path: a double-double long double does not round a division once
    bool read_one(long double &x){
        return read_floating<long double, strtold>(x, 21, ~0ULL, LDBL_MANT_DIG == 64 ? 27 : -1);
    }

    bool read_one(string &s){
        int c = ' ';

        while (is_space(c)) c = read_char();
        if (c == EOF) return false;

        for (s.clear(); !is_space(c) && c != EOF; c = read_char()){
            s.push_back(c);
        }

        return true;
    }

    bool read_one(char &ch){
        int c;
        do c = read_char(); while (is_space(c));
        if (c == EOF) return false;

        ch = c;
        return true;
    }

    template <typename T>
    bool read_one(vector<T> &v){
        for (auto &&x: v){
            if (!read_one(x)) return false;
        }

        return true;
    }

    template <typename T>
    int read(T &x){
        return read_one(x);
    }

    template <typename T, typename ...Args>
    int read(T &x, Args &...args){
        if (!read_one(x)) return 0;
        return read(args...) + 1;
    }

    /// Returns false only at the end of input, a last line without a trailing newline is still returned
    bool read_line(string &s){
        s.clear();
        int c = read_char();
        if (c == EOF) return false;

        for (; c != '\n' && c != EOF; c = read_char()) s.push_back(c);
        if (!s.empty() && s.back() == '\r') s.pop_back();  /// CRLF line endings
        return true;
    }

    struct AutoFlush{ ~AutoFlush(){ flush(); } } auto_flush;

    inline void write_char(char c){
        if (outptr == BUF_SIZE) flush();
        outbuf[outptr++] = c;
    }

    /// Integers, like read_one: the plain overloads below win for every other type
    template <typename T>
    void write_one(T x){
        int l = 0;

        if (x < 0){
            /// Peel one digit while still negative so that -x cannot overflow for the minimum value
            write_char('-');
            tmpbuf[l++] = '0' - x % 10;
            x = -(x / 10);
        }

        while (x || !l){
            tmpbuf[l++] = (x % 10) + '0';
            x /= 10;
        }
        while (l) write_char(tmpbuf[--l]);
    }

    void write_one(char c){
        write_char(c);
    }

    void write_one(const char *s){
        for (int j = 0; s[j]; j++) write_char(s[j]);
    }

    /// Without it a char * picks the integer template, an exact match that beats the const char * overload
    void write_one(char *s){
        write_one((const char *)s);
    }

    void write_one(const string &s){
        for (auto &&c: s) write_char(c);
    }

    /// write(x) for a floating x does not compile on purpose: the digits after the point must be chosen
    struct Fixed{
        long double value;
        int digits;
    };

    void write_one(const Fixed &f){
        static const long long p10[] = {1, 10, 100, 1000, 10000, 100000, 1000000, 10000000, 100000000, 1000000000,
            10000000000, 100000000000, 1000000000000, 10000000000000, 100000000000000, 1000000000000000,
            10000000000000000, 100000000000000000, 1000000000000000000};

        if (f.digits >= 0 && f.digits <= 18){
            long double scaled = fabsl(f.value) * p10[f.digits];

            /// Rounding never moves the product across k + 0.5, exact below 2^52, so only an exact k + 0.5 needs printf
            if (scaled < 4503599627370496.0L && scaled - (long long)scaled != 0.5L){
                long long q = scaled + 0.5L;
                if (signbit(f.value)) write_char('-');
                write_one(q / p10[f.digits]);
                if (!f.digits) return;

                long long r = q % p10[f.digits];
                for (int j = f.digits - 1; j >= 0; j--) tmpbuf[j] = '0' + r % 10, r /= 10;
                write_char('.');
                for (int j = 0; j < f.digits; j++) write_char(tmpbuf[j]);
                return;
            }
        }

        int len = snprintf(tmpbuf, sizeof(tmpbuf), "%.*Lf", f.digits, f.value);

        if (len < (int)sizeof(tmpbuf)){
            for (int j = 0; j < len; j++) write_char(tmpbuf[j]);
            return;
        }

        string s(len + 1, '\0');
        snprintf(&s[0], len + 1, "%.*Lf", f.digits, f.value);
        s.resize(len);
        write_one(s);
    }

    template <typename T>
    void write_one(const vector<T> &v){
        for (int i = 0; i < (int)v.size(); i++){
            if (i) write_char(' ');
            write_one(v[i]);
        }
    }

    template <typename T>
    char separator_after(const T &){
        return ' ';
    }

    template <typename T>
    char separator_after(const vector<T> &){
        return '\n';
    }

    template <typename T>
    void write(const T &x){
        write_one(x);
        write_char('\n');
    }

    template <typename T, typename ...Args>
    void write(const T &x, const Args &...args){
        write_one(x);
        write_char(separator_after(x));
        write(args...);
    }

    Fixed fixed(long double value, int digits){
        return {value, digits};
    }
}

using namespace fio;

int main(){
    int n, m, k, i, u, v, edges, T = 0;

    while (read(n, m)){
        Cactus g(n);

        edges = 0;
        while (m--){
            read(k, u);
            for (i = 1; i < k; i++){
                read(v);
                g.add_edge(u - 1, v - 1);
                u = v, edges++;
            }
        }

        Bignum res(0);
        if (g.build() && edges == (n - 1 + (int)g.cycles.size())){
            res = 1;
            for (i = 0; i < (int)g.cycles.size(); i++) res *= (long long)(g.cycles[i].size() + 1);
        }

        if (T++) write("");
        write(res.to_string());
    }

    return 0;
}
