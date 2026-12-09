#include "../common.h"

#define main library_main
#include "../../code_library/combinatorics/binomial_coefficients.cpp"
#undef main

uint64_t random_modulus(){
    if (stress::rand_int(0, 1)) return stress::rand_int(1, 3000);

    /// Up to three coprime prime powers below 1e5, so the product reaches ~1e15 and a careless CRT overflows
    uint64_t res = 1;
    vector<int> used;
    for (int parts = stress::rand_int(1, 3); parts; parts--){
        int p;
        do {
            p = stress::rand_int(2, stress::rand_int(0, 1) ? 50 : 100000);
            for (int d = 2; d * d <= p; d++) if (p % d == 0) p = 0;
        } while (!p || count(used.begin(), used.end(), p));
        used.push_back(p);

        uint64_t pq = p;
        while (pq * p < 100000 && stress::rand_int(0, 1)) pq *= p;
        res *= pq;
    }

    return res;
}

bool is_prime(uint64_t p){
    if (p < 2) return false;
    for (uint64_t d = 2; d * d <= p; d++) if (p % d == 0) return false;
    return true;
}

/// A smooth part above 2^32 times one prime below 2^32, landing in [2^63, 2^64) yet factored by trial division quickly
uint64_t random_wide_modulus(){
    const int small_primes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47};
    while (true){
        uint64_t c = 1;
        while (c < (1ULL << 32)) c *= small_primes[stress::rand_int(0, 14)];

        bool fits = true;
        for (int p : small_primes){
            uint64_t pw = 1, rest = c;
            while (rest % p == 0){
                rest /= p;
                pw *= p;
            }
            fits &= pw < (1ULL << 32);
        }

        uint64_t lo = ((1ULL << 63) - 1) / c + 1, hi = UINT64_MAX / c;
        uint64_t q = stress::rand_int(lo, hi);
        while (q <= hi && !is_prime(q)) q++;
        if (fits && q <= hi) return c * q;
    }
}

/// Rows of Pascal's triangle mod m up to n
void check_pascal(uint64_t m, int n, int64_t max_n = INT64_MAX){
    Binomial b(m, max_n);
    vector<unsigned __int128> row;
    for (int i = 0; i <= n; i++){
        row.push_back(1 % m);
        for (int k = i - 1; k > 0; k--) row[k] = (row[k] + row[k - 1]) % m;
        /// Compared as unsigned __int128, so a residue above 2^63 returned negative fails
        for (int k = 0; k <= i + 1; k++) assert(b.binomial(i, k) == (k <= i ? row[k] : 0));
    }
}

/// Lucas: C(n, k) mod p is the product of C(n_i, k_i) over base p digits
uint64_t lucas(int64_t n, int64_t k, int p){
    vector<vector<uint64_t>> c(p, vector<uint64_t>(p, 0));
    for (int i = 0; i < p; i++){
        c[i][0] = 1;
        for (int j = 1; j <= i; j++) c[i][j] = (c[i - 1][j - 1] + c[i - 1][j]) % p;
    }

    uint64_t res = 1 % p;
    for (; n || k; n /= p, k /= p) res = res * c[n % p][k % p] % p;
    return res;
}

int main(){
    /// Prime powers of 2^32 and above would be truncated to 32 bits, 4294967311 is the smallest prime above 2^32
    for (uint64_t m : {4294967311ULL, 3 * 4294967311ULL, 1ULL << 32, 65537ULL * 65537 * 7}){
        stress::expect_assert("combinatorics/binomial_coefficients.cpp", [m]{ Binomial(m).binomial(10, 5); });
    }
    stress::expect_assert("combinatorics/binomial_coefficients.cpp", []{
        Binomial(97, 10).binomial(11, 3);  /// n above max_n would read past the capped table
    });

    check_pascal(18410739107493357137ULL, 300);  /// 65521 * 65519 * 65497 * 65479, above 2^63
    check_pascal(UINT64_MAX, 300);  /// 3 * 5 * 17 * 257 * 641 * 65537 * 6700417
    check_pascal(3486784401ULL * 4294967291ULL, 300, 300);  /// 3^20 times the largest prime below 2^32
    /// From Python's math.comb, a residue above 2^63
    assert(Binomial(3486784401ULL * 4294967291ULL, 3000).binomial(2391, 1090) == 11597695764380520948ULL);

    /// Uncapped, these prime powers would need tables of 1e9 to 4e9 entries
    check_pascal(1999999973, 300, 300);
    check_pascal(4294967291ULL, 300, 300);
    check_pascal(1162261467, 300, 300);  /// 3^19, multiples of 3 below n exercise the p-free factorials
    check_pascal(2 * 999999937ULL, 300, 400);

    for (long long it = 0; it < stress::scaled(150); it++){
        uint64_t m = random_modulus();
        check_pascal(m, stress::rand_int(0, 60));

        Binomial b(m);
        for (int q = 0; q < 50; q++){
            int64_t n = stress::rand_int(1, q % 2 ? 1000000 : 1000000000000000000LL), k = stress::rand_int(0, n);
            if (q % 5 == 0) k = stress::rand_int(0, min<int64_t>(n, 20));
            uint64_t a = b.binomial(n, k), l = b.binomial(n - 1, k - 1), r = b.binomial(n - 1, k);
            assert(a == (l >= m - r ? l - (m - r) : l + r));  /// Pascal's rule, exercising fact() across many blocks
            assert(a == (uint64_t)b.binomial(n, n - k));
            assert(a < m || m == 1);
            assert(b.binomial(n, n + 1 + stress::rand_int(0, 5)) == 0);
        }

        /// The cap lands below, inside and above the prime powers' table sizes, answers must not change
        int64_t cap = stress::rand_int(0, stress::rand_int(0, 1) ? 200 : 300000);
        Binomial capped(m, cap);
        for (int q = 0; q < 50; q++){
            int64_t n = stress::rand_int(0, cap), k = stress::rand_int(-2, n + 2);
            assert(capped.binomial(n, k) == b.binomial(n, k));
        }
    }

    for (long long it = 0; it < stress::scaled(30); it++){
        uint64_t m = random_wide_modulus();
        int n = stress::rand_int(0, 150);
        check_pascal(m, n, stress::rand_int(n, 1000));
    }

    const int primes[] = {2, 3, 5, 7, 11, 13, 31, 97};
    for (long long it = 0; it < stress::scaled(400); it++){
        int p = primes[stress::rand_int(0, 7)];
        int64_t n = stress::rand_int(0, 1000000000000000000LL), k = stress::rand_int(0, n);
        assert((uint64_t)Binomial(p).binomial(n, k) == lucas(n, k, p));
    }

    return 0;
}
