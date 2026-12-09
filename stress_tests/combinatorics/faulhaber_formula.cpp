#include "../common.h"

#define main library_main
#include "../../code_library/combinatorics/faulhaber_formula.cpp"
#undef main

const long long MOD = 1000000007;

/// A small prime at the largest max_k it allows, against direct summation with n crossing several multiples of P
template <int P>
void check_small_prime(){
    Faulhaber<P> f(P - 2);
    for (int k = 0; k <= P - 2; k++){
        long long sum = 0;
        for (int n = 0; n <= 5 * P; n++){
            long long term = n > 0;
            for (int i = 0; i < k; i++) term = term * n % P;
            sum = (sum + term) % P;
            assert(f.sum(n, k) == sum);
        }
    }
}

long long power(long long x, long long n){
    long long res = 1;
    for (x %= MOD; n; n >>= 1, x = x * x % MOD) if (n & 1) res = res * x % MOD;
    return res;
}

/// Sum of i^k for i = 1..n by Lagrange interpolation of the degree k + 1 polynomial through x = 0..k + 1
long long lagrange_sum(long long n, int k){
    int m = k + 2;
    vector<long long> ys(m, 0);
    for (int x = 1; x < m; x++) ys[x] = (ys[x - 1] + power(x, k)) % MOD;
    if (n < m) return ys[n];

    long long r = n % MOD;
    vector<long long> pre(m + 1, 1), suf(m + 1, 1), fact(m + 1, 1);
    for (int i = 0; i < m; i++) pre[i + 1] = pre[i] * ((r - i + MOD) % MOD) % MOD;
    for (int i = m - 1; i >= 0; i--) suf[i] = suf[i + 1] * ((r - i + MOD) % MOD) % MOD;
    for (int i = 1; i <= m; i++) fact[i] = fact[i - 1] * i % MOD;

    long long res = 0;
    for (int i = 0; i < m; i++){
        long long term = ys[i] * pre[i] % MOD * suf[i + 1] % MOD * power(fact[i] * fact[m - 1 - i] % MOD, MOD - 2) % MOD;
        res = (res + ((m - 1 - i) % 2 ? MOD - term : term)) % MOD;
    }

    return res;
}

long long mul_mod(long long a, long long b, long long m){
    return (long long)((__int128)a * b % m);
}

long long power_mod(long long x, int k, long long m){
    long long res = 1 % m;
    for (int i = 0; i < k; i++) res = mul_mod(res, x % m, m);
    return res;
}

/// power_sums against direct summation, every exponent, moduli from 1 to just below 2^62 including composites
void check_power_sums_small(){
    const long long mods[] = {1, 2, 12, 360, 1000000000, 1LL << 32, 998244353, (1LL << 62) - 1};
    for (long long m : mods){
        for (int n = 0; n <= 70; n++){
            int k = stress::rand_int(0, 9);
            vector<long long> res = power_sums(n, k, m);
            assert((int)res.size() == k + 1);
            for (int y = 0; y <= k; y++){
                long long sum = y == 0 ? n % m : 0;
                for (int i = 1; i <= n && y > 0; i++) sum = (sum + power_mod(i, y, m)) % m;
                assert(res[y] == sum);
            }
        }
    }
}

/// Huge n under any modulus: consecutive results must differ by n^y, which catches a wrong doubling step or bit order
void check_power_sums_step(){
    for (long long it = 0; it < stress::scaled(150); it++){
        long long m = it % 3 ? stress::rand_int(1, (1LL << 62) - 1) : stress::rand_int(1, 1000);
        long long n = it == 0 ? LLONG_MAX : stress::rand_int(1, LLONG_MAX);
        int k = stress::rand_int(0, 25);
        /// Moduli just below 2^62 with large k bring the 8-term __int128 accumulator closest to 2^128
        if (it % 5 == 0){
            m = (1LL << 62) - stress::rand_int(1, 1000);
            k = stress::rand_int(60, 140);
        }
        vector<long long> hi = power_sums(n, k, m), lo = power_sums(n - 1, k, m);
        for (int y = 0; y <= k; y++) assert((hi[y] - lo[y] + m) % m == power_mod(n, y, m));
    }
}

/// Under the prime 10^9 + 7 both methods apply, so power_sums must agree with Faulhaber on every exponent
void check_power_sums_against_faulhaber(const Faulhaber<>& f){
    for (long long it = 0; it < stress::scaled(8); it++){
        long long n = it == 0 ? LLONG_MAX : stress::rand_int(0, LLONG_MAX);
        int k = stress::rand_int(0, 150);
        vector<long long> res = power_sums(n, k, MOD);
        for (int y = 0; y <= k; y++) assert(res[y] == f.sum(n, y));
    }
}

/// Compares against direct summation for small n, Lagrange interpolation for huge n, and the n^k step identity
int main(){
    const int MAXK = 1009;
    Faulhaber f(MAXK);

    check_small_prime<2>();
    check_small_prime<3>();
    check_small_prime<13>();
    check_small_prime<101>();

    for (int max_k = 0; max_k <= 12; max_k++){
        Faulhaber g(max_k);
        for (int k = 0; k <= max_k; k++){
            long long sum = 0;
            for (int n = 0; n <= 60; n++){
                if (n) sum = (sum + power(n, k)) % MOD;
                assert(g.sum(n, k) == sum);
            }
        }
    }

    for (long long it = 0; it < stress::scaled(2000); it++){
        int k = it % 10 ? stress::rand_int(0, 30) : stress::rand_int(0, MAXK);
        int n = stress::rand_int(0, 300);
        long long sum = 0;
        for (int i = 1; i <= n; i++) sum = (sum + power(i, k)) % MOD;
        assert(f.sum(n, k) == sum);
    }

    for (long long it = 0; it < stress::scaled(300); it++){
        int k = it % 10 ? stress::rand_int(0, 40) : stress::rand_int(0, MAXK);
        if (it == 0) k = MAXK;
        long long n = it % 2 ? stress::rand_int(0, LLONG_MAX) : MOD * stress::rand_int(0, LLONG_MAX / MOD) + stress::rand_int(-3, 3);
        n = max(n, 0LL);
        if (it == 1) n = LLONG_MAX;
        assert(f.sum(n, k) == lagrange_sum(n, k));
    }

    /// Too large to sum: consecutive prefix sums must differ by n^k, including n around multiples of MOD
    for (long long it = 0; it < stress::scaled(20000); it++){
        int k = stress::rand_int(0, it % 10 ? 30 : MAXK);
        long long n = it % 3 ? stress::rand_int(1, LLONG_MAX) : MOD * stress::rand_int(1, LLONG_MAX / MOD - 1) + stress::rand_int(-2, 2);
        assert((f.sum(n, k) - f.sum(n - 1, k) + MOD) % MOD == power(n, k));
    }

    check_power_sums_small();
    check_power_sums_step();
    check_power_sums_against_faulhaber(f);

    return 0;
}
