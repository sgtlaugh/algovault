/***
 *
 * Faulhaber's Formula
 * Sum of k-th powers 1^k + 2^k + ... + n^k modulo a prime, or modulo any number for every exponent up to k at once
 *
 * Complexity:
 *   - Faulhaber: O(max_k^2) time and memory to build, O(k) per query
 *   - power_sums: O(k^2 log n) time, O(k^2) memory, about 36 MB at k = 3000
 *
 * Faulhaber<MOD> f(max_k): MOD a prime > max_k + 1, 10^9 + 7 by default
 * f.sum(n, k): 1^k + 2^k + ... + n^k mod MOD for 0 <= k <= max_k and any 0 <= n <= LLONG_MAX
 * power_sums(n, k, m): res[y] = 1^y + 2^y + ... + n^y mod m for 0 <= y <= k, 0 <= n <= LLONG_MAX, 1 <= m < 2^62
 *
 * Notes:
 *   - power_sums takes composite moduli like 10^9 or 2^32, where Faulhaber does not compile
 *   - power_sums requires __int128
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template <int MOD = 1000000007>
struct Faulhaber{
    int max_k;
    vector<vector<int>> stirling;
    vector<long long> inv;

    Faulhaber(int max_k) : max_k(max_k), stirling(max_k + 1), inv(max_k + 2){
        static_assert(MOD > 1 && is_prime(MOD), "MOD must be a prime");
        assert(max_k >= 0 && max_k + 1 < MOD);
        inv[1] = 1;
        for (int i = 2; i <= max_k + 1; i++) inv[i] = (MOD - MOD / i) * inv[MOD % i] % MOD;

        stirling[0] = {1};
        for (int i = 1; i <= max_k; i++){
            stirling[i].assign(i + 1, 0);
            for (int j = 1; j <= i; j++){
                long long keep = j < i ? (long long)stirling[i - 1][j] * j : 0;
                stirling[i][j] = (keep + stirling[i - 1][j - 1]) % MOD;
            }
        }
    }

    long long sum(long long n, int k) const{
        assert(n >= 0 && 0 <= k && k <= max_k);
        n %= MOD;
        /// S(0, 0) = 1 would count 0^0, so k = 0 is answered directly
        if (k == 0) return n;

        long long res = 0, falling = 1;
        for (int j = 0; j <= k; j++){
            falling = falling * ((n + 1 - j + MOD) % MOD) % MOD;
            res = (res + stirling[k][j] * falling % MOD * inv[j + 1]) % MOD;
        }

        return res;
    }

    static constexpr bool is_prime(int n){
        for (int d = 2; (long long)d * d <= n; d++){
            if (n % d == 0) return false;
        }

        return true;
    }
};

/// Only + and *, never a division, so m may be composite
vector<long long> power_sums(long long n, int k, long long m){
    assert(n >= 0 && k >= 0 && 1 <= m && m < (1LL << 62));
    auto mul = [m](long long a, long long b){ return (long long)((__int128)a * b % m); };

    vector<vector<long long>> binom(k + 1);
    for (int y = 0; y <= k; y++){
        binom[y].assign(y + 1, 1);
        for (int d = 1; d < y; d++) binom[y][d] = (binom[y - 1][d - 1] + binom[y - 1][d]) % m;
    }

    /// f[y] = 1^y + ... + x^y for x the bits of n read so far, doubled by f(2x) = f(x) + sum C(y, d) x^d f_{y - d}(x)
    long long x = 0;
    vector<long long> f(k + 1, 0), g(k + 1), pw(k + 1);
    for (int bit = 62; bit >= 0; bit--){
        if (x > 0){
            pw[0] = 1;
            for (int d = 1; d <= k; d++) pw[d] = mul(pw[d - 1], x);
            for (int y = 0; y <= k; y++){
                /// Terms are below m^2 < 2^124, so a residue plus 8 of them fits; 2x faster at k = 1000 than % per term
                unsigned __int128 s = f[y];
                for (int d = 0; d <= y; d++){
                    s += (unsigned __int128)mul(binom[y][d], pw[d]) * f[y - d];
                    if ((d & 7) == 7) s %= m;
                }
                g[y] = s % m;
            }
            swap(f, g);
            x *= 2;
        }

        if (n >> bit & 1){
            x++;
            long long cur = 1;
            for (int y = 0; y <= k; y++) f[y] = (f[y] + cur) % m, cur = mul(cur, x);
        }
    }

    return f;
}

int main(){
    /// Sums of powers modulo the default prime 10^9 + 7
    Faulhaber f(1000);
    assert(f.sum(9, 0) == 9);
    assert(f.sum(100, 1) == 5050);
    assert(f.sum(5, 2) == 55);     /// 1 + 4 + 9 + 16 + 25
    assert(f.sum(10, 3) == 3025);  /// 55^2, the cubes sum to the square of the first powers
    assert(f.sum(1000000007, 3) == 0);  /// (MOD (MOD + 1) / 2)^2 is a multiple of MOD

    Faulhaber<7> g(5);
    assert(g.sum(5, 2) == 6);      /// 55 mod 7
    assert(g.sum(10, 3) == 1);     /// 3025 mod 7
    assert(g.sum(8, 5) == 1);      /// 1^5 + ... + 6^5 = 0 mod 7, 7^5 = 0, 8^5 = 1

    /// Every exponent at once under composite moduli, which Faulhaber rejects
    vector<long long> s = power_sums(10, 3, 12);
    assert(s[0] == 10);
    assert(s[1] == 7);             /// 55 mod 12
    assert(s[2] == 1);             /// 385 mod 12
    assert(s[3] == 1);             /// 3025 mod 12
    assert(power_sums(1LL << 32, 1, 1LL << 32)[1] == (1LL << 31));  /// n (n + 1) / 2 = 2^31 (2^32 + 1)
    return 0;
}
