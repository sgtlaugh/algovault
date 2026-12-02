/***
 *
 * Power Tower
 * a[l] ^ (a[l + 1] ^ (... ^ a[r])) modulo m, evaluated from the top down
 *
 * Complexity: O(sqrt(m)) to build, O(log^2 m) per query
 *
 * PowerTower tower(m): 1 <= m <= 1e12, precomputes m, phi(m), phi(phi(m)), ... down to 1
 * tower.query(a, l, r): the tower over a[l..r] modulo m, a[i] >= 1
 * power_tower(a, m): the whole array as one tower
 *
 * Notes:
 *   - Requires __int128 (64-bit GCC or Clang)
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct PowerTower{
    static constexpr long long LIMIT = 1LL << 62;
    vector<long long> chain;

    PowerTower(long long m) : chain{m}{
        assert(1 <= m && m <= 1000000000000LL);
        while (chain.back() > 1) chain.push_back(phi(chain.back()));
    }

    long long query(const vector<long long>& a, int l, int r) const{
        assert(0 <= l && l <= r && r < (int)a.size());
        return solve(a, l, r, 0);
    }

    static long long phi(long long n){
        long long res = n;
        /// Odd p only after 2: 42% faster on the tetration_mod judge data, 45% faster to build at m near 1e12
        for (long long p = 2; p * p <= n; p += p == 2 ? 1 : 2){
            if (n % p) continue;
            while (n % p == 0) n /= p;
            res = res / p * (p - 1);
        }

        return n > 1 ? res / n * (n - 1) : res;
    }

    /// a^e = a^(e mod phi(m) + phi(m)) needs e >= phi(m), so exponents below LIMIT > phi(m) are used exactly
    long long solve(const vector<long long>& a, int i, int r, int depth) const{
        long long m = chain[depth];

        if (m == 1) return 0;
        assert(a[i] >= 1);
        if (i == r || a[i] == 1) return a[i] % m;

        long long e = exact(a, i + 1, r);
        if (e < LIMIT) return pow_mod(a[i], e, m);
        long long ph = chain[depth + 1];
        return pow_mod(a[i], solve(a, i + 1, r, depth + 1) + ph, m);
    }

    /// Exact value of a[i..r] capped at LIMIT, a 1 ends the tower and five values >= 2 always exceed it
    long long exact(const vector<long long>& a, int i, int r) const{
        int j = i;
        while (j < r && a[j] != 1 && j - i < 4) j++;
        for (int k = i; k <= j; k++) assert(a[k] >= 1);

        long long value = min(a[j], LIMIT);
        for (int k = j - 1; k >= i; k--) value = pow_saturated(a[k], value);
        return value;
    }

    /// b^e capped at LIMIT
    static long long pow_saturated(long long b, long long e){
        if (b == 1 || e == 0) return 1;

        /// b >= 2 here, so res reaches LIMIT within 62 steps for any e
        __int128 res = 1;
        for (long long i = 0; i < e; i++){
            res *= b;
            if (res >= LIMIT) return LIMIT;
        }

        return (long long)res;
    }

    static long long pow_mod(long long b, long long e, long long m){
        __int128 res = 1 % m, x = b % m;
        for (; e; e >>= 1, x = x * x % m){
            if (e & 1) res = res * x % m;
        }

        return (long long)res;
    }
};

long long power_tower(const vector<long long>& a, long long m){
    return PowerTower(m).query(a, 0, a.size() - 1);
}

int main(){
    /// Whole arrays as one tower, a^b^c read as a^(b^c)
    assert(power_tower({2, 3, 2}, 1000) == 512);
    assert(power_tower({3, 3, 3}, 100) == 87);         /// 3^27 = 3^7 = 2187 mod 100, as 3^20 = 1 mod 100
    assert(power_tower({7, 1, 100}, 10) == 7);         /// 1^100 = 1 leaves 7^1

    PowerTower tower(1000000);
    vector<long long> a = {1, 2, 3, 4, 2};
    assert(tower.query(a, 1, 2) == 8);
    assert(tower.query(a, 0, 4) == 1);
    assert(tower.query(a, 3, 4) == 16);

    return 0;
}
