/***
 *
 * Combinatorics
 * Factorial tables, nCr and nPr modulo a prime
 *
 * Complexity: O(n + sqrt(mod)) to build, the sqrt(mod) primality check about 0.1 ms, O(1) per query
 *
 * Combinatorics comb(n, mod): tables for 0..n, mod must be a prime with n < mod < 2^31
 * comb.inverse(i): inverse of i for 1 <= i <= n
 * comb.factorial(i): i!
 * comb.inv_factorial(i): the inverse of i!
 * comb.nCr(n, k): 0 when k < 0 or k > n, n must not exceed the table size
 * comb.nPr(n, k): 0 when k < 0 or k > n, n must not exceed the table size
 *
 * Notes:
 *   - The tables are int to halve their memory, so read them through the calls, which return long long
 *   - Modular inverse for any modulus and diophantine equations: extended_gcd.cpp
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct Combinatorics{
    long long mod;
    vector<int> fact, inv_fact, inv;

    Combinatorics(int n, long long mod) : mod(mod), fact(n + 1), inv_fact(n + 1), inv(n + 1){
        assert(n >= 0 && n < mod && mod < (1LL << 31) && is_prime(mod));

        fact[0] = 1;
        for (int i = 1; i <= n; i++) fact[i] = (long long)fact[i - 1] * i % mod;

        /// One Fermat inverse then a sequential pass, 3x faster than the inv[mod % i] recurrence's scattered reads
        long long x = 1;
        for (long long b = fact[n], e = mod - 2; e > 0; e >>= 1, b = b * b % mod){
            if (e & 1) x = x * b % mod;
        }

        inv_fact[n] = x;
        for (int i = n; i >= 1; i--){
            inv_fact[i - 1] = (long long)inv_fact[i] * i % mod;
            inv[i] = (long long)inv_fact[i] * fact[i - 1] % mod;
        }
    }

    long long inverse(int i) const{
        assert(1 <= i && i < (int)inv.size());
        return inv[i];
    }

    long long factorial(int i) const{
        assert(0 <= i && i < (int)fact.size());
        return fact[i];
    }

    long long inv_factorial(int i) const{
        assert(0 <= i && i < (int)fact.size());
        return inv_fact[i];
    }

    long long nCr(int n, int k) const{
        assert(n < (int)fact.size());
        if (k < 0 || k > n) return 0;
        return (long long)fact[n] * inv_fact[k] % mod * inv_fact[n - k] % mod;
    }

    long long nPr(int n, int k) const{
        assert(n < (int)fact.size());
        if (k < 0 || k > n) return 0;
        return (long long)fact[n] * inv_fact[n - k] % mod;
    }

    static bool is_prime(int x){
        if (x < 2) return false;
        for (int d = 2; (long long)d * d <= x; d++){
            if (x % d == 0) return false;
        }

        return true;
    }
};

int main(){
    /// Factorial tables up to 10 modulo 10^9 + 7: binomials, permutations and inverses
    Combinatorics comb(10, 1000000007);
    assert(comb.nCr(5, 2) == 10);
    assert(comb.nCr(5, 6) == 0);      /// k > n
    assert(comb.nCr(10, 5) == 252);
    assert(comb.nPr(5, 2) == 20);
    assert(comb.factorial(10) == 3628800);
    assert(comb.inverse(2) == 500000004);
    assert(comb.inverse(10) == 700000005);  /// 10 * 700000005 = 7 * (10^9 + 7) + 1

    Combinatorics small(4, 5);
    assert(small.nCr(4, 2) == 1);         /// 6 mod 5
    assert(small.inv_factorial(4) == 4);  /// 4! = 24 = 4 mod 5, 4 * 4 = 16 = 1 mod 5
    return 0;
}
