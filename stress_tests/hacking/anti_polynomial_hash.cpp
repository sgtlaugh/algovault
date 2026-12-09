#include "../common.h"

#define main library_main
#include "../../code_library/hacking/anti_polynomial_hash.cpp"
#undef main

/// The pair differs by a +-1 combination of base powers, so it collides whatever values the two letters hash to
long long poly_hash(const string& s, long long base, long long mod, long long zero, long long one){
    unsigned __int128 h = 0;
    for (char c : s) h = (h * base + (c == '0' ? zero : one)) % mod;
    return h;
}

void check(long long base, long long mod, int n){
    auto ah = make_unique<AntiHash>(base, mod, n);
    assert(ah->len >= 2 * AntiHash::chunk);
    /// The depth the speeds in the header were measured at
    if (n == 2000) assert(ah->lim == 6);
    if (n == 1000) assert(ah->lim == 5);

    string s1, s2;
    tie(s1, s2) = ah->solve();

    assert((int)s1.size() == n && (int)s2.size() == n && s1 != s2);
    assert(s1.find_first_not_of("01") == string::npos && s2.find_first_not_of("01") == string::npos);
    assert(poly_hash(s1, base, mod, 1, 2) == poly_hash(s2, base, mod, 1, 2));
    for (int q = 0; q < 5; q++){
        long long zero = stress::rand_int(0, mod - 1), one = stress::rand_int(0, mod - 1);
        assert(poly_hash(s1, base, mod, zero, one) == poly_hash(s2, base, mod, zero, one));
    }
}

long long pow_mod(long long x, long long e, long long mod){
    long long res = 1;
    for (; e; e >>= 1, x = (unsigned __int128)x * x % mod) if (e & 1) res = (unsigned __int128)res * x % mod;
    return res;
}

/// With n < 120 the subset sums add raw base powers, which pass 2^63 there; solve would never finish, so no solve
void check_big_sums(long long base, long long mod){
    auto ah = make_unique<AntiHash>(base, mod, 30);
    /// Both halves get some of the largest powers, which the sorted dp keeps at the end
    for (int i = 0; i < 2 * AntiHash::chunk; i++) ah->sample[i] = i < AntiHash::chunk ? 2 * i + 1 : 2 * (i - AntiHash::chunk);
    ah->insert_hash(0, 0, 0);
    for (int q = 0; q < 50; q++){
        int mask = stress::rand_int(0, (1 << AntiHash::chunk) - 1);
        unsigned __int128 sum = 0;
        for (int i = 0; i < AntiHash::chunk; i++) if (mask >> i & 1) sum += ah->dp[0][ah->sample[i]].first;
        assert(ah->ar[mask].first == (long long)(sum % mod));
    }
    sort(ah->ar, ah->ar + (1 << AntiHash::chunk));
    ah->find_hash(0, 0, 0);
    assert(ah->add_mod(mod - 1, 1) == 0);

    /// Base 2 makes a 63-character prefix hash to 17 (2^63 - 1) + d x for the x its '1's spell in binary
    auto two = make_unique<AntiHash>(2, mod, 30);
    long long d = 1000000009 - 17, inv2 = (mod + 1) / 2, prefix_hash = (unsigned __int128)(mod - stress::rand_int(1, 1000000000)) * inv2 % mod;
    long long start = (unsigned __int128)17 * (pow_mod(2, 63, mod) - 1) % mod;
    long long x = (unsigned __int128)(prefix_hash - start + (prefix_hash < start ? mod : 0)) * pow_mod(d, mod - 2, mod) % mod;
    string s;
    for (int i = 62; i >= 0; i--) s += "01"[x >> i & 1];
    s += '1';
    assert(two->get_hash(s) == poly_hash(s, 2, mod, 17, 1000000009));
}

int main(){
    srand(stress::seed());
    /// 6000000007: far enough past 2^32 that most residue products overflow 64 bits
    const long long mods[] = {(1LL << 61) - 1, 1000000007, 998244353, 4294967311LL, 6000000007LL, 1000000000000000003LL};

    for (long long it = 0; it < stress::scaled(40); it++){
        long long mod = it % 3 ? mods[stress::rand_int(0, 5)] : stress::rand_int(1000000000LL, 1LL << 61);
        check(stress::rand_int(2, mod - 1), mod, 2000);
    }

    /// The largest prime mod below 2^63, where a sum of two residues overflows long long
    const long long big = 9223372036854775783LL;
    for (long long it = 0; it < stress::scaled(3); it++) check(stress::rand_int(2, 24), big, 2000);
    for (long long it = 0; it < stress::scaled(3); it++) check_big_sums(stress::rand_int(2, 24), big);

    /// The lengths and moduli of Codeforces Gym 100110F, where b = 2 keeps the low powers unreduced
    const long long gym_mods[] = {99999999999973LL, 100000000000000LL, 99999999999999LL, 1LL << 46};
    for (long long it = 0; it < stress::scaled(60); it++){
        long long mod = it % 2 ? gym_mods[stress::rand_int(0, 3)] : stress::rand_int(4, 100000000000000LL);
        long long base = it % 3 ? stress::rand_int(2, 3) : stress::rand_int(2, mod - 2);
        check(base, mod, it % 4 ? stress::rand_int(1000, 1050) : 1000);
    }

    for (long long it = 0; it < stress::scaled(100); it++){
        int n = stress::rand_int(30, 200);
        long long mod = stress::rand_int(4, n < 60 ? 1000 : 1000000);
        check(stress::rand_int(2, mod - 2), mod, n);
    }

    return 0;
}
