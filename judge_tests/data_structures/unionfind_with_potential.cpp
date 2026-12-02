// competitive-verifier: PROBLEM https://judge.yosupo.jp/problem/unionfind_with_potential
// competitive-verifier: TLE 5
#include <cassert>
#include <bits/stdc++.h>

#define main library_main
#include "../../code_library/data_structures/potential_dsu.cpp"
#undef main

int main(){
    int n, q;
    if (scanf("%d %d", &n, &q) != 2) return 0;

    auto dsu = PotentialDSU(n, 998244353);
    while (q--){
        int t, u, v;
        if (scanf("%d %d %d", &t, &u, &v) != 3) return 0;
        if (t == 0){
            long long x;
            if (scanf("%lld", &x) != 1) return 0;
            printf("%d\n", dsu.relate(v, u, x) ? 1 : 0);
        }
        else{
            printf("%lld\n", dsu.same(v, u) ? dsu.diff(v, u) : -1LL);
        }
    }

    return 0;
}
