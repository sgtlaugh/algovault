// competitive-verifier: PROBLEM https://onlinejudge.u-aizu.ac.jp/problems/DSL_2_E
// competitive-verifier: TLE 1
#include <cassert>
#include <bits/stdc++.h>

#define main library_main
#include "../../code_library/data_structures/fenwick_tree.cpp"
#undef main

int main(){
    int n, q;
    if (scanf("%d %d", &n, &q) != 2) return 0;

    auto fen = FenwickRangeUpdate<long long>(n);
    while (q--){
        int t;
        if (scanf("%d", &t) != 1) return 0;

        if (t == 0){
            int s, e;
            long long x;
            if (scanf("%d %d %lld", &s, &e, &x) != 3) return 0;
            fen.update(s - 1, e - 1, x);
        }
        else{
            int i;
            if (scanf("%d", &i) != 1) return 0;
            printf("%lld\n", fen.query(i - 1));
        }
    }

    return 0;
}
