// competitive-verifier: PROBLEM https://judge.yosupo.jp/problem/aho_corasick
// competitive-verifier: TLE 5
#include <cassert>
#include <bits/stdc++.h>

#define main library_main
#include "../../code_library/strings/aho_corasick.cpp"
#undef main

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    int q;
    cin >> q;
    AhoCorasick ac;
    vector<int> terminal(q);
    string s;
    for (int i = 0; i < q; i++){
        cin >> s;
        terminal[i] = ac.insert(s);
    }

    /// build() overwrites go with full transitions, so the trie parents must be read before it
    int n = ac.nodes();
    vector<int> parent(n, -1);
    for (int u = 0; u < n; u++){
        for (int v : ac.go[u]){
            if (v) parent[v] = u;
        }
    }
    ac.build();

    cout << n << '\n';
    for (int v = 1; v < n; v++) cout << parent[v] << ' ' << ac.link(v) << '\n';
    for (int i = 0; i < q; i++) cout << terminal[i] << (i + 1 < q ? ' ' : '\n');
    return 0;
}
