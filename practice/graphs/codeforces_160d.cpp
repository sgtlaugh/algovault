/***
 *
 * Minimum Spanning Tree (Kruskal, Boruvka, dense Prim)
 * Minimum spanning forest of an undirected weighted graph
 *
 * Complexity: Kruskal O(m log m), Boruvka O((n + m) log n), dense_prim O(n^2)
 *
 * Kruskal mst(n): an empty graph on vertices 0 to n - 1, Boruvka mst(n) has the same API
 * mst.add_edge(u, v, w): adds an edge of long long weight w, negative allowed
 * mst.solve(): {total weight, indices of the chosen edges in add_edge order, connected}
 * dense_prim(w): {total weight, parent, connected} for an n x n symmetric int or long long matrix w
 *
 * Notes:
 *   - connected is true when the forest is one tree spanning all n vertices, else it has one tree per component
 *   - Kruskal lists chosen edges by increasing weight, Boruvka in the order it picks them
 *   - The total weight of the forest must fit in long long
 *   - For implicit graphs like xor MST, swap Boruvka's edge scan for a query of a lightest edge leaving each component
 *   - dense_prim: w[u][v] == numeric_limits<T>::max() means no edge, the diagonal is ignored
 *   - dense_prim: parent[v] is v's neighbour in the forest, -1 at one unspecified root per tree
 *   - dense_prim is for complete graphs where Kruskal's sort is the bottleneck, n ~ 5000 with an int matrix (100 MB)
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct MSTEdge{
    int u, v;
    long long w;
};

struct MSTResult{
    long long weight;
    vector<int> chosen;
    bool connected;
};

struct DenseMSTResult{
    long long weight;
    vector<int> parent;
    bool connected;
};

struct MSTForest{
    vector<int> parent, rank;

    MSTForest(int n) : parent(n), rank(n, 0){
        iota(parent.begin(), parent.end(), 0);
    }

    int find(int x){
        while (x != parent[x]) x = parent[x] = parent[parent[x]];
        return x;
    }

    bool connect(int a, int b){
        a = find(a), b = find(b);
        if (a == b) return false;

        if (rank[a] < rank[b]) swap(a, b);
        parent[b] = a;
        if (rank[a] == rank[b]) rank[a]++;
        return true;
    }
};

struct Kruskal{
    int n;
    vector<MSTEdge> edges;

    Kruskal(int n) : n(n) {}

    void add_edge(int u, int v, long long w){
        edges.push_back({u, v, w});
    }

    MSTResult solve() const{
        vector<int> order(edges.size());
        iota(order.begin(), order.end(), 0);
        stable_sort(order.begin(), order.end(), [&](int a, int b){ return edges[a].w < edges[b].w; });

        MSTForest dsu(n);
        MSTResult res{0, {}, false};
        for (int i : order){
            if (!dsu.connect(edges[i].u, edges[i].v)) continue;
            res.weight += edges[i].w;
            res.chosen.push_back(i);
        }

        res.connected = (int)res.chosen.size() == max(0, n - 1);
        return res;
    }
};

struct Boruvka{
    int n;
    vector<MSTEdge> edges;

    Boruvka(int n) : n(n) {}

    void add_edge(int u, int v, long long w){
        edges.push_back({u, v, w});
    }

    MSTResult solve() const{
        MSTForest dsu(n);
        MSTResult res{0, {}, false};
        vector<int> best(n);

        for (bool merged = true; merged; ){
            merged = false;
            fill(best.begin(), best.end(), -1);
            for (int i = 0; i < (int)edges.size(); i++){
                int a = dsu.find(edges[i].u), b = dsu.find(edges[i].v);
                if (a == b) continue;
                if (best[a] == -1 || edges[i].w < edges[best[a]].w) best[a] = i;
                if (best[b] == -1 || edges[i].w < edges[best[b]].w) best[b] = i;
            }

            /// both endpoints can pick an edge and implicit queries break ties arbitrarily: connect() drops extra picks
            for (int c = 0; c < n; c++){
                int i = best[c];
                if (i == -1 || !dsu.connect(edges[i].u, edges[i].v)) continue;
                res.weight += edges[i].w;
                res.chosen.push_back(i);
                merged = true;
            }
        }

        res.connected = (int)res.chosen.size() == max(0, n - 1);
        return res;
    }
};

template<typename T>
DenseMSTResult dense_prim(const vector<vector<T>>& w){
    const T NONE = numeric_limits<T>::max();
    int n = w.size(), roots = 0;
    vector<T> best(n, NONE);
    vector<char> used(n, 0);
    DenseMSTResult res{0, vector<int>(n, -1), false};

    for (int it = 0; it < n; it++){
        int u = -1;
        for (int v = 0; v < n; v++){
            if (!used[v] && (u == -1 || best[v] < best[u])) u = v;
        }

        if (best[u] == NONE) roots++;
        else res.weight += best[u];
        used[u] = 1;

        for (int v = 0; v < n; v++){
            if (!used[v] && w[u][v] < best[v]) best[v] = w[u][v], res.parent[v] = u;
        }
    }

    res.connected = roots <= 1;
    return res;
}

/***
 *
 * Fast I/O
 * Buffered stdin and stdout through fread and fwrite, about 8x faster than scanf for integers and strings
 *
 * Complexity: O(1) amortized per character, one fread or fwrite call per 8192 bytes
 *
 * fio::flush(): writes the pending output now, which also happens at normal exit
 * fio::read(a, b, ...): reads whitespace separated values into a, b, ..., returns the count read before the input ended
 * fio::read_line(s): reads one line into s without its newline or a trailing \r, false only at the end of input
 * fio::write(a, b, ...): writes a, b, ... space separated and ends the line, a vector argument on its own line
 * fio::fixed(x, digits): a floating x printed with exactly digits digits after the point, rounded like printf("%.*f")
 *
 * Notes:
 *   - read takes any integer including __int128, float, double, long double, strings, chars and vectors of these
 *   - write takes integers, strings, chars, vectors of these and fio::fixed values
 *   - Once fio handles a stream, use nothing else on it: scanf, printf, cin or cout would reorder the input or output
 *   - An integer read skips everything up to the next digit or -, words included, where scanf fails and reads nothing
 *   - A char reads one non-space character
 *   - A vector reads exactly its current size, so read a length first: read(n); a.resize(n); read(a);
 *   - Writing a float without fixed() does not compile, so its precision is always chosen
 *   - Floats print at printf's speed, a floating token read keeps its first 127 characters
 *   - Output is lost on abnormal termination such as abort() or _exit()
 *
***/

#include <bits/stdtr1c++.h>

using namespace std;

/// Global buffers on purpose: a second reader would split stdin between two buffers, a second writer reorder stdout
namespace fio{
    const int BUF_SIZE = 8192;

    int buf_len = 0, inptr = 0, outptr = 0;
    char inbuf[BUF_SIZE], outbuf[BUF_SIZE], tmpbuf[128];

    /// Returns int so that EOF never collides with a 0xFF byte or with an unsigned char platform
    inline int read_char(){
        if (inptr >= buf_len){
            inptr = 0, buf_len = fread(inbuf, 1, BUF_SIZE, stdin);
            if (buf_len == 0) return EOF;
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

        /// Accumulate as negative so that the minimum value (e.g. INT_MIN) does not overflow
        for (x = 0; isdigit(c); c = read_char()){
            x = x * 10 - (c - '0');
        }
        if (!neg) x = -x;

        return true;
    }

    bool read_token(){
        int c = ' ', len = 0;
        while (isspace(c) && c != EOF) c = read_char();
        if (c == EOF) return false;

        for (; !isspace(c) && c != EOF; c = read_char()){
            if (len + 1 < (int)sizeof(tmpbuf)) tmpbuf[len++] = c;
        }
        tmpbuf[len] = 0;
        return true;
    }

    /// Each float parses at its own width, since strtold then a cast to double rounds twice and can miss by one ulp
    bool read_one(float &x){
        if (!read_token()) return false;
        x = strtof(tmpbuf, nullptr);
        return true;
    }

    bool read_one(double &x){
        if (!read_token()) return false;
        x = strtod(tmpbuf, nullptr);
        return true;
    }

    bool read_one(long double &x){
        if (!read_token()) return false;
        x = strtold(tmpbuf, nullptr);
        return true;
    }

    bool read_one(string &s){
        int c = ' ';
        while (isspace(c) && c != EOF) c = read_char();
        if (c == EOF) return false;

        for (s.clear(); !isspace(c) && c != EOF; c = read_char()){
            s.push_back(c);
        }

        return true;
    }

    bool read_one(char &ch){
        int c;
        do c = read_char(); while (isspace(c));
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

    void flush(){
        fwrite(outbuf, 1, outptr, stdout);
        outptr = 0;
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

    void write_one(const string &s){
        for (auto &&c: s) write_char(c);
    }

    /// write(x) for a floating x does not compile on purpose: the digits after the point must be chosen
    struct Fixed{
        long double value;
        int digits;
    };

    void write_one(const Fixed &f){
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

#define MAX 100010
#define LOG 17

int n, m, U[MAX], V[MAX], W[MAX], depth[MAX], up[LOG][MAX], best[LOG][MAX], par_edge[MAX], cover[MAX], jump[MAX];
bool in_tree[MAX];
vector<pair<int, int>> adj[MAX];

int find(int x){
    while (jump[x] != x) x = jump[x] = jump[jump[x]];
    return x;
}

int lca(int a, int b){
    int i;

    if (depth[a] < depth[b]) swap(a, b);
    for (i = LOG - 1; i >= 0; i--){
        if ((depth[a] - (1 << i)) >= depth[b]) a = up[i][a];
    }
    if (a == b) return a;

    for (i = LOG - 1; i >= 0; i--){
        if (up[i][a] != up[i][b]) a = up[i][a], b = up[i][b];
    }

    return up[0][a];
}

int path_max(int a, int b){
    int i, res = 0;

    if (depth[a] < depth[b]) swap(a, b);
    for (i = LOG - 1; i >= 0; i--){
        if ((depth[a] - (1 << i)) >= depth[b]) res = max(res, best[i][a]), a = up[i][a];
    }
    if (a == b) return res;

    for (i = LOG - 1; i >= 0; i--){
        if (up[i][a] != up[i][b]){
            res = max(res, max(best[i][a], best[i][b]));
            a = up[i][a], b = up[i][b];
        }
    }

    return max(res, max(best[0][a], best[0][b]));
}

void paint(int a, int top, int w){
    for (a = find(a); depth[a] > depth[top]; a = find(a)){
        cover[par_edge[a]] = w;
        jump[a] = up[0][a];
    }
}

int main(){
    int i, j;

    read(n, m);
    Kruskal mst(n);
    for (i = 0; i < m; i++){
        read(U[i], V[i], W[i]);
        U[i]--, V[i]--;
        mst.add_edge(U[i], V[i], W[i]);
    }
    for (int e: mst.solve().chosen){
        in_tree[e] = true;
        adj[U[e]].push_back({V[e], e}), adj[V[e]].push_back({U[e], e});
    }

    vector<int> order = {0};
    vector<bool> seen(n, false);
    seen[0] = true;
    for (i = 0; i < (int)order.size(); i++){
        int u = order[i];
        for (auto e: adj[u]){
            int v = e.first;
            if (seen[v]) continue;
            seen[v] = true, depth[v] = depth[u] + 1;
            up[0][v] = u, best[0][v] = W[e.second], par_edge[v] = e.second;
            order.push_back(v);
        }
    }
    for (j = 1; j < LOG; j++){
        for (i = 0; i < n; i++){
            up[j][i] = up[j - 1][up[j - 1][i]];
            best[j][i] = max(best[j - 1][i], best[j - 1][up[j - 1][i]]);
        }
    }

    vector<pair<int, int>> others;
    for (i = 0; i < m; i++){
        cover[i] = INT_MAX;
        if (!in_tree[i]) others.push_back({W[i], i});
    }
    sort(others.begin(), others.end());
    for (i = 0; i < n; i++) jump[i] = i;
    for (auto it: others){
        int e = it.second, l = lca(U[e], V[e]);
        paint(U[e], l, W[e]);
        paint(V[e], l, W[e]);
    }

    for (i = 0; i < m; i++){
        if (in_tree[i]) write(cover[i] == W[i] ? "at least one" : "any");
        else write(path_max(U[i], V[i]) == W[i] ? "at least one" : "none");
    }

    return 0;
}
