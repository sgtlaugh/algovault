/***
 *
 * Min Cost Max Flow with SPFA
 * Successive shortest paths where each SPFA phase pushes flow along tied shortest paths with repeated DFS
 *
 * Complexity: O(F n m) for total flow F, fast in practice
 *
 * MCMFSpfa g(n): empty graph on nodes 0 to n - 1
 * g.add_edge(u, v, cap, cost): directed edge, returns its index, add both directions for undirected edges
 * g.solve(s, t, limit): pushes up to limit units (default: as much as possible), returns {flow, cost}
 * g.flow(id): flow on edge id after solve
 *
 * Notes:
 *   - Repeated solve calls continue from the residual graph, results count only the newly added flow and cost
 *   - Costs may be negative as long as there is no negative cycle
 *   - flow * |cost| summed over a path must fit in long long
 *   - The DFS recurses once per path edge: 1.5e5 edges overflow an 8 MB stack, use mcmf_dijkstra.cpp for long paths
 *   - Prefer it to mcmf_dijkstra.cpp, same API minus slope(), for small integer costs with many tied shortest paths
 *       - 300 x 300 assignment with costs 0 to 3: 20x faster than mcmf_dijkstra.cpp, 2x slower on random sparse graphs
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct MCMFSpfa{
    static constexpr long long INF = numeric_limits<long long>::max() / 4;

    struct Edge{
        int to;
        long long cap, cost;
    };

    int n;
    vector<Edge> edges;
    vector<vector<int>> adj;
    vector<long long> dis;
    vector<char> visited;

    MCMFSpfa(int n) : n(n), adj(n), dis(n), visited(n) {}

    int add_edge(int u, int v, long long cap, long long cost){
        adj[u].push_back(edges.size()), edges.push_back({v, cap, cost});
        adj[v].push_back(edges.size()), edges.push_back({u, 0, -cost});
        return edges.size() - 2;
    }

    pair<long long, long long> solve(int s, int t, long long limit = INF){
        assert(s != t);
        long long flow = 0, cost = 0;

        while (flow < limit && spfa(s, t)){
            while (flow < limit){
                fill(visited.begin(), visited.end(), 0);
                long long aug = dfs(s, t, limit - flow);
                if (!aug) break;
                flow += aug, cost += aug * dis[t];
            }
        }

        return {flow, cost};
    }

    long long flow(int id) const{
        return edges[id ^ 1].cap;
    }

    bool spfa(int s, int t){
        fill(dis.begin(), dis.end(), INF);
        fill(visited.begin(), visited.end(), 0);
        queue<int> q;
        dis[s] = 0, q.push(s), visited[s] = 1;

        while (!q.empty()){
            int u = q.front();
            q.pop(), visited[u] = 0;
            for (int id : adj[u]){
                const Edge& e = edges[id];
                if (e.cap > 0 && dis[u] + e.cost < dis[e.to]){
                    dis[e.to] = dis[u] + e.cost;
                    if (!visited[e.to]) q.push(e.to), visited[e.to] = 1;
                }
            }
        }

        return dis[t] < INF;
    }

    /// The sink is never marked so one DFS can push along several shortest paths
    long long dfs(int u, int t, long long lim){
        if (u == t) return lim;
        visited[u] = 1;
        long long aug = 0;

        for (int id : adj[u]){
            if (aug == lim) break;
            Edge& e = edges[id];
            if (!visited[e.to] && e.cap > 0 && dis[e.to] == dis[u] + e.cost){
                long long x = dfs(e.to, t, min(e.cap, lim - aug));
                e.cap -= x, edges[id ^ 1].cap += x, aug += x;
            }
        }

        return aug;
    }
};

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

#define MAX 210

const long long BIG = 1000000, INF = 1000000;

int n1, n2, m, r, b, U[MAX], V[MAX], red[MAX], blue[MAX];
string L, R;

int main(){
    int i, forced = 0;

    read(n1, n2, m, r, b, L, R);
    int src = n1 + n2, sink = src + 1;
    MCMFSpfa g(n1 + n2 + 2);
    vector<int> must;

    for (i = 0; i < n1 + n2; i++){
        char c = (i < n1) ? L[i] : R[i - n1];
        bool left = (i < n1);
        if (c == 'U'){
            g.add_edge(src, i, INF, 0);
            g.add_edge(i, sink, INF, 0);
            continue;
        }

        forced++;
        if ((c == 'R') == left){
            must.push_back(g.add_edge(src, i, 1, -BIG));
            g.add_edge(src, i, INF, 0);
        }
        else{
            must.push_back(g.add_edge(i, sink, 1, -BIG));
            g.add_edge(i, sink, INF, 0);
        }
    }
    for (i = 0; i < m; i++){
        read(U[i], V[i]);
        red[i] = g.add_edge(U[i] - 1, n1 + V[i] - 1, 1, r);
        blue[i] = g.add_edge(n1 + V[i] - 1, U[i] - 1, 1, b);
    }
    g.add_edge(src, sink, INF, 0);

    long long cost = 0;
    while (true){
        pair<long long, long long> step = g.solve(src, sink, 1);
        if (!step.first || step.second >= 0) break;
        cost += step.second;
    }

    for (int id: must){
        if (!g.flow(id)){
            write(-1);
            return 0;
        }
    }

    string res(m, 'U');
    for (i = 0; i < m; i++){
        if (g.flow(red[i])) res[i] = 'R';
        else if (g.flow(blue[i])) res[i] = 'B';
    }

    write(cost + BIG * forced);
    write(res);
    return 0;
}
