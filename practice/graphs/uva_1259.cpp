/***
 *
 * Minimum Cost Circulation
 * Cheapest flow with zero net flow at every node, negative costs and negative cycles allowed
 *
 * Complexity: O(n^3 log(n C)) for C = max |cost|
 *
 * MinCostCirculation g(n): empty graph on nodes 0 to n - 1
 * g.add_edge(u, v, cap, cost): adds u -> v with cap >= 0 and a cost of either sign, returns its id
 * g.solve(): the minimum cost, 0 when no negative cycle exists
 * g.flow(id): flow on edge id in that optimal circulation
 *
 * Notes:
 *   - Self loops and parallel edges are allowed
 *   - n <= 1e4 and |cost| <= 1e9
 *   - The total cost sum(flow * cost) and the capacity sum into any node must fit in long long
 *   - Min cost max flow from s to t with negative cycles: add_edge(t, s, sum of caps out of s, -M), M = 1 + sum |cost|
 *       - Max flow is the flow on that edge, min cost is solve() + M * max flow, M must respect the cost limit above
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct MinCostCirculation{
    struct Arc{
        int to, rev;
        long long cap, cost;
    };

    static constexpr long long ALPHA = 4;

    int n;
    vector<vector<Arc>> adj;
    vector<pair<int, int>> pos;
    vector<long long> excess, potential;
    vector<int> cur;

    MinCostCirculation(int n) : n(n), adj(n), excess(n), potential(n), cur(n) {}

    int add_edge(int u, int v, long long cap, long long cost){
        assert(0 <= u && u < n && 0 <= v && v < n && cap >= 0);
        pos.push_back({u, (int)adj[u].size()});

        /// Scaled by n + 1: a cycle has at most n arcs, so 1-optimality in scaled units leaves no negative cycle
        cost *= n + 1;
        adj[u].push_back({v, (int)adj[v].size() + (u == v), cap, cost});
        adj[v].push_back({u, (int)adj[u].size() - 1, 0, -cost});

        return pos.size() - 1;
    }

    long long solve(){
        long long eps = 0;

        for (auto& arcs : adj){
            for (auto& a : arcs) eps = max(eps, abs(a.cost));
        }

        fill(potential.begin(), potential.end(), 0);
        while (eps > 1){
            eps = max(1LL, eps / ALPHA);
            refine(eps);
        }

        long long total = 0;
        for (int id = 0; id < (int)pos.size(); id++){
            int u = pos[id].first, i = pos[id].second;
            total += flow(id) * (adj[u][i].cost / (n + 1));
        }

        return total;
    }

    long long flow(int id) const{
        int u = pos[id].first, i = pos[id].second;
        const Arc& a = adj[u][i];
        return adj[a.to][a.rev].cap;
    }

    /// Turns the circulation eps-optimal: saturate every negative reduced cost arc, then discharge the excesses FIFO
    void refine(long long eps){
        for (int u = 0; u < n; u++){
            for (auto& a : adj[u]){
                if (a.cap > 0 && reduced_cost(u, a) < 0) push(u, a, a.cap);
            }
        }

        queue<int> active;
        vector<bool> queued(n, false);
        for (int u = 0; u < n; u++){
            cur[u] = 0;
            if (excess[u] > 0) active.push(u), queued[u] = true;
        }

        while (!active.empty()){
            int u = active.front();
            active.pop(), queued[u] = false;
            while (excess[u] > 0){
                if (cur[u] == (int)adj[u].size()) relabel(u, eps);
                Arc& a = adj[u][cur[u]];
                if (a.cap == 0 || reduced_cost(u, a) >= 0){
                    cur[u]++;
                    continue;
                }

                push(u, a, min(excess[u], a.cap));
                if (excess[a.to] > 0 && !queued[a.to]) active.push(a.to), queued[a.to] = true;
            }
        }
    }

    long long reduced_cost(int u, const Arc& a) const{
        return potential[u] + a.cost - potential[a.to];
    }

    void push(int u, Arc& a, long long amount){
        a.cap -= amount, adj[a.to][a.rev].cap += amount;
        excess[u] -= amount, excess[a.to] += amount;
    }

    /// An excess node always has a residual arc: its excess arrived along arcs whose reverses are residual
    void relabel(int u, long long eps){
        long long best = LLONG_MIN;
        for (auto& a : adj[u]){
            if (a.cap > 0) best = max(best, potential[a.to] - a.cost);
        }
        potential[u] = best - eps;
        cur[u] = 0;
    }
};

/***
 *
 * Fast I/O
 * Buffered stdin and stdout, about 5x faster than scanf for integers, interactive problems included
 *
 * Complexity: O(1) amortized per character, one system call per buffer of up to 8192 bytes
 *
 * fio::flush(): writes the pending output now, which also happens at normal exit
 * fio::read(a, b, ...): reads whitespace separated values into a, b, ..., returns the count read before the input ended
 * fio::read_char(): the next input byte, whitespace included, EOF at the end of input
 * fio::read_line(s): reads one line into s without its newline or a trailing \r, false only at the end of input
 * fio::write(a, b, ...): writes a, b, ... space separated and ends the line, a vector argument on its own line
 * fio::fixed(x, digits): a floating x with exactly digits digits after the point, the same text as printf("%.*f")
 *
 * Notes:
 *   - read takes any integer including __int128, float, double, long double, strings, chars and vectors of these
 *   - Reading into a char array does not compile: read a string, or a grid as vector<string>
 *   - write takes integers, strings, chars, vectors of these and fio::fixed values
 *   - Once fio handles a stream, use nothing else on it: scanf, printf, cin or cout would reorder the input or output
 *   - An integer read skips everything up to the next digit or -, words included, where scanf fails and reads nothing
 *   - A char reads one non-space character
 *   - A number or string read eats the byte after it: read_line next gets the next line after "9\n", "" after "9\r\n"
 *   - A text line after a number line, under any line ending: read_line(s), k = stoi(s), then read_line(text)
 *   - A loop over read_char() parses characters 2-3x faster than read(char) and about 4x faster than read(string)
 *   - A vector reads exactly its current size, so read a length first: read(n); a.resize(n); read(a);
 *   - read(u, ar[u], d) binds ar[u] before u is read, so read an index on its own first: read(u); read(ar[u], d);
 *   - Writing a float without fixed() does not compile, so its precision is always chosen
 *   - fixed() is about 8x faster than printf while |x| * 10^digits < 2^52 and digits <= 18, as fast as printf otherwise
 *   - A floating token read keeps its first 127 characters
 *   - A float, double or long double read gives strtof's, strtod's or strtold's value, 2-3x faster on short decimals
 *   - Interactive problems need no flush(): pending output is written each time the input buffer runs empty
 *   - Output is lost on abnormal termination such as abort() or _exit()
 *
***/

#include <bits/stdtr1c++.h>
#include <unistd.h>  /// read() and write(), which MinGW's unistd.h also declares, so Windows judges compile them too

using namespace std;

/// Global buffers on purpose: a second reader would split stdin between two buffers, a second writer reorder stdout
namespace fio{
    const int BUF_SIZE = 8192;

    int buf_len = 0, inptr = 0, outptr = 0;
    char inbuf[BUF_SIZE], outbuf[BUF_SIZE], tmpbuf[128];

    /// write, not fwrite: fwrite strands bytes in stdout's buffer, and fflush after it costs a second call, 7% slower
    void flush(){
        int done = 0;
        while (done < outptr){
            int len = ::write(1, outbuf + done, outptr - done);
            if (len <= 0) break;
            done += len;
        }
        outptr = 0;
    }

    /// Returns int so that EOF never collides with a 0xFF byte or with an unsigned char platform
    inline int read_char(){
        if (inptr >= buf_len){
            /// An interactive judge answers only after it has read our query, so the query leaves before we wait
            flush();

            /// read returns the bytes available, fread waits for all 8192 or EOF: a deadlock on an interactive pipe
            inptr = 0, buf_len = ::read(0, inbuf, BUF_SIZE);
            if (buf_len <= 0) return EOF;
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

        /// A local, since an int x may alias inptr or buf_len and writing it per digit forces their reload from memory
        T v = 0;

        /// Accumulate as negative so that the minimum value (e.g. INT_MIN) does not overflow
        for (; isdigit(c); c = read_char()){
            v = v * 10 - (c - '0');
        }
        x = neg ? v : -v;

        return true;
    }

    /// Returns the length kept in tmpbuf, 0 only at the end of input
    int read_token(){
        int c = ' ', len = 0;

        while (isspace(c) && c != EOF) c = read_char();
        if (c == EOF) return 0;

        for (; !isspace(c) && c != EOF; c = read_char()){
            if (len + 1 < (int)sizeof(tmpbuf)) tmpbuf[len++] = c;
        }
        tmpbuf[len] = 0;
        return len;
    }

    /// Digits m and 10^|e| both exact in F round once, as parse does: 2-3x faster than parse on short tokens
    template <typename F, F (*parse)(const char *, char **)>
    bool read_floating(F &x, int max_len, unsigned long long max_mantissa, int max_exp){
        int len = read_token();
        if (!len) return false;

        /// x87 arithmetic (FLT_EVAL_METHOD != 0) rounds float and double twice, long double once
        bool own_width = !FLT_EVAL_METHOD || is_same<F, long double>::value;

        /// A longer token skips the digit scan, which would make its parse about 10% slower
        if (len <= max_len && own_width){
            static const F p10[] = {1e0L, 1e1L, 1e2L, 1e3L, 1e4L, 1e5L, 1e6L, 1e7L, 1e8L, 1e9L,
                                    1e10L, 1e11L, 1e12L, 1e13L, 1e14L, 1e15L, 1e16L, 1e17L, 1e18L, 1e19L,
                                    1e20L, 1e21L, 1e22L, 1e23L, 1e24L, 1e25L, 1e26L, 1e27L};
            const unsigned char *s = (const unsigned char *)tmpbuf + (*tmpbuf == '-' || *tmpbuf == '+');
            unsigned long long m = 0;
            int digits = 0, e = 0;
            for (; isdigit(*s); s++) m = m * 10 + (*s - '0'), digits++;
            if (*s == '.'){
                for (s++; isdigit(*s); s++) m = m * 10 + (*s - '0'), digits++, e--;
            }

            /// No exponent digits after the e equals strtod, which then ignores the e
            if (*s == 'e' || *s == 'E'){
                int sign = s[1] == '-' ? -1 : 1, ex = 0;
                s += 1 + (s[1] == '-' || s[1] == '+');
                for (; isdigit(*s) && ex < 1000; s++) ex = ex * 10 + (*s - '0');
                e += sign * ex;
            }

            if (!*s && digits && digits <= 19 && m <= max_mantissa && e >= -max_exp && e <= max_exp){
                F v = e < 0 ? m / p10[-e] : m * p10[e];
                x = *tmpbuf == '-' ? -v : v;
                return true;
            }
        }

        x = parse(tmpbuf, nullptr);
        return true;
    }

    /// Each float parses at its own width, since strtold then a cast to double rounds twice and can miss by one ulp
    bool read_one(float &x){
        return read_floating<float, strtof>(x, 10, 1 << 24, 10);
    }

    /// 22 characters keep 16-digit scientific tokens like -1.234567890123456e-05 on the fast path
    bool read_one(double &x){
        return read_floating<double, strtod>(x, 22, 1ULL << 53, 22);
    }

    /// Only an x87 64-bit mantissa takes the fast path: a double-double long double does not round a division once
    bool read_one(long double &x){
        return read_floating<long double, strtold>(x, 21, ~0ULL, LDBL_MANT_DIG == 64 ? 27 : -1);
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

    /// Without it a char * picks the integer template, an exact match that beats the const char * overload
    void write_one(char *s){
        write_one((const char *)s);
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
        static const long long p10[] = {1, 10, 100, 1000, 10000, 100000, 1000000, 10000000, 100000000, 1000000000,
            10000000000, 100000000000, 1000000000000, 10000000000000, 100000000000000, 1000000000000000,
            10000000000000000, 100000000000000000, 1000000000000000000};

        if (f.digits >= 0 && f.digits <= 18){
            long double scaled = fabsl(f.value) * p10[f.digits];

            /// Rounding never moves the product across k + 0.5, exact below 2^52, so only an exact k + 0.5 needs printf
            if (scaled < 4503599627370496.0L && scaled - (long long)scaled != 0.5L){
                long long q = scaled + 0.5L;
                if (signbit(f.value)) write_char('-');
                write_one(q / p10[f.digits]);
                if (!f.digits) return;

                long long r = q % p10[f.digits];
                for (int j = f.digits - 1; j >= 0; j--) tmpbuf[j] = '0' + r % 10, r /= 10;
                write_char('.');
                for (int j = 0; j < f.digits; j++) write_char(tmpbuf[j]);
                return;
            }
        }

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

#define MAX 1010

const long long INF = 1LL << 60;

int n, m, U[MAX], V[MAX], P[MAX], S[MAX], X[MAX];
long long dis[110][110];

long long min_cycle(){
    int i, j, k;
    long long res = INF;

    for (i = 0; i < n; i++){
        for (j = 0; j < n; j++) dis[i][j] = INF;
    }
    for (i = 0; i < m; i++) dis[U[i]][V[i]] = min(dis[U[i]][V[i]], (long long)P[i] - S[i]);

    for (k = 0; k < n; k++){
        for (i = 0; i < n; i++){
            if (dis[i][k] == INF) continue;
            for (j = 0; j < n; j++){
                if (dis[k][j] != INF) dis[i][j] = min(dis[i][j], dis[i][k] + dis[k][j]);
            }
        }
    }

    for (i = 0; i < n; i++) res = min(res, dis[i][i]);
    return res;
}

long long solve(){
    int i, forced = 0;
    long long M = 1, used = 0;

    for (i = 0; i < m; i++) M += abs(P[i] - S[i]);

    MinCostCirculation g(n);
    for (i = 0; i < m; i++){
        forced += X[i];
        g.add_edge(U[i], V[i], 1, P[i] - S[i] - (X[i] ? M : 0));
    }

    long long res = g.solve() + (M * forced);
    for (i = 0; i < m; i++){
        if (X[i] && !g.flow(i)) return INF;
        used += g.flow(i);
    }

    if (!used) res = min_cycle();
    return res;
}

int main(){
    int t, i, T = 0;
    char buf[64];

    while (read(t)){
        while (t--){
            read(n, m);
            long long base = 0;
            for (i = 0; i < m; i++){
                read(U[i], V[i], P[i], S[i], X[i]);
                U[i]--, V[i]--;
                base += S[i];
            }

            long long res = solve();
            if (res == INF) snprintf(buf, sizeof(buf), "Case %d: impossible", ++T);
            else snprintf(buf, sizeof(buf), "Case %d: %lld", ++T, base + res);
            write(string(buf));
        }
    }

    return 0;
}
