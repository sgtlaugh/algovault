/***
 *
 * Edge Coloring
 * Colors the edges so that edges sharing a vertex get different colors
 *
 * Complexity:
 *   - BipartiteEdgeColoring: O(n + m n) expected time
 *   - VizingEdgeColoring: O(n m) time, O(n D) memory for maximum degree D
 *
 * BipartiteEdgeColoring g(n_left, n_right): left vertices 0..n_left - 1, right vertices 0..n_right - 1
 * g.add_edge(u, v): edge from left u to right v, parallel edges allowed
 * g.solve(): color of every edge in insertion order, in 0..D - 1, optimal by Konig's theorem
 *
 * VizingEdgeColoring g(n): vertices 0..n - 1, the graph must be simple (no loops, no parallel edges)
 * g.add_edge(u, v): undirected edge
 * g.solve(): color of every edge in insertion order, in 0..D (Misra-Gries), as a D coloring is NP-hard in general
 *
 * Notes:
 *   - Both solve() calls can be repeated after adding more edges
 *   - VizingEdgeColoring allocates n (D + 1) ints, so a star with n = 1e5 needs 40 GB
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct BipartiteEdgeColoring{
    int n_left, n_right;
    vector<array<int, 2>> edges;

    BipartiteEdgeColoring(int n_left, int n_right) : n_left(n_left), n_right(n_right) {}

    void add_edge(int u, int v){
        edges.push_back({u, v});
    }

    vector<int> solve(){
        int m = edges.size(), k = 0;
        vector<int> deg[2] = {vector<int>(n_left), vector<int>(n_right)};

        for (auto& e : edges){
            k = max({k, ++deg[0][e[0]], ++deg[1][e[1]]});
        }

        /// A free color at x always exists below deg(x): candidates[s][x] holds every free one, stale ones pop lazily
        vector<vector<int>> candidates[2];
        for (int s = 0; s < 2; s++){
            for (int d : deg[s]){
                candidates[s].emplace_back(d);
                iota(candidates[s].back().rbegin(), candidates[s].back().rend(), 0);
            }
        }

        /// (side, vertex, color) -> edge or -1, hashed instead of an O(n D) table, 8m slots for at most 4m keys ever
        int bits = 1;
        while ((1LL << bits) < 8LL * m) bits++;
        vector<pair<long long, int>> table(1LL << bits, {-1, -1});
        vector<int> color(m, -1), path;
        auto slot = [&](int s, int x, int c) -> int& {
            long long key = (s ? (long long)n_left + x : x) * k + c;
            size_t i = (unsigned long long)key * 0x9E3779B97F4A7C15ULL >> (64 - bits);
            while (table[i].first != key && table[i].first != -1) i = (i + 1) & (table.size() - 1);
            if (table[i].first == -1) table[i] = {key, -1};
            return table[i].second;
        };
        auto first_free = [&](int s, int x){
            auto& list = candidates[s][x];
            while (slot(s, x, list.back()) != -1) list.pop_back();
            return list.back();
        };

        for (int e = 0; e < m; e++){
            int u = edges[e][0], v = edges[e][1], a = first_free(0, u), b = first_free(1, v);
            if (slot(1, v, a) != -1){
                /// The a/b path from v enters left vertices by a edges, so it never reaches u where a is free
                path.clear();
                int side = 1, x = v, c = a;
                for (; slot(side, x, c) != -1; side ^= 1, c ^= a ^ b){
                    int f = slot(side, x, c);
                    path.push_back(f);
                    x = edges[f][side ^ 1];
                }
                /// The path's far end loses color c ^ a ^ b, the only color the inversion frees apart from a at v
                candidates[side][x].push_back(c ^ a ^ b);

                for (int f : path){
                    for (int s = 0; s < 2; s++) slot(s, edges[f][s], color[f]) = -1;
                }
                for (int f : path){
                    color[f] ^= a ^ b;
                    for (int s = 0; s < 2; s++) slot(s, edges[f][s], color[f]) = f;
                }
            }
            color[e] = a;
            slot(0, u, a) = slot(1, v, a) = e;
        }

        return color;
    }
};

struct VizingEdgeColoring{
    int n;
    vector<array<int, 2>> edges;

    VizingEdgeColoring(int n) : n(n) {}

    void add_edge(int u, int v){
        assert(u != v);
        edges.push_back({u, v});
    }

    vector<int> solve(){
        int m = edges.size(), k = 1;
        vector<int> deg(n);

        /// A parallel edge breaks the fan rotation: it reads past adj and gives both copies one color
        vector<pair<int, int>> pairs;
        for (auto& e : edges) pairs.push_back(minmax(e[0], e[1]));
        sort(pairs.begin(), pairs.end());
        assert(adjacent_find(pairs.begin(), pairs.end()) == pairs.end());

        for (auto& e : edges){
            k = max({k, ++deg[e[0]] + 1, ++deg[e[1]] + 1});
        }

        /// adj[x * k + c]: neighbor of x through color c or -1, flat since hashing it ran 14x slower on dense graphs
        vector<int> adj((size_t)n * k, -1), free_color(n), fan(k + 1), fan_color(k + 1), seen;
        auto at = [&](int x, int c) -> int& { return adj[(long long)x * k + c]; };

        for (auto& e : edges){
            int u = e[0], v = e[1], c = free_color[u], d, len = 0;
            fan[0] = v;
            seen.assign(k, 0);
            while (d = free_color[v], !seen[d] && (v = at(u, d)) != -1){
                seen[d] = ++len;
                fan_color[len] = d, fan[len] = v;
            }

            /// Inverts the c/d path starting at u, which recolors u's d edge (fan[seen[d]], if any) to c
            fan_color[seen[d]] = c;
            int end = u;
            for (int x = u, cd = d; x != -1; cd ^= c ^ d, x = at(x, cd)){
                swap(at(x, cd), at(x, cd ^ c ^ d));
                end = x;
            }

            /// Rotates the fan until its current tip has d free, then colors the tip's edge d
            int i = 0;
            while (at(fan[i], d) != -1){
                int left = fan[i], right = fan[++i], f = fan_color[i];
                at(u, f) = left, at(left, f) = u;
                at(right, f) = -1;
                free_color[right] = f;
            }
            at(u, d) = fan[i], at(fan[i], d) = u;

            for (int y : {fan[0], u, end}){
                free_color[y] = 0;
                while (at(y, free_color[y]) != -1) free_color[y]++;
            }
        }

        vector<int> color(m, 0);
        for (int i = 0; i < m; i++){
            while (at(edges[i][0], color[i]) != edges[i][1]) color[i]++;
        }

        return color;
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
 *   - A - not followed by a digit reads as 0 and eats the byte after it, so "3 - 4" reads 3, then 0, then 4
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
        while (isdigit(c)){
            v = v * 10 - (c - '0');

            /// The digits already buffered are read through a local pointer, 15% faster than a read_char call per digit
            const char *p = inbuf + inptr, *end = inbuf + buf_len;
            while (p < end && (unsigned)(*p - '0') < 10) v = v * 10 - (*p++ - '0');
            inptr = p - inbuf;

            /// A buffered non-digit ends the number and is eaten, else the digits may go on after a refill
            if (p < end){
                inptr++;
                break;
            }
            c = read_char();
        }
        x = neg ? v : -v;

        return true;
    }

    /// The C locale's isspace set, false for EOF, and 1.4-1.7x faster for strings and chars than isspace's table lookup
    inline bool is_space(int c){
        return c == ' ' || (c >= '\t' && c <= '\r');
    }

    /// Returns the length kept in tmpbuf, 0 only at the end of input
    int read_token(){
        int c = ' ', len = 0;

        while (is_space(c)) c = read_char();
        if (c == EOF) return 0;

        for (; !is_space(c) && c != EOF; c = read_char()){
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

        while (is_space(c)) c = read_char();
        if (c == EOF) return false;

        for (s.clear(); !is_space(c) && c != EOF; c = read_char()){
            s.push_back(c);
        }

        return true;
    }

    bool read_one(char &ch){
        int c;
        do c = read_char(); while (is_space(c));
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

#define MAX 5010

int n, m, k, t, x[MAX], y[MAX], deg[2][210], used[2][210], base[2][210];

int main(){
    int i, s, res = 0;

    read(n, m, k, t);
    for (i = 0; i < k; i++){
        read(x[i], y[i]);
        deg[0][x[i]]++, deg[1][y[i]]++;
    }

    int cnt[2] = {0, 0};
    for (s = 0; s < 2; s++){
        for (i = 1; i <= (s ? m : n); i++){
            base[s][i] = cnt[s];
            cnt[s] += (deg[s][i] + t - 1) / t;
            res += (deg[s][i] % t) != 0;
        }
    }

    BipartiteEdgeColoring g(cnt[0], cnt[1]);
    for (i = 0; i < k; i++){
        int u = base[0][x[i]] + (used[0][x[i]]++ / t);
        int v = base[1][y[i]] + (used[1][y[i]]++ / t);
        g.add_edge(u, v);
    }

    vector<int> color = g.solve();
    for (i = 0; i < k; i++) color[i]++;
    write(res);
    write(color);
    return 0;
}
