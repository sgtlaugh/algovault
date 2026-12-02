/***
 *
 * Functional Graph
 * Cycles, tails and long jumps in a graph where every node has exactly one outgoing edge, v -> next[v]
 *
 * Complexity: O(n) to build and memory, O(log n) per dist and jump
 *
 * FunctionalGraph g(next): nodes 0..n-1 with next[v] in [0, n), self loops allowed
 * g.dist(a, b): the fewest steps from a to b, 0 when a = b, -1 if b is never reached
 * g.jump(v, k): the node reached from v after k >= 0 steps, k a long long
 * g.cycles[c]: the nodes of cycle c in walking order, so next[cycles[c][i]] = cycles[c][i + 1] cyclically
 * g.cycle[v]: the cycle that v ends on, cycles are numbered from 0
 * g.entry[v]: the first cycle node reached from v, v itself on a cycle
 * g.pos[v]: v's index in cycles[cycle[v]] for a cycle node, -1 for a tail node
 * g.tail[v]: the number of steps from v to entry[v], 0 on a cycle
 *
 * Notes:
 *   - The cycle length of v is cycles[cycle[v]].size(), and the cycle position it first reaches is pos[entry[v]]
 *   - Iterative, so tails of length 1e6 are safe
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct FunctionalGraph{
    int n;
    vector<int> next;
    vector<vector<int>> cycles;
    vector<int> cycle, entry, pos, tail;
    vector<int> tin, depth_start, by_depth;  /// tail nodes in preorder, grouped by tail: by_depth[depth_start[d]..]

    FunctionalGraph(const vector<int>& next) : n(next.size()), next(next), cycle(n, -1), entry(n), pos(n, -1), tail(n){
        for (int v : next) assert(0 <= v && v < n);

        find_cycles();
        order_tails();
    }

    long long dist(int a, int b) const{
        if (cycle[a] != cycle[b]) return -1;

        if (pos[b] != -1){
            long long len = cycles[cycle[b]].size();
            return tail[a] + (pos[b] - pos[entry[a]] + len) % len;
        }
        if (tail[a] < tail[b]) return -1;

        int k = tail[a] - tail[b];
        return jump(a, k) == b ? k : -1;
    }

    int jump(int v, long long k) const{
        assert(k >= 0);
        if (k < tail[v]){
            /// The ancestor at depth d is the last node of depth d whose preorder index is at most v's
            int d = tail[v] - k;
            auto first = by_depth.begin() + depth_start[d], last = by_depth.begin() + depth_start[d + 1];
            auto it = upper_bound(first, last, tin[v], [&](int t, int u){ return t < tin[u]; });
            return *prev(it);
        }

        const vector<int>& ring = cycles[cycle[v]];
        return ring[(pos[entry[v]] + (k - tail[v])) % ring.size()];
    }

    void find_cycles(){
        /// 0 unvisited, 1 on the current walk, 2 finished
        vector<char> state(n, 0);
        vector<int> walk;
        for (int s = 0; s < n; s++){
            walk.clear();
            int v = s;
            while (state[v] == 0) state[v] = 1, walk.push_back(v), v = next[v];

            if (state[v] == 1){
                vector<int> ring(find(walk.begin(), walk.end(), v), walk.end());
                for (int i = 0; i < (int)ring.size(); i++) cycle[ring[i]] = cycles.size(), pos[ring[i]] = i;
                cycles.push_back(ring);
            }
            for (int u : walk) state[u] = 2;
        }
    }

    void order_tails(){
        /// Reverse tree edges u -> next[u] for every tail node u, as flat adjacency lists
        vector<int> start(n + 1, 0), child(n);
        for (int u = 0; u < n; u++) if (pos[u] == -1) start[next[u] + 1]++;
        for (int v = 0; v < n; v++) start[v + 1] += start[v];
        vector<int> slot(start.begin(), start.end() - 1);
        for (int u = 0; u < n; u++) if (pos[u] == -1) child[slot[next[u]]++] = u;

        vector<int> preorder, stack;
        tin.assign(n, 0);
        for (int r = 0; r < n; r++){
            if (pos[r] == -1) continue;
            entry[r] = r, stack.push_back(r);
            while (!stack.empty()){
                int v = stack.back();
                stack.pop_back();
                tin[v] = preorder.size(), preorder.push_back(v);
                for (int i = start[v]; i < start[v + 1]; i++){
                    int u = child[i];
                    cycle[u] = cycle[v], entry[u] = entry[v], tail[u] = tail[v] + 1;
                    stack.push_back(u);
                }
            }
        }

        int max_tail = *max_element(tail.begin(), tail.end());
        depth_start.assign(max_tail + 2, 0);
        for (int v : preorder) depth_start[tail[v] + 1]++;
        for (int d = 0; d <= max_tail; d++) depth_start[d + 1] += depth_start[d];
        by_depth.resize(n);
        vector<int> fill_at(depth_start.begin(), depth_start.end() - 1);
        for (int v : preorder) by_depth[fill_at[tail[v]]++] = v;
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

int main(){
    int t, n, i, u, v, best, res, cs = 0;
    char buf[64];

    while (read(t)){
        while (t--){
            read(n);
            vector<int> next(n);
            for (i = 0; i < n; i++){
                read(u, v);
                next[u - 1] = v - 1;
            }

            FunctionalGraph g(next);
            best = -1, res = 0;
            for (i = 0; i < n; i++){
                int seen = g.tail[i] + g.cycles[g.cycle[i]].size();
                if (seen > best) best = seen, res = i;
            }
            snprintf(buf, sizeof(buf), "Case %d: %d", ++cs, res + 1);
            write(string(buf));
        }
    }

    return 0;
}
