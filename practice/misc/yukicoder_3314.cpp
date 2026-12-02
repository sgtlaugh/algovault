/***
 *
 * Parallel Binary Search
 * For many queries at once, the fewest updates of a fixed sequence after which each query's condition holds
 *
 * Complexity: O(log(t + 2) (t U + q C + R)) for update cost U, check cost C and reset cost R, O(q + t) memory
 *
 * parallel_binary_search(q, t, reset, apply, check): res[i] = the fewest k in [0, t] whose updates make check(i) true
 *
 * Notes:
 *   - reset() restores the state before any update, apply(k) performs update k, check(i) reads query i's condition
 *   - Each round calls reset, then apply(0), apply(1), ... in order, checking every unfinished query once
 *   - res[i] = t + 1 when check(i) stays false after all t updates
 *   - check(i) must be monotone in the number of updates applied: once true it stays true
 *   - Use it when one binary search per query would replay the updates q log t times, as in SPOJ METEORS
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template<typename Reset, typename Apply, typename Check>
vector<int> parallel_binary_search(int q, int t, Reset reset, Apply apply, Check check){
    assert(q >= 0 && t >= 0);
    vector<int> lo(q, 0), hi(q, t + 1), head(t + 1), next(q);

    while (true){
        /// Queries are bucketed by their midpoint, so one pass over the updates answers all of them
        fill(head.begin(), head.end(), -1);
        int last = -1;
        for (int i = 0; i < q; i++){
            if (lo[i] == hi[i]) continue;
            int mid = (lo[i] + hi[i]) / 2;
            next[i] = head[mid], head[mid] = i, last = max(last, mid);
        }
        if (last == -1) break;

        reset();
        for (int k = 0; k <= last; k++){
            if (k > 0) apply(k - 1);
            for (int i = head[k]; i != -1; i = next[i]){
                if (check(i)) hi[i] = k;
                else lo[i] = k + 1;
            }
        }
    }

    return lo;
}

/***
 *
 * Segment Tree Beats
 * Range chmin, range chmax, range add and range assign, with range sum, min and max queries
 *
 * Complexity: O(log^2 n) amortized per update, O(log n) per query, O(n) build and memory
 *
 * SegmentTreeBeats st(n): n zeros, n >= 1
 * SegmentTreeBeats st(a): the values of a, a.size() >= 1
 * st.add(l, r, x): a[i] += x for l <= i <= r
 * st.assign(l, r, x): a[i] = x for l <= i <= r
 * st.chmax(l, r, x): a[i] = max(a[i], x) for l <= i <= r
 * st.chmin(l, r, x): a[i] = min(a[i], x) for l <= i <= r
 * st.query_max(l, r): maximum of a[l..r]
 * st.query_min(l, r): minimum of a[l..r]
 * st.query_sum(l, r): sum of a[l..r]
 *
 * Notes:
 *   - Positions are 0-indexed and every call needs 0 <= l <= r < n
 *   - max |a[i]| plus the sum of |x| over all updates must be at most 9e18, and a queried sum must fit in long long
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct SegmentTreeBeats{
    /// Marks a missing second maximum / second minimum, values never reach these under the documented range
    static constexpr long long NO_MAX = LLONG_MIN, NO_MIN = LLONG_MAX;

    /// max2 and min2 are strict, never equal to max1 and min1, and sum is unsigned so an intermediate overflow wraps
    struct Node{
        unsigned long long sum = 0;
        long long max1 = 0, max2 = NO_MAX, min1 = 0, min2 = NO_MIN;
        int cnt_max = 0, cnt_min = 0, len = 0;
        long long add = 0, assign = 0;
        bool has_assign = false;
    };

    struct Summary{
        unsigned long long sum = 0;
        long long min = LLONG_MAX, max = LLONG_MIN;
    };

    enum Op{ADD, ASSIGN, CHMAX, CHMIN};

    int n;
    vector<Node> tree;

    SegmentTreeBeats(int n) : SegmentTreeBeats(vector<long long>(n, 0)) {}

    /// The mid-split recursion on [0, n - 1] never reaches index 2 * next_pow2(n)
    SegmentTreeBeats(const vector<long long>& a) : n(a.size()){
        assert(n >= 1);
        tree.assign(2 << __lg(2 * n - 1), Node());
        build(a, 1, 0, n - 1);
    }

    void add(int l, int r, long long x){ update(l, r, ADD, x); }
    void assign(int l, int r, long long x){ update(l, r, ASSIGN, x); }
    void chmax(int l, int r, long long x){ update(l, r, CHMAX, x); }
    void chmin(int l, int r, long long x){ update(l, r, CHMIN, x); }
    long long query_max(int l, int r){ return query(l, r).max; }
    long long query_min(int l, int r){ return query(l, r).min; }
    long long query_sum(int l, int r){ return (long long)query(l, r).sum; }

    void build(const vector<long long>& a, int idx, int l, int r){
        tree[idx].len = r - l + 1;
        if (l == r){
            Node& v = tree[idx];
            v.sum = a[l], v.max1 = v.min1 = a[l], v.cnt_max = v.cnt_min = 1;
            return;
        }

        int c = (l + r) >> 1;
        build(a, idx << 1, l, c);
        build(a, idx << 1 | 1, c + 1, r);
        pull(idx);
    }

    void update(int l, int r, Op op, long long x){
        assert(0 <= l && l <= r && r < n);
        update(1, 0, n - 1, l, r, op, x);
    }

    void update(int idx, int a, int b, int l, int r, Op op, long long x){
        if (r < a || b < l || no_effect(tree[idx], op, x)) return;
        if (l <= a && b <= r && can_tag(tree[idx], op, x)){
            apply(idx, op, x);
            return;
        }

        push(idx);
        int c = (a + b) >> 1;
        update(idx << 1, a, c, l, r, op, x);
        update(idx << 1 | 1, c + 1, b, l, r, op, x);
        pull(idx);
    }

    Summary query(int l, int r){
        assert(0 <= l && l <= r && r < n);

        Summary res;
        collect(1, 0, n - 1, l, r, res);
        return res;
    }

    void pull(int idx){
        const Node &p = tree[idx << 1], &q = tree[idx << 1 | 1];
        Node& v = tree[idx];

        v.sum = p.sum + q.sum;

        if (p.max1 == q.max1) v.max1 = p.max1, v.cnt_max = p.cnt_max + q.cnt_max, v.max2 = max(p.max2, q.max2);
        else if (p.max1 > q.max1) v.max1 = p.max1, v.cnt_max = p.cnt_max, v.max2 = max(p.max2, q.max1);
        else v.max1 = q.max1, v.cnt_max = q.cnt_max, v.max2 = max(p.max1, q.max2);

        if (p.min1 == q.min1) v.min1 = p.min1, v.cnt_min = p.cnt_min + q.cnt_min, v.min2 = min(p.min2, q.min2);
        else if (p.min1 < q.min1) v.min1 = p.min1, v.cnt_min = p.cnt_min, v.min2 = min(p.min2, q.min1);
        else v.min1 = q.min1, v.cnt_min = q.cnt_min, v.min2 = min(p.min1, q.min2);
    }

    static bool no_effect(const Node& v, Op op, long long x){
        return (op == CHMIN && v.max1 <= x) || (op == CHMAX && v.min1 >= x);
    }

    static bool can_tag(const Node& v, Op op, long long x){
        if (op == CHMIN) return v.max2 < x;
        if (op == CHMAX) return v.min2 > x;
        return true;
    }

    void apply(int idx, Op op, long long x){
        if (op == ADD) apply_add(idx, x);
        else if (op == ASSIGN) apply_assign(idx, x);
        else if (op == CHMAX) apply_chmax(idx, x);
        else apply_chmin(idx, x);
    }

    /// A node's pending chmin / chmax is implicit: a child whose max exceeds the node's max is clamped down to it
    void push(int idx){
        Node& v = tree[idx];

        for (int child : {idx << 1, idx << 1 | 1}){
            if (v.has_assign){
                apply_assign(child, v.assign);
                continue;
            }

            if (v.add) apply_add(child, v.add);
            if (tree[child].max1 > v.max1) apply_chmin(child, v.max1);
            if (tree[child].min1 < v.min1) apply_chmax(child, v.min1);
        }
        v.add = 0, v.has_assign = false;
    }

    void collect(int idx, int a, int b, int l, int r, Summary& res){
        if (r < a || b < l) return;
        if (l <= a && b <= r){
            res.sum += tree[idx].sum;
            res.min = min(res.min, tree[idx].min1), res.max = max(res.max, tree[idx].max1);
            return;
        }

        push(idx);
        int c = (a + b) >> 1;
        collect(idx << 1, a, c, l, r, res);
        collect(idx << 1 | 1, c + 1, b, l, r, res);
    }

    void apply_add(int idx, long long x){
        Node& v = tree[idx];

        v.sum += (unsigned long long)x * v.len;
        v.max1 += x, v.min1 += x;
        if (v.max2 != NO_MAX) v.max2 += x;
        if (v.min2 != NO_MIN) v.min2 += x;

        if (v.has_assign) v.assign += x;
        else v.add += x;
    }

    void apply_assign(int idx, long long x){
        Node& v = tree[idx];
        v.sum = (unsigned long long)x * v.len;
        v.max1 = v.min1 = x, v.max2 = NO_MAX, v.min2 = NO_MIN;
        v.cnt_max = v.cnt_min = v.len;
        v.assign = x, v.has_assign = true, v.add = 0;
    }

    /// Requires min1 < x < min2: only minimums change, a node with one or two distinct values also moves its max side
    void apply_chmax(int idx, long long x){
        Node& v = tree[idx];
        v.sum += ((unsigned long long)x - (unsigned long long)v.min1) * v.cnt_min;
        if (v.max1 == v.min1) v.max1 = x;
        else if (v.max2 == v.min1) v.max2 = x;
        v.min1 = x;

        if (v.has_assign) v.assign = x;
    }

    /// Requires max2 < x < max1, the mirror of apply_chmax
    void apply_chmin(int idx, long long x){
        Node& v = tree[idx];
        v.sum += ((unsigned long long)x - (unsigned long long)v.max1) * v.cnt_max;
        if (v.min1 == v.max1) v.min1 = x;
        else if (v.min2 == v.max1) v.min2 = x;
        v.max1 = x;

        if (v.has_assign) v.assign = x;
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

int main(){
    int n, k, q, i;

    read(n, k, q);
    vector<long long> ar(n);
    read(ar);
    vector<int> ul(k), ur(k), ql(q), qr(q);
    vector<long long> ux(k), qx(q);
    for (i = 0; i < k; i++) read(ul[i], ur[i], ux[i]);
    for (i = 0; i < q; i++) read(ql[i], qr[i], qx[i]);

    SegmentTreeBeats st(ar);
    vector<int> res = parallel_binary_search(q, k,
        [&](){ st = SegmentTreeBeats(ar); },
        [&](int j){ st.chmax(ul[j] - 1, ur[j] - 1, ux[j]); },
        [&](int j){ return st.query_sum(ql[j] - 1, qr[j] - 1) >= qx[j]; });

    for (i = 0; i < q; i++) write(res[i] > k ? -1 : res[i]);
    return 0;
}
