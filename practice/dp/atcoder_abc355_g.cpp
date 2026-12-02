/***
 *
 * Aliens Trick (WQS Binary Search, Lagrangian Relaxation)
 * Minimum cost of a solution with exactly k items, when that cost f(k) is convex in k
 *
 * Complexity: O(log(hi - lo)) solver calls, 100 for floating-point bounds
 *
 * aliens_trick(k, lo, hi, solver): f(k), in the solver's value type
 * solver(lambda): {min over all solutions of cost + lambda * items, the items of any solution reaching it}
 *
 * Notes:
 *   - f convex on its domain and k inside it, f(k) exact for integer costs and bounds
 *   - Real costs take floating-point bounds, the error is then the rounding of lambda * k, so keep [lo, hi] tight
 *   - [lo, hi] contains every -(f(c) - f(c - 1)), so M = max |f(c) - f(c - 1)| gives [-M, M]
 *   - The bounds' type fits hi - lo, the solver's value type fits cost + max(|lo|, |hi|) * (max items)
 *   - Maximizing a concave f: minimize the negated gains and negate the result
 *   - With concave_1d1d_dp_opt as the solver, items = the hops of its opt from n back to 0, so the cost needs no count
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template <typename T, typename Solver>
auto aliens_trick(long long k, T lo, T hi, Solver solver){
    using V = decltype(solver(lo).first);
    auto dual = [&](T lambda, V value){ return value - V(lambda) * V(k); };

    /// Halving a real interval never makes lo == hi, so floating-point bounds take a fixed count of steps
    if constexpr (is_floating_point_v<T>){
        for (int it = 0; it < 100; it++){
            T mid = (lo + hi) / 2;
            if (solver(mid).second <= k) hi = mid;
            else lo = mid;
        }

        return dual(hi, solver(hi).first);
    }

    optional<V> below;
    while (lo < hi){
        T mid = lo + (hi - lo) / 2;
        auto [value, items] = solver(mid);
        if (items <= k) hi = mid;
        else{
            lo = mid + 1;
            below = value;
        }
    }

    /// Tied counts can stop the search one past the lambdas reaching f(k), and below holds the value at lo - 1
    V res = dual(lo, solver(lo).first);
    if (below) res = max(res, dual(lo - 1, *below));
    return res;
}

/***
 *
 * Monotone Minima and SMAWK
 * Row minima of an implicit n x m matrix f(i, j) whose minimum columns move right as the row index grows
 *
 * Complexity:
 *   - monotone_minima: O((n + m) log n) evaluations of f
 *   - smawk: O(n + m) evaluations of f
 *
 * monotone_minima(n, m, f): res[i] = the leftmost j minimizing f(i, j), for rows 0..n-1 and columns 0..m-1
 * smawk(n, m, f): the same res for a totally monotone f
 *
 * Notes:
 *   - Both require m >= 1, and the row minimum is f(i, res[i])
 *   - monotone_minima requires the leftmost minimum column to be non-decreasing in i
 *   - smawk requires f(i, k) < f(i, j) to imply f(i2, k) < f(i2, j) for all i < i2 and j < k (totally monotone)
 *   - Both hold for Monge f: f(i, j) + f(i2, k) <= f(i, k) + f(i2, j) for all i < i2 and j < k
 *   - Monge examples: g(b[j] - a[i]) for convex g and sorted a, b, plus terms in only i or only j, and sums
 *   - f may return any type with < and copy, and is called only with 0 <= i < n and 0 <= j < m
 *   - smawk calls f 1 to 5.5 (n + m) times, monotone_minima about n + m log2 n times
 *   - Monge f with many ties: f returning {f(i, j), -j} about halves smawk's calls, res is then the rightmost minimum
 *   - O(1) f at -O2, n = m = 10^6: monotone_minima 1.3-1.4x faster on (a - b)^2, smawk 1.2x faster on 7 |a - b| + c + d
 *   - O(1) f at -O2, n = 10^3, m = 10^6: smawk 2.1-2.9x faster on (a - b)^2, 1.07x slower on 7 |a - b| + c + d
 *   - f costing a log and two sqrt: smawk 1.3x faster at n = m = 10^6 and 2.3x at n = 10^3, m = 10^6
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template <typename F>
vector<int> monotone_minima(int n, int m, F f){
    assert(m >= 1);

    vector<int> res(n);
    auto solve = [&](auto&& self, int lo, int hi, int jlo, int jhi) -> void{
        if (lo > hi) return;

        int mid = (lo + hi) / 2, best = jlo;
        auto best_val = f(mid, jlo);
        for (int j = jlo + 1; j <= jhi; j++){
            auto val = f(mid, j);
            if (val < best_val) best = j, best_val = val;
        }
        res[mid] = best;

        self(self, lo, mid - 1, jlo, best);
        self(self, mid + 1, hi, best, jhi);
    };

    solve(solve, 0, n - 1, 0, m - 1);
    return res;
}

template <typename F>
vector<int> smawk(int n, int m, F f){
    assert(m >= 1);

    vector<int> res(n), rows(n), cols(m);
    iota(rows.begin(), rows.end(), 0);
    iota(cols.begin(), cols.end(), 0);
    auto solve = [&](auto&& self, const vector<int>& rows, const vector<int>& cols) -> void{
        if (rows.empty()) return;

        /// kept[s] loses or ties to kept[s - 1] in every row above rows[s], so at most rows.size() columns matter
        vector<int> kept;
        for (int c : cols){
            while (!kept.empty()){
                int r = rows[kept.size() - 1];
                if (!(f(r, c) < f(r, kept.back()))) break;
                kept.pop_back();
            }
            if (kept.size() < rows.size()) kept.push_back(c);
        }

        vector<int> odd;
        for (int i = 1; i < (int)rows.size(); i += 2) odd.push_back(rows[i]);
        self(self, odd, kept);

        /// Each even row's minimum lies between the minima of its odd neighbours, so k only moves right
        for (int i = 0, k = 0; i < (int)rows.size(); i += 2){
            int r = rows[i], last = i + 1 < (int)rows.size() ? res[rows[i + 1]] : kept.back();
            auto best_val = f(r, kept[k]);
            res[r] = kept[k];
            while (kept[k] != last){
                k++;
                auto val = f(r, kept[k]);
                if (val < best_val) res[r] = kept[k], best_val = val;
            }
        }
    };

    solve(solve, rows, cols);
    return res;
}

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

#define MAX 50010

const long long INF = 1e18;

int n, k, cnt[MAX];
long long lambda, S0[MAX], S1[MAX], dp[MAX];

long long cost(int i, int j){
    if (i == 0 && j == (n + 1)) return INF;
    if (i == 0) return (j * S0[j - 1]) - S1[j - 1];
    if (j == (n + 1)) return (S1[n] - S1[i]) - (i * (S0[n] - S0[i]));

    int m = (i + j) >> 1;
    long long left = (S1[m] - S1[i]) - (i * (S0[m] - S0[i]));
    long long right = (j * (S0[j - 1] - S0[m])) - (S1[j - 1] - S1[m]);
    return left + right;
}

long long value(int i, int j){
    return dp[i] + cost(i, j) + (j <= n ? lambda : 0);
}

void solve(int l, int r){
    if (l == r) return;

    int i, j, mid = (l + r) >> 1;
    solve(l, mid);

    vector<int> opt = smawk(r - mid, mid - l + 1, [&](int x, int y){ return value(l + y, mid + 1 + x); });
    for (j = mid + 1; j <= r; j++){
        i = l + opt[j - mid - 1];
        long long cur = value(i, j);
        if (cur < dp[j]) dp[j] = cur, cnt[j] = cnt[i] + (j <= n);
    }

    solve(mid + 1, r);
}

pair<long long, int> run(long long x){
    lambda = x;
    for (int i = 0; i <= (n + 1); i++) dp[i] = INF, cnt[i] = 0;

    dp[0] = 0;
    solve(0, n + 1);
    return {dp[n + 1], cnt[n + 1]};
}

int main(){
    int i, x;

    read(n, k);
    for (i = 1; i <= n; i++){
        read(x);
        S0[i] = S0[i - 1] + x;
        S1[i] = S1[i - 1] + (1LL * x * i);
    }

    write(aliens_trick(k, 0LL, S0[n] * n, run));
    return 0;
}
