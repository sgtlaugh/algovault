/***
 *
 * Dinkelbach Fractional Programming
 * Largest or smallest ratio a(x) / b(x) over a set of choices x, given an oracle that maximizes q a(x) - p b(x)
 *
 * Complexity: O(log(n M)) calls of best when a(x) and b(x) are sums of n integers of absolute value at most M
 *
 * max_ratio(best, a, b): the (a(x), b(x)) of an x maximizing a(x) / b(x), from any start a / b <= the maximum, b > 0
 * min_ratio(best, a, b): the (a(x), b(x)) of an x minimizing a(x) / b(x), from any start a / b >= the minimum, b > 0
 *
 * Notes:
 *   - best(p, q) returns (a(x), b(x)) with b(x) > 0 for an x maximizing q a(x) - p b(x), for min_ratio minimizing it
 *   - T is long long for exact answers or double, and best returns exactly pair<T, T>
 *   - long long: the template compares in __int128, best must keep q a(x) - p b(x) from overflowing itself
 *   - best may return any x with q a(x) - p b(x) > 0 (< 0 for min_ratio) when one exists: still exact, but slower
 *   - An oracle that gives only the value max(q a(x) - p b(x)): binary search p / q on its sign instead
 *   - With a feasible start the answer is always some x's (a(x), b(x)), otherwise it can be the start itself
 *   - Dinkelbach, On Nonlinear Fractional Programming, Management Science 13(7), 1967
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template<typename T, typename F>
pair<T, T> max_ratio(F best, T a, T b){
    /// A literal start like (0, 1) would deduce T = int and silently truncate the oracle's sums
    static_assert(is_same<decltype(best(a, b)), pair<T, T>>::value, "best must return pair<T, T>");
    using W = typename conditional<is_integral<T>::value, __int128, T>::type;
    assert(b > 0);

    while (true){
        T na, nb;
        tie(na, nb) = best(a, b);
        assert(nb > 0);
        /// No eps: stopping once the ratio fails to strictly increase also ends the loop when doubles round
        if ((W)na * b <= (W)a * nb) return {a, b};
        a = na, b = nb;
    }
}

template<typename T, typename F>
pair<T, T> min_ratio(F best, T a, T b){
    auto negated = [&](T p, T q){
        auto res = best(-p, q);
        res.first = -res.first;
        return res;
    };
    T na, nb;
    tie(na, nb) = max_ratio(negated, -a, b);

    return {-na, nb};
}

/***
 *
 * Gambler's Ruin
 * Probability that the first player goes broke in a game of one-coin bets
 *
 * Complexity: O(1)
 *
 * gamblers_ruin(n1, n2, p): chance a player with n1 coins loses them all to one with n2, winning each bet with chance p
 *
 * Notes:
 *   - Each bet moves one coin from loser to winner, and the game ends when either player has no coins
 *   - Needs 0 <= n1, n2 <= INT_MAX, n1 + n2 > 0 and 0 <= p <= 1
 *   - Relative error below 1e-15 for any such input, p near 0.5 included, results under 1e-4900 underflow to 0
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

long double gamblers_ruin(int n1, int n2, long double p){
    assert(0 <= p && p <= 1 && n1 >= 0 && n2 >= 0 && (n1 > 0 || n2 > 0));
    long double q = 1 - p, d = 2 * (p - 0.5L);  /// d = p - q, computed exactly
    if (n1 == 0) return 1;
    if (n2 == 0) return 0;
    if (d == 0) return (long double)n2 / ((long double)n1 + n2);

    /// 1 - ratio^k = -expm1l(k L) avoids cancellation for a ratio near 1, where log1pl beats logl for L = log(ratio)
    if (p < q){
        long double r = p / q, L = r < 0.5 ? logl(r) : log1pl(d / q);
        return expm1l(n2 * L) / expm1l(((long double)n1 + n2) * L);
    }

    long double s = q / p, L = s < 0.5 ? logl(s) : log1pl(-d / p);
    return expl(n1 * L) * expm1l(n2 * L) / expm1l(((long double)n1 + n2) * L);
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
 *   - A char reads one non-space character
 *   - A number or string read eats the byte after it: read_line next gets the next line after "9\n", "" after "9\r\n"
 *   - A text line after a number line, under any line ending: read_line(s), k = stoi(s), then read_line(text)
 *   - A loop over read_char() parses characters 2-3x faster than read(char) and about 4x faster than read(string)
 *   - A vector reads exactly its current size, so read a length first: read(n); a.resize(n); read(a);
 *   - read(u, ar[u], d) binds ar[u] before u is read, so read an index on its own first: read(u); read(ar[u], d);
 *   - Writing a float without fixed() does not compile, so its precision is always chosen
 *   - fixed() is about 8x faster than printf while |x| * 10^digits < 2^52 and digits <= 18, as fast as printf otherwise
 *   - A floating token read keeps its first 127 characters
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

    /// Digits m <= 2^53 times or over an exact 10^k, k <= 22, round once as strtod: 2-3x faster, 6% slower at 17 digits
    bool read_one(double &x){
        if (!read_token()) return false;

        static const double p10[] = {1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11,
                                     1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};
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

        /// x87 arithmetic (FLT_EVAL_METHOD != 0) rounds twice, so it always takes strtod
        if (*s || !digits || digits > 19 || m > 1ULL << 53 || e < -22 || e > 22 || FLT_EVAL_METHOD){
            x = strtod(tmpbuf, nullptr);
            return true;
        }

        double v = e < 0 ? m / p10[-e] : m * p10[e];
        x = *tmpbuf == '-' ? -v : v;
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

int n, w, l;
double rock[MAX], paper[MAX], scissor[MAX], win[2][2 * MAX], lose[2][2 * MAX], val[2][2 * MAX];

pair<double, double> best(double p, double q){
    int i, d, c, u, v, k;

    u = n & 1;
    for (d = -n; d <= n; d++){
        win[u][d + MAX] = d > 0, lose[u][d + MAX] = d < 0;
        val[u][d + MAX] = q * win[u][d + MAX] - p * lose[u][d + MAX];
    }

    for (i = n - 1; i >= 0; i--){
        u = i & 1, v = u ^ 1;
        double gain[3] = {scissor[i], rock[i], paper[i]}, loss[3] = {paper[i], scissor[i], rock[i]};
        for (d = -i; d <= i; d++){
            k = 0;
            double top = 0;
            for (c = 0; c < 3; c++){
                double cur = gain[c] * val[v][d + 1 + MAX] + loss[c] * val[v][d - 1 + MAX];
                cur += (1 - gain[c] - loss[c]) * val[v][d + MAX];
                if (c == 0 || cur > top) top = cur, k = c;
            }

            double tie = 1 - gain[k] - loss[k];
            win[u][d + MAX] = gain[k] * win[v][d + 1 + MAX] + loss[k] * win[v][d - 1 + MAX] + tie * win[v][d + MAX];
            lose[u][d + MAX] = gain[k] * lose[v][d + 1 + MAX] + loss[k] * lose[v][d - 1 + MAX] + tie * lose[v][d + MAX];
            val[u][d + MAX] = top;
        }
    }

    return {win[0][MAX], max(lose[0][MAX], 1e-300)};
}

int main(){
    int i;
    char buf[64];

    while (read(n, w, l) == 3 && (n || w || l)){
        for (i = 0; i < n; i++){
            read(rock[i], paper[i], scissor[i]);
            rock[i] /= 100, paper[i] /= 100, scissor[i] /= 100;
        }

        pair<double, double> start = best(0, 1);
        pair<double, double> res = max_ratio(best, start.first, start.second);
        double p = res.first / (res.first + res.second);

        snprintf(buf, sizeof(buf), "%.3Lf%%", (1 - gamblers_ruin(l, w, p)) * 100);
        write(string(buf));
    }

    return 0;
}
