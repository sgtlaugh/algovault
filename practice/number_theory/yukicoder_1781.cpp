/***
 *
 * Min_25 Sieve
 * Prefix sum f(1) + ... + f(n) mod m of a multiplicative f, from f(p) as a polynomial in p and f on prime powers
 *
 * Complexity: O(deg n^(3/4) / log n) time, O(sqrt(n) deg) memory, where deg = poly.size()
 *
 * Min25Sieve sieve(n, mod, poly): 1 <= n <= 1e11, 1 <= mod <= 2^32 (any modulus, prime or not)
 *     poly[k] is the coefficient of p^k in f(p) for primes p, coefficients may be negative
 * sieve.sum(f): f(1) + ... + f(n) mod m, where f(p, e, pe) returns f(p^e) for a prime p, e >= 1 and pe = p^e <= n
 *     f must agree with poly at e = 1, its result may be negative, it is reduced mod m
 *     sum can be called with several f sharing the same f(p)
 *
 * Notes:
 *   - The recursive phase is O(n^(1 - eps)) in theory but runs at the bound above for n <= 1e11
 *   - About 0.4 s at n = 1e10 (0.6 s with a cubic f(p)) and 1.6 s at n = 1e11, at -O2
 *   - Euler phi, Mobius mu and the divisor count:
 *         Min25Sieve(n, mod, {-1, 1}).sum([](long long p, int, long long pe){ return pe / p * (p - 1); })
 *         Min25Sieve(n, mod, {-1}).sum([](long long, int e, long long){ return e == 1 ? -1 : 0; })
 *         Min25Sieve(n, mod, {2}).sum([](long long, int e, long long){ return e + 1; })
 *   - Faster for a single job: fast_prime_counting.cpp counts primes, du_sieve.cpp sums phi or mu
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct Min25Sieve{
    long long n;
    int r, cnt;
    uint64_t mod, inv;
    vector<int> primes;
    vector<long long> vals;                     /// every distinct n / i, descending: n / 1, ..., r, r - 1, ..., 1
    vector<uint64_t> prime_sum, prime_prefix;   /// sum of f(p) over primes p <= vals[i], over the first j primes

    Min25Sieve(long long n, uint64_t mod, const vector<long long>& poly) : n(n), mod(mod){
        assert(n >= 1 && 1 <= mod && mod <= (1ULL << 32));
        inv = UINT64_MAX / mod;
        r = sqrtl((long double)n);
        while ((long long)r * r > n) r--;
        while ((long long)(r + 1) * (r + 1) <= n) r++;

        vector<char> composite(r + 1, 0);
        for (int p = 2; p <= r; p++){
            if (composite[p]) continue;
            primes.push_back(p);
            for (long long j = (long long)p * p; j <= r; j += p) composite[j] = 1;
        }

        for (long long i = 1; i <= n; i = n / (n / i) + 1) vals.push_back(n / i);
        cnt = vals.size();
        int deg = poly.size(), pc = primes.size(), large = cnt - r;

        /// surj[k][j] = j! S(k, j), the number of maps from k items onto j items
        vector<vector<uint64_t>> surj(deg, vector<uint64_t>(deg, 0));
        for (int k = 0; k < deg; k++){
            surj[k][0] = k == 0 ? 1 % mod : 0;
            for (int j = 1; j <= k; j++) surj[k][j] = mul(j % mod, add(surj[k - 1][j - 1], surj[k - 1][j]));
        }

        vector<uint64_t> coef(deg), g(cnt * deg), pref((pc + 1) * deg, 0), pw(pc * deg);
        for (int k = 0; k < deg; k++) coef[k] = reduce(poly[k]);
        for (int i = 0; i < cnt; i++) power_sums(vals[i], surj, g.data() + i * deg);
        for (int i = 0; i < pc; i++){
            uint64_t pk = 1 % mod;
            for (int k = 0; k < deg; k++){
                pw[i * deg + k] = pk;
                pref[(i + 1) * deg + k] = add(pref[i * deg + k], pk);
                pk = mul(pk, primes[i] % mod);
            }
        }

        /// n / d in double is exact for n < 2^53 and made the loop below 30% faster than 64-bit division at n = 1e11
        double nd = n;

        /// Sifts g[j][k] from the sum of x^k over 2 <= x <= vals[j] down to the sum over primes, one p at a time
        for (int i = 0; i < pc; i++){
            int p = primes[i];
            for (int j = 0; j < cnt && (long long)p * p <= vals[j]; j++){
                long long d = (long long)(j + 1) * p;
                /// Large vals[j] / p is vals[d - 1], small ones stay int: 64-bit division is slower on older judges
                int to = j >= large ? cnt - (cnt - j) / p : d <= large ? d - 1 : cnt - (long long)(nd / d);
                for (int k = 0; k < deg; k++){
                    uint64_t diff = sub(g[to * deg + k], pref[i * deg + k]);
                    g[j * deg + k] = sub(g[j * deg + k], k ? mul(pw[i * deg + k], diff) : diff);
                }
            }
        }

        prime_sum.assign(cnt, 0), prime_prefix.assign(pc + 1, 0);
        for (int i = 0; i < cnt; i++){
            for (int k = 0; k < deg; k++) prime_sum[i] = add(prime_sum[i], mul(coef[k], g[i * deg + k]));
        }
        for (int i = 0; i <= pc; i++){
            for (int k = 0; k < deg; k++) prime_prefix[i] = add(prime_prefix[i], mul(coef[k], pref[i * deg + k]));
        }
    }

    template <typename F>
    uint64_t sum(F f) const{
        return add(rec(n, 0, f), 1 % mod);
    }

    uint64_t mul(uint64_t a, uint64_t b) const{
        return fold(a * b);
    }

    /// Barrett reduction of any 64-bit x, inv = floor((2^64 - 1) / m) leaves the quotient estimate at most 1 short
    uint64_t fold(uint64_t x) const{
        uint64_t res = x - (uint64_t)((unsigned __int128)x * inv >> 64) * mod;
        return res >= mod ? res - mod : res;
    }

    uint64_t add(uint64_t a, uint64_t b) const{
        return a + b >= mod ? a + b - mod : a + b;
    }

    uint64_t reduce(long long x) const{
        return x >= 0 ? fold(x) : sub(0, fold(-(uint64_t)x));
    }

    uint64_t sub(uint64_t a, uint64_t b) const{
        return a >= b ? a - b : a + mod - b;
    }

    /// out[k] = sum of x^k over 2 <= x <= v via surj[k][j] C(v + 1, j + 1), each binomial exact so m need not be prime
    void power_sums(long long v, const vector<vector<uint64_t>>& surj, uint64_t* out) const{
        int deg = surj.size();
        vector<long long> num;
        vector<uint64_t> binom(deg, 0);

        for (int j = 0; j < deg && j <= v; j++){
            num.push_back(v + 1 - j);
            for (int x = j + 1, q = 2; x > 1; q++){
                for (; x % q == 0; x /= q){
                    for (auto& y : num) if (y % q == 0){ y /= q; break; }
                }
            }

            binom[j] = 1 % mod;
            for (long long y : num) binom[j] = mul(binom[j], fold(y));
        }

        for (int k = 0; k < deg; k++){
            uint64_t total = 0;
            for (int j = 0; j <= k; j++) total = add(total, mul(surj[k][j], binom[j]));
            out[k] = sub(total, (1 + (k == 0)) % mod);
        }
    }

    /// sum of f(x) over 2 <= x <= v with smallest prime factor >= primes[j], requires v >= primes[j - 1]
    template <typename F>
    uint64_t rec(long long v, int j, F& f) const{
        uint64_t res = sub(prime_sum[index(v)], prime_prefix[j]);

        for (int i = j; i < (int)primes.size() && (long long)primes[i] * primes[i] <= v; i++){
            long long p = primes[i];
            int e = 1;
            uint64_t f_pe = reduce(f(p, 1, p));
            /// f(p^(e + 1)) carries over as the next f(p^e): one f call per power made rec 14% faster at n = 1e11
            for (long long pe = p; pe <= v / p; pe *= p, e++){
                uint64_t f_next = reduce(f(p, e + 1, pe * p));
                res = add(res, add(mul(f_pe, rec(v / pe, i + 1, f)), f_next));
                f_pe = f_next;
            }
        }

        return res;
    }

    int index(long long v) const{
        return v <= r ? cnt - v : n / v - 1;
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

const long long MOD = 998244353;

long long pw[40];

long long expo(long long x, long long k){
    long long res = 1;

    x %= MOD;
    while (k){
        if (k & 1) res = res * x % MOD;
        x = x * x % MOD;
        k >>= 1;
    }

    return res;
}

long long f(long long, int e, long long){
    return pw[e + 1];
}

int main(){
    int i;
    long long n, m;

    read(n, m);
    for (i = 0; i < 40; i++) pw[i] = expo(i, n);

    Min25Sieve sieve(m, MOD, {pw[2]});
    write(sieve.sum(f));
    return 0;
}
