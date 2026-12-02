/***
 *
 * Pisano Period
 * Period of the Fibonacci sequence modulo n, for 1 <= n <= 1.5 * 10^18
 *
 * Complexity:
 *   - constructor: O(L) to sieve up to L = 10^6
 *   - period(n): expected O(n^(1/4)) per Pollard rho split, O(log^2 n) Fibonacci doubling steps per prime factor of n
 *
 * PisanoPeriod pisano: sieves smallest prime factors up to 10^6, keep a single instance around
 * pisano.period(n): the pisano period of n, at most 6n
 *
 * Notes:
 *   - Fibonacci numbers mod m: fast_fibonacci.cpp
 *   - Requires __int128 (64-bit GCC or Clang)
 *   - Embeds checked copies of Montgomery and prm::is_prime from miller_rabin.cpp and PollardRho from pollard_rho.cpp
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

/// Montgomery form for a fixed odd modulus n, values are stored as x * 2^64 mod n, 8x faster than __int128 % n here
/// BEGIN COPY montgomery from code_library/number_theory/miller_rabin.cpp
struct Montgomery{
    unsigned long long n, inv, r2;

    Montgomery(unsigned long long n) : n(n), inv(1){
        for (int i = 0; i < 6; i++) inv *= 2 - n * inv;  /// each Newton step doubles the correct bits of n^-1 mod 2^64
        r2 = -n % n;
        r2 = (unsigned __int128)r2 * r2 % n;
    }

    unsigned long long reduce(unsigned __int128 x) const{
        unsigned long long q = (unsigned long long)x * inv, m = ((unsigned __int128)q * n) >> 64, h = x >> 64;
        return h >= m ? h - m : h + n - m;
    }

    unsigned long long mul(unsigned long long x, unsigned long long y) const{
        return reduce((unsigned __int128)x * y);
    }

    unsigned long long add(unsigned long long x, unsigned long long y) const{
        return (x += y) >= n ? x - n : x;
    }

    unsigned long long to_mont(unsigned long long x) const{
        return mul(x, r2);
    }

    unsigned long long pow(unsigned long long x, unsigned long long e) const{
        unsigned long long res = to_mont(1);
        for (; e; e >>= 1, x = mul(x, x)){
            if (e & 1) res = mul(res, x);
        }

        return res;
    }
};
/// END COPY montgomery

/// BEGIN COPY miller_rabin from code_library/number_theory/miller_rabin.cpp
namespace prm{
    /// Jaeschke 1993, deterministic below 4759123141
    const vector<int> BASES_32 = {2, 7, 61};
    /// Jim Sinclair 2011, deterministic below 2^64: https://miller-rabin.appspot.com/
    const vector<int> BASES_64 = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};

    struct SmallPrime{ unsigned long long p, inv, max_quotient; };

    /// Holds the bases 7 and 61, so is_witness never gets a base that n divides
    const vector<SmallPrime> SMALL_PRIMES = [](){
        vector<SmallPrime> res;
        for (unsigned long long p: {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79}){
            res.push_back({p, Montgomery(p).inv, ~0ULL / p});
        }

        return res;
    }();

    bool is_witness(int a, long long n, int s, const Montgomery& mont){
        unsigned long long one = mont.to_mont(1), minus_one = mont.to_mont(n - 1);
        unsigned long long x = mont.pow(mont.to_mont(a), (n - 1) >> s);

        if (x == one) return false;

        for (int i = 0; i < s; i++){
            if (x == minus_one) return false;
            x = mont.mul(x, x);
        }

        return true;
    }

    bool miller_rabin(long long n, const vector<int>& bases){
        if (n < 2 || (n & 1) == 0) return n == 2;

        /// p | n exactly when n * p^-1 mod 2^64 <= (2^64 - 1) / p, no division: 27% faster on random n below 2^63
        for (auto& [p, inv, max_quotient]: SMALL_PRIMES){
            if ((unsigned long long)n * inv <= max_quotient) return (unsigned long long)n == p;
        }

        int s = __builtin_ctzll(n - 1);
        Montgomery mont(n);
        for (auto a: bases){
            if (is_witness(a, n, s, mont)) return false;
        }

        return true;
    }

    bool is_prime(long long n){
        if (n < 4759123141LL) return miller_rabin(n, BASES_32);
        return miller_rabin(n, BASES_64);
    }
}
/// END COPY miller_rabin

/// BEGIN COPY pollard_rho from code_library/number_theory/pollard_rho.cpp
struct PollardRho{
    static constexpr int LIMIT = 1000001;
    vector<int> spf;
    mt19937_64 rng;

    PollardRho() : spf(LIMIT, 0), rng(20260105){
        vector<int> primes;
        for (int i = 2; i < LIMIT; i++){
            if (!spf[i]) spf[i] = i, primes.push_back(i);
            for (int p : primes){
                if (p > spf[i] || (long long)i * p >= LIMIT) break;
                spf[i * p] = p;
            }
        }
    }

    vector<long long> factorize(long long n){
        assert(n >= 1);
        vector<long long> res;
        collect(n, res);
        sort(res.begin(), res.end());
        return res;
    }

    void collect(long long n, vector<long long>& out){
        if (n < LIMIT){
            for (; n > 1; n /= spf[n]) out.push_back(spf[n]);
            return;
        }

        if (!(n & 1)){
            out.push_back(2);
            return collect(n >> 1, out);
        }

        if (prm::is_prime(n)){
            out.push_back(n);
            return;
        }

        long long d = split(n);
        collect(d, out);
        collect(n / d, out);
    }

    /// A nontrivial factor of an odd composite n
    long long split(long long n){
        const int BATCH = 128;
        Montgomery mont(n);
        auto next = [&](unsigned long long x, unsigned long long c){ return mont.add(mont.mul(x, x), c); };
        auto dist = [](unsigned long long x, unsigned long long y){ return x > y ? x - y : y - x; };

        while (true){
            unsigned long long c = rng() % (n - 1) + 1, y = rng() % n, x = y, ys = y, q = mont.to_mont(1), g = 1;

            for (long long r = 1; g == 1; r <<= 1){
                x = y;
                for (long long i = 0; i < r; i++) y = next(y, c);

                for (long long k = 0; k < r && g == 1; k += BATCH){
                    ys = y;
                    for (long long i = 0; i < BATCH && i < r - k; i++){
                        y = next(y, c);
                        q = mont.mul(q, dist(x, y));
                    }
                    g = gcd(q, (unsigned long long)n);  /// binary GCD in libstdc++: factorize 12-18% faster than __gcd
                }
            }

            if (g == (unsigned long long)n){  /// the batch overshot to a multiple of n, replay it one step at a time
                do{
                    ys = next(ys, c);
                    g = gcd(dist(x, ys), (unsigned long long)n);
                } while (g == 1);
            }

            if (g != (unsigned long long)n) return g;
        }
    }
};
/// END COPY pollard_rho

struct PisanoPeriod{
    PollardRho rho;

    long long period(long long n){
        auto primes = rho.factorize(n);

        /// pi(p^k) = pi(p) p^(k - 1), and factorize sorts, so each run of equal primes is one prime power
        long long res = 1;
        for (size_t i = 0; i < primes.size(); i++){
            long long cur = prime_period(primes[i]);
            while (i + 1 < primes.size() && primes[i + 1] == primes[i]) cur *= primes[i++];
            res = lcm(res, cur);
        }

        return res;
    }

    long long prime_period(long long p){
        if (p == 2) return 3;
        if (p == 5) return 20;

        int last_digit = p % 10;
        long long n = (last_digit == 1 || last_digit == 9) ? p - 1 : 2 * (p + 1);

        /// pi(p) divides n, strip one prime factor at a time (with multiplicity) while the rest is still a period
        long long d = n;
        for (auto q: rho.factorize(n)){
            if (fib(d / q, p) == make_pair(0LL, 1LL)) d /= q;
        }

        return d;
    }

    /// Montgomery, not __int128 %: 2000 period(n) calls at n <= 1.5 * 10^18 take 47-56 ms instead of 72-89 ms
    static void fib(unsigned long long& x, unsigned long long& y, long long n, const Montgomery& mont){
        if (!n) x = 0, y = mont.to_mont(1);
        else{
            unsigned long long a, b;
            fib(a, b, n >> 1, mont);
            unsigned long long z = mont.add(b, b) + mont.n - a;  /// below 2n, so a z < n 2^64 as mul needs for n < 2^63

            x = mont.mul(a, z);
            y = mont.add(mont.mul(a, a), mont.mul(b, b));

            if (n & 1){
                x = mont.add(x, y);
                swap(x, y);
            }
        }
    }

    static pair<long long, long long> fib(long long n, long long m){
        assert(m & 1);  /// Montgomery form needs an odd modulus
        Montgomery mont(m);
        unsigned long long x, y;
        fib(x, y, n, mont);
        return pair<long long, long long>(mont.reduce(x), mont.reduce(y));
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

const long long MOD = 10000000000000LL;

long long f;
PisanoPeriod pisano;

pair<long long, long long> fibonacci(long long n, long long m){
    if (!n) return make_pair(0LL, 1LL);

    pair<long long, long long> cur = fibonacci(n >> 1, m);
    long long a = cur.first, b = cur.second;
    long long x = (__int128)a * ((2 * b - a + m) % m) % m;
    long long y = ((__int128)a * a + (__int128)b * b) % m;

    if (n & 1) return make_pair(y, (x + y) % m);
    return make_pair(x, y);
}

vector<long long> extend(const vector<long long>& cur, long long mod, long long step){
    long long x, period = pisano.period(mod);
    vector<long long> res;

    for (long long c : cur){
        for (x = c; x < period; x += step){
            if (fibonacci(x, mod).first == f % mod) res.push_back(x);
        }
    }

    return res;
}

int main(){
    long long mod, step;

    read(f);
    vector<long long> cur(1, 0);
    for (mod = 10, step = 1; mod <= MOD; step = pisano.period(mod), mod *= 10) cur = extend(cur, mod, step);

    if (cur.empty()) write(-1);
    else write(*min_element(cur.begin(), cur.end()));
    return 0;
}
