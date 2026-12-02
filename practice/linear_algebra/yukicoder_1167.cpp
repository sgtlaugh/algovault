/***
 *
 * XOR Basis
 * Linear basis over GF(2) of 64-bit values: the span is the set of XORs of all subsets of inserted values
 *
 * Complexity:
 *   - XorBasis: O(64) per insert and query, O(64^2) for intersect, 520 bytes per instance
 *   - RangeXorBasis: O(BITS) per push and query, 12 BITS + 8 bytes per instance, 4 less for odd BITS
 *
 * XorBasis b: an empty basis, its span is {0}
 * b.insert(x): adds x, false if x was already in the span
 * b.contains(x): whether some subset XORs to x
 * b.count_less(x): the number of distinct span values below x
 * b.intersect(other): the basis of the intersection of both spans
 * b.kth(k): the k-th smallest distinct span value, 0-indexed, k < 2^rank, kth(0) = 0
 * b.max_xor(x = 0): the max of x ^ s over the span, the max subset XOR for x = 0
 * b.min_xor(x): the min of x ^ s over the span
 * b.rank: the number of nonzero basis vectors
 *
 * RangeXorBasis<BITS = 64> rb: an empty array, values below 2^BITS
 * rb.push(x): appends x as a[size()]
 * rb.contains(l, x): whether some subset of a[l..size() - 1] XORs to x, 0 <= l
 * rb.max_xor(l, x = 0): the max of x ^ s over the subset XORs s of a[l..size() - 1]
 * rb.rank(l): the rank of a[l..size() - 1], its span has 2^rank(l) values
 * rb.size(): the number of values pushed
 *
 * Notes:
 *   - Values are any unsigned 64-bit integers, including 2^64 - 1
 *   - XorBasis keeps basis[i] 0 or with leading bit i, and no other basis vector has bit i set
 *   - The span has 2^rank values, each the XOR of exactly 2^(n - rank) of the 2^n subsets of the n inserted values
 *   - RangeXorBasis answers any [l, r] offline with queries sorted by r, asking each once size() = r + 1
 *   - Online [l, r] queries keep a copy of rb after each push: 776 bytes each at BITS = 64, so narrow values pass BITS
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

using ull = unsigned long long;

struct XorBasis{
    ull basis[64] = {};
    int rank = 0;

    bool insert(ull x){
        for (int i = 63; i >= 0; i--){
            if (x >> i & 1) x ^= basis[i];
        }
        if (!x) return false;

        /// x now has no pivot bits, so clearing its leading bit from higher vectors keeps the form reduced
        int top = __lg(x);
        for (int i = top + 1; i < 64; i++){
            if (basis[i] >> top & 1) basis[i] ^= x;
        }

        basis[top] = x, rank++;
        return true;
    }

    bool contains(ull x) const{
        return min_xor(x) == 0;
    }

    ull count_less(ull x) const{
        ull res = 0, cur = 0;
        int below = rank;

        /// cur is the span value matching x on the bits above i, below counts the pivots under i
        for (int i = 63; i >= 0; i--){
            bool want = x >> i & 1, differ = (cur ^ x) >> i & 1;
            if (basis[i]){
                below--;
                if (want) res += 1ULL << below;
                if (differ) cur ^= basis[i];
            }
            else if (differ) return want ? res + (1ULL << below) : res;
        }

        return res;
    }

    XorBasis intersect(const XorBasis& other) const{
        XorBasis res;
        ull head[64] = {}, tail[64] = {};

        /// Rows are (u, u) for this basis and (v, 0) for the other; a row reduced to (0, w) has w in both spans
        auto add_row = [&](ull h, ull t){
            for (int i = 63; i >= 0; i--){
                if (!(h >> i & 1)) continue;
                if (!head[i]){
                    head[i] = h, tail[i] = t;
                    return;
                }
                h ^= head[i], t ^= tail[i];
            }
            res.insert(t);
        };

        for (ull u : basis){
            if (u) add_row(u, u);
        }
        for (ull v : other.basis){
            if (v) add_row(v, 0);
        }

        return res;
    }

    ull kth(ull k) const{
        assert(rank == 64 || (k >> rank) == 0);
        ull res = 0;
        for (int i = 0, j = 0; i < 64; i++){
            if (!basis[i]) continue;
            if (k >> j & 1) res ^= basis[i];
            j++;
        }

        return res;
    }

    ull max_xor(ull x = 0) const{
        for (int i = 63; i >= 0; i--) x = max(x, x ^ basis[i]);
        return x;
    }

    ull min_xor(ull x) const{
        for (int i = 63; i >= 0; i--) x = min(x, x ^ basis[i]);
        return x;
    }
};

template<int BITS = 64>
struct RangeXorBasis{
    ull basis[BITS] = {};
    int pos[BITS] = {}, count = 0;

    /// basis[i] is 0 or has leading bit i and lies in the span of a[pos[i]..], so suffix l uses those with pos[i] >= l
    void push(ull x){
        assert(x >> (BITS - 1) <= 1);  /// x < 2^BITS without a shift by 64
        int p = count++;
        for (int i = BITS - 1; i >= 0; i--){
            if (!(x >> i & 1)) continue;
            if (!basis[i]){
                basis[i] = x, pos[i] = p;
                return;
            }

            /// The newer vector stays, the older one moves down, so every suffix keeps a basis of its own span
            if (pos[i] < p) swap(basis[i], x), swap(pos[i], p);
            x ^= basis[i];
        }
    }

    bool contains(int l, ull x) const{
        for (int i = BITS - 1; i >= 0; i--){
            if (!(x >> i & 1)) continue;
            if (!basis[i] || pos[i] < l) return false;
            x ^= basis[i];
        }

        return x == 0;
    }

    ull max_xor(int l, ull x = 0) const{
        for (int i = BITS - 1; i >= 0; i--){
            if (basis[i] && pos[i] >= l) x = max(x, x ^ basis[i]);
        }

        return x;
    }

    int rank(int l) const{
        int res = 0;
        for (int i = 0; i < BITS; i++) res += basis[i] && pos[i] >= l;
        return res;
    }

    int size() const{
        return count;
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

#define MAX 10010
#define MAXQ 120010

const long long MOD = 1000000007;

int n, q, k, l[MAXQ], r[MAXQ], id[MAXQ];
pair<int, int> order[MAXQ];
ull ar[MAX];
long long pw[MAX], res[MAX];

int main(){
    int i, j, m, prev, cur;

    read(n, q);
    for (i = 0; i < n; i++) read(ar[i]);

    pw[0] = 1;
    for (i = 1; i <= n; i++) pw[i] = pw[i - 1] * 2 % MOD;

    for (i = 0; i < q; i++){
        read(m);
        prev = 0;
        for (j = 0; j <= m; j++){
            if (j < m) read(cur);
            else cur = n;
            l[k] = prev, r[k] = cur - 1, id[k] = i, order[k] = {r[k], k};
            k++, prev = cur;
        }
        res[i] = 1;
    }

    sort(order, order + k);

    RangeXorBasis<32> rb;
    for (i = 0, j = 0; i < k; i++){
        int c = order[i].second;
        while (j <= r[c]) rb.push(ar[j++]);
        res[id[c]] = res[id[c]] * pw[r[c] - l[c] + 1 - rb.rank(l[c])] % MOD;
    }

    for (i = 0; i < q; i++) write(res[i]);
    return 0;
}
