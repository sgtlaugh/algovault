/***
 *
 * Fast Sieve
 * Optimized Sieve of Eratosthenes for every prime up to 2^31 - 1
 *
 * Complexity: O(n log log n) time, about 550 MB virtual and 460 MB resident memory at n = 2^31 - 1
 *
 * FastSieve sieve(n): sieves all numbers from 1 to n <= 2^31 - 1
 * sieve.primes: the primes up to n in ascending order
 *
 * Notes:
 *   - Every prime below 2^31 in under 1 s on a 4.00 GHz Core i7 at -O2, 1500 ms on Codeforces with GNU G++ 17
 *   - Memory is 4 bytes per prime plus 49 MB of masks once n >= 2^20, under 1 MB more below that
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct FastSieve{
    static constexpr uint32_t block_size = 1048576;

    uint32_t n, small_count = 0;
    vector<uint32_t> primes, squares, small_primes;
    /// mask[((t - 6) * 62 + x) * 8192 + k]: word k of small_primes[t]'s multiples in a block at offset x, 6 <= t <= 17
    vector<uint64_t> wheel, is_composite, mask;

    /// Only blocks after the first read the masks, so n < block_size skips their 49 MB and 34 ms
    FastSieve(uint32_t n) : n(n), squares(65536), small_primes(65536), wheel(15015), is_composite(block_size >> 7), mask(n >= block_size ? 12 * 62 * (block_size >> 7) : 0){
        assert(n <= 2147483647u);
        small_sieve();

        for (uint32_t i = 1; i <= 5; i++){
            for (uint32_t j = i + (i > 3); j < 960960; j += small_primes[i]){
                setbit(wheel.data(), j);
            }
        }

        for (uint32_t i = 6; i <= 17 && !mask.empty(); i++){
            for (uint32_t j = 0; j < small_primes[i]; j++){
                for (uint32_t k = j; k < (block_size >> 1); k += small_primes[i]){
                    setbit(&mask[((i - 6) * 62 + j) * (block_size >> 7)], k);
                }
            }
        }

        if (n < 2) return;
        primes.reserve(1.25506 * n / log(n) + 1);  /// pi(x) < 1.25506 x / ln x for x > 1, Rosser and Schoenfeld
        primes.push_back(2);
        for (uint32_t i = 0; i <= n; i += block_size){
            process_block(i);
            populate_primes(i);
        }
    }

    void small_sieve(){
        for (uint32_t i = 2; i * i < 65536; i++){
            for (uint32_t j = i * i; j < 65536 && !small_primes[i]; j += i){
                small_primes[j] = 1;
            }
        }

        for (uint32_t i = 2; i < 65536; i++){
            if (!small_primes[i]) small_primes[small_count] = i, squares[small_count++] = i * i;
        }
    }

    static void setbit(uint64_t* ar, uint32_t bit){
        ar[bit >> 6] |= (1ULL << (bit & 63));
    }

    void process_block(uint32_t i){
        uint32_t j, k, l, d, m, x, lim = i + block_size, idx = i % 15015, chunk = 0;
        uint64_t* bits = is_composite.data();

        idx = (idx + ((idx * 105) & 127) * 15015) >> 7;
        for (j = 0; (j << 7) < block_size; j += chunk, idx = 0){
            chunk = min(15015 - idx, (block_size >> 7) - j);
            memcpy(bits + j, wheel.data() + idx, sizeof(uint64_t) * chunk);
        }
        if (!i) bits[0] = (bits[0] | 1) & ~110;

        l = block_size >> 1, m = block_size >> 7;
        for (j = 6; j < 18 && i; j++){
            const uint64_t* pre = &mask[((j - 6) * 62 + get_idx(i, j)) * m];
            for (k = 0; k < m; k++){
                bits[k] |= pre[k];
            }
        }

        for (j = (i == 0) ? 6 : 18; j < small_count && squares[j] < lim; j++){
            for (x = get_idx(i, j), d = small_primes[j]; x < l; x += d){
                setbit(bits, x);
            }
        }
    }

    uint32_t get_idx(uint32_t i, uint32_t j) const{
        if (squares[j] > i) return (squares[j] - i) >> 1;
        uint32_t x = small_primes[j] - i % small_primes[j];
        if ((x & 1) ^ 1) x += small_primes[j];
        return x >> 1;
    }

    /// Stops at the word holding n and trims past it, a per prime p <= n check measured 4% slower at n = 2^31 - 1
    void populate_primes(uint32_t i){
        const uint64_t* bits = is_composite.data();
        uint32_t words = min<uint64_t>(block_size, (uint64_t)n - i + 128) >> 7;

        for (uint32_t j = 0; j < words; j++){
            uint64_t x = ~bits[j];
            while (x){
                primes.push_back(i + (j << 7) + (__builtin_ctzll(x) << 1) + 1);
                x ^= (-x & x);
            }
        }
        while (primes.back() > n) primes.pop_back();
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

int main(){
    int i;

    FastSieve sieve(999999999);
    for (i = 0; i < (int)sieve.primes.size(); i += 500) write(sieve.primes[i]);
    return 0;
}
