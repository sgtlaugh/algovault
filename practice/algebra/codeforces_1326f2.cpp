/***
 *
 * Subset Convolution and SOS DP
 * Sums over all subsets or supersets of each bitmask and their inverses, exact or modulo mod, and subset convolution
 *
 * Complexity:
 *   - transforms: O(2^n n) time, in place
 *   - subset_convolution: O(2^n n^2) time, 2 * 2^n * (n + 1) ints of memory, 176 MB at n = 20
 *
 * subset_zeta(f, mod = 0): replaces f[S] with the sum of f[T] over every T subset of S, the SOS DP
 * subset_mobius(f, mod = 0): undoes subset_zeta
 * superset_zeta(f, mod = 0): replaces f[S] with the sum of f[T] over every T superset of S
 * superset_mobius(f, mod = 0): undoes superset_zeta
 * subset_convolution(a, b, mod): returns c with c[S] the sum of a[T] * b[S \ T] over every T subset of S, a and b the same size, 1 <= mod < 2^31
 *
 * Every array has a size 2^n with n >= 0, index S is the set of bits on in S, values are vector<int> or vector<long long>
 * mod = 0 is exact and needs the sum of |f[S]| to fit the element type
 * mod >= 1 reduces any input, negatives included, gives results in [0, mod) and must fit the element type
 * Nothing is divided, so mod need not be prime
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

long long sos_reduce_mod(long long x, long long mod){
    x %= mod;
    return x < 0 ? x + mod : x;
}

/// Entry (S, k) lives at f[S * width + k], so one pass transforms all width ranked arrays of subset_convolution
template<typename T>
void sos_transform(vector<T>& f, int width, long long mod, bool superset, bool inverse){
    using U = make_unsigned_t<T>;  /// operands lie in [0, mod), so a wrapped sum or difference is undone by one min
    const U umod = mod;
    int size = f.size() / width;
    assert(size > 0 && (size & (size - 1)) == 0 && mod >= 0);

    /// Masks start..start + bit - 1 lack bit and are contiguous, so their entries pair with the next bit * width entries
    for (int bit = 1; bit < size; bit <<= 1){
        int len = bit * width;
        for (int start = 0; start < size; start += 2 * bit){
            T* without_bit = &f[start * width];
            T* to = superset ? without_bit : without_bit + len;
            const T* from = superset ? without_bit + len : without_bit;

            if (!mod){
                if (inverse) for (int i = 0; i < len; i++) to[i] -= from[i];
                else for (int i = 0; i < len; i++) to[i] += from[i];
            }
            else if (inverse){
                for (int i = 0; i < len; i++){
                    U diff = (U)to[i] - (U)from[i];
                    to[i] = min(diff, diff + umod);
                }
            }
            else{
                for (int i = 0; i < len; i++){
                    U sum = (U)to[i] + (U)from[i];
                    to[i] = min(sum, sum - umod);
                }
            }
        }
    }
}

template<typename T>
void sos_reduce_and_transform(vector<T>& f, long long mod, bool superset, bool inverse){
    if (mod) for (auto& x : f) x = sos_reduce_mod(x, mod);
    sos_transform(f, 1, mod, superset, inverse);
}

template<typename T = long long>
void subset_zeta(vector<T>& f, long long mod = 0){
    sos_reduce_and_transform(f, mod, false, false);
}

template<typename T = long long>
void subset_mobius(vector<T>& f, long long mod = 0){
    sos_reduce_and_transform(f, mod, false, true);
}

template<typename T = long long>
void superset_zeta(vector<T>& f, long long mod = 0){
    sos_reduce_and_transform(f, mod, true, false);
}

template<typename T = long long>
void superset_mobius(vector<T>& f, long long mod = 0){
    sos_reduce_and_transform(f, mod, true, true);
}

template<typename T = long long>
vector<T> subset_convolution(const vector<T>& a, const vector<T>& b, long long mod){
    int size = a.size();
    assert(size > 0 && (size & (size - 1)) == 0 && b.size() == a.size() && mod >= 1 && mod <= INT_MAX);

    int n = __builtin_ctz(size), width = n + 1;
    vector<int> fa(size * width), fb(size * width);
    for (int mask = 0; mask < size; mask++){
        fa[mask * width + __builtin_popcount(mask)] = sos_reduce_mod(a[mask], mod);
        fb[mask * width + __builtin_popcount(mask)] = sos_reduce_mod(b[mask], mod);
    }

    sos_transform(fa, width, mod, false, false);
    sos_transform(fb, width, mod, false, false);

    /// Rank k only reads ranks <= k, so going down from n lets the product overwrite fa in place
    /// Ranks above popcount(mask) are still zero after the zeta transform, so the terms using them are skipped
    const unsigned long long square = (unsigned long long)mod * mod;
    for (int mask = 0; mask < size; mask++){
        int* x = &fa[mask * width];
        const int* y = &fb[mask * width];
        int bits = __builtin_popcount(mask);
        for (int k = n; k >= 0; k--){
            unsigned long long sum = 0;
            for (int i = max(0, k - bits); i <= min(k, bits); i++){
                sum += (unsigned long long)x[i] * y[k - i];
                sum = min(sum, sum - square);
            }
            x[k] = sum % mod;
        }
    }

    sos_transform(fa, width, mod, false, true);

    vector<T> c(size);
    for (int mask = 0; mask < size; mask++) c[mask] = fa[mask * width + __builtin_popcount(mask)];
    return c;
}

/***
 *
 * Fast I/O
 * Buffered stdin and stdout through fread and fwrite, about 8x faster than scanf for integers and strings
 *
 * Complexity: O(1) amortized per character, one fread or fwrite call per 8192 bytes
 *
 * fio::read(a, b, ...): reads whitespace separated values into a, b, ... and returns how many it read before the input ended
 * read accepts integers of any width including __int128, float, double, long double, strings, chars and vectors of these
 * fio::read_line(s): reads one line into s without its newline or a trailing \r, false only at the end of input
 * fio::write(a, b, ...): writes a, b, ... separated by single spaces and ends the line, a vector argument on its own line
 * write accepts integers, strings, chars, vectors of these and fio::fixed values
 * fio::fixed(x, digits): a floating x printed with exactly digits digits after the point, rounded like printf("%.*f")
 * fio::flush(): writes the pending output now, which also happens at normal exit
 *
 * Once fio handles a stream, use nothing else on it: scanf, printf, cin or cout would reorder the input or output
 * A char reads one non-space character
 * A vector reads exactly its current size, so read a length first: read(n); a.resize(n); read(a);
 * Writing a float without fixed() does not compile, so its precision is always chosen
 * Floats print at printf's speed, since the formatting itself dominates; a floating token keeps its first 127 characters
 * Output is lost on abnormal termination such as abort() or _exit()
 *
***/

#include <bits/stdtr1c++.h>

using namespace std;

/// Global buffers on purpose: stdin and stdout are one stream each per process, so a second reader instance
/// would split the input between two buffers and a second writer would reorder the output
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

    /// Integers: takes every type the plain overloads below miss, so __int128 needs no is_integral specialization, which breaks C++20
    template <typename T>
    bool read_one(T &x){
        int c = ' ', neg = 0;
        while (c != '-' && !isdigit(c) && c != EOF) c = read_char();
        if (c == '-') neg = 1, c = read_char();
        if (c == EOF) return false;

        /// Accumulate as negative so that the minimum value (e.g. INT_MIN) does not overflow
        for (x = 0; isdigit(c); c = read_char()){
            x = x * 10 - (c - '0');
        }
        if (!neg) x = -x;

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

    /// Returns false only at the end of input, a last line without a trailing newline is still returned
    bool read_line(string &s){
        s.clear();
        int c = read_char();
        if (c == EOF) return false;

        for (; c != '\n' && c != EOF; c = read_char()) s.push_back(c);
        if (!s.empty() && s.back() == '\r') s.pop_back();  /// CRLF line endings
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

    void flush(){
        fwrite(outbuf, 1, outptr, stdout);
        outptr = 0;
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

    Fixed fixed(long double value, int digits){
        return {value, digits};
    }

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
}

using namespace fio;

#define MAXN 18

int n, adj[MAXN];
long long dp[1 << MAXN][MAXN];
vector<unsigned long long> paths[MAXN + 1], cur[MAXN + 1];
map<vector<int>, long long> mp;
vector<int> parts;

void dfs(int rem, int low, int depth){
    int i, len;

    if (!rem){
        unsigned long long res = 0;
        for (i = 0; i < (1 << n); i++){
            if ((n - __builtin_popcount(i)) & 1) res -= cur[depth][i];
            else res += cur[depth][i];
        }
        mp[parts] = res;
        return;
    }

    for (len = low; len <= rem; len++){
        if (rem - len && (rem - len) < len) continue;
        for (i = 0; i < (1 << n); i++) cur[depth + 1][i] = cur[depth][i] * paths[len][i];
        parts.push_back(len);
        dfs(rem - len, len, depth + 1);
        parts.pop_back();
    }
}

int main(){
    int i, j, mask, v, u, len;
    string s;

    read(n);
    for (i = 0; i < n; i++){
        read(s);
        for (j = 0; j < n; j++){
            if (s[j] == '1') adj[i] |= (1 << j);
        }
    }

    for (v = 0; v < n; v++) dp[1 << v][v] = 1;
    for (mask = 1; mask < (1 << n); mask++){
        for (v = 0; v < n; v++){
            if (!dp[mask][v]) continue;
            int rest = adj[v] & ~mask;
            for (u = 0; u < n; u++){
                if (rest >> u & 1) dp[mask | (1 << u)][u] += dp[mask][v];
            }
        }
    }

    for (len = 0; len <= n; len++) paths[len].assign(1 << n, 0), cur[len].assign(1 << n, 0);
    for (mask = 1; mask < (1 << n); mask++){
        for (v = 0; v < n; v++) paths[__builtin_popcount(mask)][mask] += dp[mask][v];
    }
    for (len = 1; len <= n; len++) subset_zeta(paths[len]);

    for (i = 0; i < (1 << n); i++) cur[0][i] = 1;
    dfs(n, 1, 0);

    vector<long long> res(1 << (n - 1));
    for (mask = 0; mask < (1 << (n - 1)); mask++){
        vector<int> blocks;
        for (i = 0, len = 1; i < (n - 1); i++){
            if (mask >> i & 1) len++;
            else blocks.push_back(len), len = 1;
        }
        blocks.push_back(len);
        sort(blocks.begin(), blocks.end());
        res[mask] = mp[blocks];
    }

    superset_mobius(res);
    write(res);
    return 0;
}
