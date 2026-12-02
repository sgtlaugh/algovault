/***
 *
 * Trie and Binary Trie
 * Prefix tree that counts inserted words by prefix, and binary tries for xor queries over a multiset or an array range
 *
 * Complexity:
 *   - Trie: O(|s|) per operation, O(L SIGMA) memory for L inserted characters in total
 *   - BinaryTrie: O(BITS) per operation, O(v BITS) memory for v distinct inserted values
 *   - PersistentBinaryTrie: O(BITS) per operation, BITS + 1 nodes of 12 bytes per push, 186 MB at BITS = 30, n = 5e5
 *
 * Trie<SIGMA = 26, BASE = 'a'> trie: no words yet, characters must lie in [BASE, BASE + SIGMA)
 * Trie<> trie(max_nodes): the same with memory for max_nodes >= 1 nodes reserved up front, more nodes still fit
 * trie.insert(s): adds one copy of s, duplicates count separately
 * trie.child(v, ch): node one character ch below node v, -1 if there is none or ch is outside the alphabet, v != -1
 * trie.count_prefix(p): inserted words that start with p, every word for the empty prefix
 * trie.count_word(s): copies of exactly s
 * trie.find(s): node of the prefix s, -1 if no inserted word starts with s, the root 0 for the empty prefix
 * trie.pass[v]: inserted words that start with node v's prefix
 * trie.ends[v]: copies of exactly node v's prefix
 *
 * BinaryTrie<BITS = 30> bt: an empty multiset of unsigned long long values in [0, 2^BITS), 1 <= BITS <= 64
 * bt.erase(x, c = 1): removes c >= 1 copies of x, count(x) >= c
 * bt.insert(x, c = 1): adds c >= 1 copies of x
 * bt.count(x): copies of x
 * bt.kth_xor(x, k): k-th smallest x ^ y counting copies, 0-based, 0 <= k < size()
 * bt.max_xor(x): max of x ^ y over the y in the multiset, size() > 0
 * bt.min_xor(x): min of x ^ y over the y in the multiset, size() > 0
 * bt.size(): copies of all values
 *
 * PersistentBinaryTrie<BITS = 30> pt: an empty array a of unsigned long long values in [0, 2^BITS), 1 <= BITS <= 64
 * pt.pop(): removes the last value of a, size() > 0
 * pt.push(x): appends x as a[size()]
 * pt.count_xor_less(l, r, x, k): how many of a[l..r] have x ^ a[i] < k, 0 <= l <= r < size()
 * pt.kth_xor(l, r, x, k): k-th smallest x ^ a[i] over a[l..r], 0-based, 0 <= k <= r - l
 * pt.max_xor(l, r, x): max of x ^ a[i] over a[l..r]
 * pt.min_xor(l, r, x): min of x ^ a[i] over a[l..r]
 * pt.size(): the number of values in a
 *
 * Notes:
 *   - A trie holds at most 1 + total inserted length nodes, the natural max_nodes, of 4 * SIGMA + 8 bytes each
 *   - Without max_nodes the vector doubling briefly holds up to twice the memory of the nodes in use
 *   - BinaryTrie keeps erased nodes allocated, so memory grows with insertions of new values, not with live size
 *   - A one-off total over all words' shared prefixes needs no trie: sort them and sum adjacent common prefixes
 *   - PersistentBinaryTrie answers online; pop keeps the popped path allocated, so memory follows pushes, not size()
 *   - Pass the smallest BITS that fits the values, and expect vector doubling to briefly hold up to twice the nodes
 *   - A plain scan of a[l..r] beat max_xor below about 2000 values per range at n = 5e5
 *   - x = 0 turns kth_xor into the k-th smallest of a[l..r] and count_xor_less into a count of values below k
 *   - For the max xor over subsets of a[l..r], not of one element, use RangeXorBasis in xor_basis.cpp
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template <int SIGMA = 26, char BASE = 'a'>
struct Trie{
    vector<array<int, SIGMA>> next;
    vector<int> pass, ends;

    Trie(){
        new_node();
    }

    explicit Trie(int max_nodes){
        assert(max_nodes >= 1);
        next.reserve(max_nodes), pass.reserve(max_nodes), ends.reserve(max_nodes);
        new_node();
    }

    void insert(const string& s){
        int v = 0;

        pass[0]++;
        for (char ch : s){
            int c = ch - BASE;
            assert(0 <= c && c < SIGMA);
            if (next[v][c] == -1){
                int u = new_node();
                next[v][c] = u;
            }
            v = next[v][c];
            pass[v]++;
        }
        ends[v]++;
    }

    int child(int v, char ch) const{
        int c = ch - BASE;
        return c < 0 || c >= SIGMA ? -1 : next[v][c];
    }

    /// Deleted so that child(v, s[i] - 'a') fails to compile instead of reading the int as a character
    int child(int v, int c) const = delete;

    int count_prefix(const string& p) const{
        int v = find(p);
        return v == -1 ? 0 : pass[v];
    }

    int count_word(const string& s) const{
        int v = find(s);
        return v == -1 ? 0 : ends[v];
    }

    int find(const string& s) const{
        int v = 0;
        for (int i = 0; i < (int)s.size() && v != -1; i++) v = child(v, s[i]);
        return v;
    }

    int new_node(){
        next.push_back({});
        next.back().fill(-1);
        pass.push_back(0), ends.push_back(0);
        return next.size() - 1;
    }
};

template <int BITS = 30>
struct BinaryTrie{
    static_assert(1 <= BITS && BITS <= 64, "BITS must lie in [1, 64]");

    vector<array<int, 2>> next;
    vector<long long> cnt;

    BinaryTrie(){
        new_node();
    }

    void erase(unsigned long long x, long long c = 1){
        assert(c >= 1 && count(x) >= c);
        int v = 0;
        cnt[0] -= c;
        for (int b = BITS - 1; b >= 0; b--){
            v = next[v][x >> b & 1];
            cnt[v] -= c;
        }
    }

    void insert(unsigned long long x, long long c = 1){
        check_range(x);
        assert(c >= 1);

        int v = 0;
        cnt[0] += c;
        for (int b = BITS - 1; b >= 0; b--){
            int bit = x >> b & 1;
            if (next[v][bit] == -1){
                int u = new_node();
                next[v][bit] = u;
            }
            v = next[v][bit];
            cnt[v] += c;
        }
    }

    long long count(unsigned long long x) const{
        check_range(x);
        int v = 0;
        for (int b = BITS - 1; b >= 0 && v != -1; b--) v = next[v][x >> b & 1];
        return weight(v);
    }

    unsigned long long kth_xor(unsigned long long x, long long k) const{
        check_range(x);
        assert(0 <= k && k < size());
        int v = 0;
        unsigned long long res = 0;

        for (int b = BITS - 1; b >= 0; b--){
            int bit = x >> b & 1;
            int same = next[v][bit];
            if (k < weight(same)){
                v = same;
                continue;
            }
            k -= weight(same);
            v = next[v][bit ^ 1];
            res |= 1ULL << b;
        }

        return res;
    }

    unsigned long long max_xor(unsigned long long x) const{
        return kth_xor(x, size() - 1);
    }

    unsigned long long min_xor(unsigned long long x) const{
        return kth_xor(x, 0);
    }

    long long size() const{
        return cnt[0];
    }

    int new_node(){
        next.push_back({-1, -1});
        cnt.push_back(0);
        return next.size() - 1;
    }

    static void check_range(unsigned long long x){
        /// BITS % 64 keeps the shift count legal in the BITS == 64 instantiation, where the left side short-circuits
        assert(BITS == 64 || x >> (BITS % 64) == 0);
    }

    long long weight(int v) const{
        return v == -1 ? 0 : cnt[v];
    }
};

template <int BITS = 30>
struct PersistentBinaryTrie{
    static_assert(1 <= BITS && BITS <= 64, "BITS must lie in [1, 64]");

    /// Node 0 is the empty trie and its own children, so a missing child needs no check and counts 0
    vector<array<int, 2>> next;
    vector<int> cnt, roots;

    PersistentBinaryTrie() : next(1, {0, 0}), cnt(1, 0), roots(1, 0) {}

    void pop(){
        assert(size() > 0);
        roots.pop_back();
    }

    /// Copies only the root-to-leaf path of x, so every earlier version stays as it was
    void push(unsigned long long x){
        check_range(x);
        int old = roots.back(), cur = with_one_more(old);

        roots.push_back(cur);
        for (int b = BITS - 1; b >= 0; b--){
            int bit = x >> b & 1;
            int child = with_one_more(next[old][bit]);
            next[cur][bit] = child;
            old = next[old][bit], cur = child;
        }
    }

    /// Version r + 1 minus version l holds exactly a[l..r], so every count below is a difference of two nodes
    int count_xor_less(int l, int r, unsigned long long x, unsigned long long k) const{
        check_query(l, r);
        check_range(x);
        if (BITS < 64 && k >> (BITS % 64)) return r - l + 1;

        int u = roots[r + 1], v = roots[l], res = 0;
        for (int b = BITS - 1; b >= 0; b--){
            int bit = x >> b & 1;
            if (k >> b & 1){
                res += cnt[next[u][bit]] - cnt[next[v][bit]];
                bit ^= 1;
            }
            u = next[u][bit], v = next[v][bit];
        }

        return res;
    }

    unsigned long long kth_xor(int l, int r, unsigned long long x, int k) const{
        check_query(l, r);
        check_range(x);
        assert(0 <= k && k <= r - l);

        int u = roots[r + 1], v = roots[l];
        unsigned long long res = 0;
        for (int b = BITS - 1; b >= 0; b--){
            int bit = x >> b & 1;
            int same = cnt[next[u][bit]] - cnt[next[v][bit]];
            if (k < same){
                u = next[u][bit], v = next[v][bit];
                continue;
            }
            k -= same;
            u = next[u][bit ^ 1], v = next[v][bit ^ 1];
            res |= 1ULL << b;
        }

        return res;
    }

    unsigned long long max_xor(int l, int r, unsigned long long x) const{
        return kth_xor(l, r, x, r - l);
    }

    unsigned long long min_xor(int l, int r, unsigned long long x) const{
        return kth_xor(l, r, x, 0);
    }

    int size() const{
        return roots.size() - 1;
    }

    int with_one_more(int v){
        array<int, 2> children = next[v];
        next.push_back(children);
        cnt.push_back(cnt[v] + 1);
        return next.size() - 1;
    }

    void check_query(int l, int r) const{
        assert(0 <= l && l <= r && r < size());
    }

    static void check_range(unsigned long long x){
        assert(BITS == 64 || x >> (BITS % 64) == 0);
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
    int m, t, l, r, x;

    read(m);
    PersistentBinaryTrie<19> pt;
    while (m--){
        read(t);
        if (t == 0){
            read(x);
            pt.push(x);
        }
        else if (t == 2){
            read(x);
            while (x--) pt.pop();
        }
        else{
            read(l, r, x);
            l--, r--;
            if (t == 1) write(pt.max_xor(l, r, x) ^ x);
            else if (t == 3) write(pt.count_xor_less(l, r, 0, x + 1));
            else write(pt.kth_xor(l, r, 0, x - 1));
        }
    }

    return 0;
}
