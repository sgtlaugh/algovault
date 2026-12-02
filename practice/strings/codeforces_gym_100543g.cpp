/***
 *
 * Palindromic Tree (Eertree)
 * One node per distinct palindromic substring, built online one character at a time
 *
 * Complexity: O(n SIGMA) memory, amortized O(1) per add, O(n log n) for min_palindromic_factorization
 *
 * PalindromicTree<SIGMA = 26, BASE = 'a'> tree: an empty tree, characters must lie in [BASE, BASE + SIGMA)
 * tree.add(c): appends c, returns true if a new distinct palindrome appeared
 * tree.distinct(): number of distinct non-empty palindromic substrings so far
 * tree.occurrences(): occurrences[v] = how many times node v occurs as a substring
 * tree.longest: length of the longest palindromic substring so far
 * Node v: len[v], link[v] = longest proper palindromic suffix, next[v][c] = c + palindrome(v) + c
 * Nodes 0 and 1 are the roots, the empty palindrome and an imaginary one of length -1, nodes 2.. are real palindromes
 *
 * min_palindromic_factorization(s): res[i] = fewest palindromes that the prefix s[0..i] splits into
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template <int SIGMA = 26, char BASE = 'a'>
struct PalindromicTree{
    string s;
    vector<array<int, SIGMA>> next;
    vector<int> len, link, diff, series_link, ends_here;
    int last = 0, longest = 0;

    PalindromicTree(){
        new_node(0, 1);
        new_node(-1, 0);
    }

    bool add(char ch){
        int c = ch - BASE;

        assert(0 <= c && c < SIGMA);
        s.push_back(ch);

        int v = extend_from(last);
        bool fresh = next[v][c] == -1;
        if (fresh){
            int suffix = len[v] == -1 ? 0 : next[extend_from(link[v])][c];
            int u = new_node(len[v] + 2, suffix);
            next[v][c] = u;
        }
        last = next[v][c];
        ends_here[last]++;
        longest = max(longest, len[last]);
        return fresh;
    }

    int distinct() const{
        return len.size() - 2;
    }

    /// Suffix links always point to older nodes, so one backwards pass pushes counts up
    vector<long long> occurrences() const{
        vector<long long> res(ends_here.begin(), ends_here.end());
        for (int v = len.size() - 1; v >= 2; v--) res[link[v]] += res[v];
        return res;
    }

    int new_node(int length, int suffix){
        next.push_back({});
        next.back().fill(-1);
        len.push_back(length), link.push_back(suffix), ends_here.push_back(0);
        int v = len.size() - 1;
        diff.push_back(length - (v < 2 ? length : len[suffix]));
        series_link.push_back(v < 2 || diff[v] != diff[suffix] ? suffix : series_link[suffix]);
        return v;
    }

    int extend_from(int v) const{
        int i = s.size() - 1;
        while (i - len[v] - 1 < 0 || s[i - len[v] - 1] != s[i]) v = link[v];
        return v;
    }
};

template <int SIGMA = 26, char BASE = 'a'>
vector<int> min_palindromic_factorization(const string& s){
    int n = s.size();
    PalindromicTree<SIGMA, BASE> tree;
    vector<int> best(n + 1, INT_MAX), series(2, 0), res(n);

    best[0] = 0;

    for (int i = 1; i <= n; i++){
        tree.add(s[i - 1]);
        series.resize(tree.len.size(), 0);
        /// Palindromic suffixes form O(log n) runs of equal length differences, each run reuses its link's answer
        for (int v = tree.last; tree.len[v] > 0; v = tree.series_link[v]){
            series[v] = best[i - (tree.len[tree.series_link[v]] + tree.diff[v])];
            if (tree.diff[v] == tree.diff[tree.link[v]]) series[v] = min(series[v], series[tree.link[v]]);
            best[i] = min(best[i], series[v] + 1);
        }
        res[i - 1] = best[i];
    }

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

#define LOG 17

int solve(const string& s){
    int n = s.size(), i, k, c, u, v, x, h, res = n;
    PalindromicTree<26, 'A'> tree;

    for (i = 0; i < n; i++) tree.add(s[i]);

    int m = tree.len.size();
    vector<int> parent(m, 0), dp(m, 0);
    vector<vector<int>> up(LOG, vector<int>(m, 0));

    for (u = 0; u < m; u++){
        for (c = 0; c < 26; c++){
            if (tree.next[u][c] != -1) parent[tree.next[u][c]] = u;
        }
    }

    for (v = 2; v < m; v++) up[0][v] = tree.link[v];
    for (k = 1; k < LOG; k++){
        for (v = 0; v < m; v++) up[k][v] = up[k - 1][up[k - 1][v]];
    }

    dp[0] = 1;
    for (v = 2; v < m; v++){
        x = v;
        for (k = LOG - 1; k >= 0; k--){
            if ((2 * tree.len[up[k][x]]) > tree.len[v]) x = up[k][x];
        }
        h = tree.link[x];

        dp[v] = tree.len[v];
        if (tree.len[v] & 1) continue;

        dp[v] = min(dp[parent[v]] + 1, (tree.len[v] >> 1) - tree.len[h] + dp[h] + 1);
        res = min(res, dp[v] + n - tree.len[v]);
    }

    return res;
}

int main(){
    int t;
    string str;

    read(t);
    while (t--){
        read(str);
        write(solve(str));
    }

    return 0;
}
