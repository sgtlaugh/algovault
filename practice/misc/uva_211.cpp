/***
 *
 * Dancing Links
 * Solves exact cover with Knuth's Algorithm X: select a subset of rows covering every column exactly once
 *
 * Complexity: exponential worst case (exact cover is NP-complete), O(columns + total row length) memory
 *
 * DancingLinks dlx(ncolumns, max_nodes = 0): columns 0 to ncolumns - 1, max_nodes = total row length presizes arrays
 * dlx.add_row(r, columns): adds a row with any int id r over distinct columns, an empty row is ignored
 * dlx.count(limit = LLONG_MAX): number of exact covers, or limit if there are more, searching no further, limit >= 0
 * dlx.exact_cover(): the selected row ids, nullopt if no cover exists, an empty cover for 0 columns
 *
 * Notes:
 *   - Rows beyond max_nodes still fit after a reallocation
 *   - Deterministic: the same rows added in the same order give the same cover
 *   - count(2) == 1 tells a unique cover, like a sudoku with one solution, without searching for all of them
 *   - count and exact_cover restore the links, so they can be called again or rows can still be added
 *   - Recursion depth is at most ncolumns, an 8 MB stack overflows near 5e4 (4e4 under sanitizers)
 *   - sudoku::solution(grid) below reduces an n x n sudoku (n a perfect square) to exact cover with 4 n^2 columns
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct DancingLinks{
    int n, idx, cover_size = 0;
    vector<int> row, col, L, R, U, D, selected_rows, column_count;

    DancingLinks(int ncolumns, int max_nodes = 0) : n(ncolumns), idx(ncolumns + 1), selected_rows(ncolumns + 1), column_count(ncolumns + 1){
        for (auto* v : {&row, &col, &L, &R, &U, &D}) v->resize(n + 1 + max_nodes);

        for (int i = 0; i <= n; i++) U[i] = D[i] = i, L[i] = i - 1, R[i] = i + 1;
        L[0] = n, R[n] = 0;
    }

    void add_row(int r, const vector<int>& columns){
        int first = idx, l = columns.size();

        if (!l) return;  /// an empty row covers nothing, and linking it would corrupt the previous row
        if (idx + l > (int)row.size()){
            for (auto* v : {&row, &col, &L, &R, &U, &D}) v->resize(2 * (idx + l));
        }

        for (int column : columns){
            assert(0 <= column && column < n);
            int c = column + 1;  /// node 0 is the header of the column list
            L[idx] = idx - 1, R[idx] = idx + 1, D[idx] = c, U[idx] = U[c];
            D[U[c]] = idx, U[c] = idx, row[idx] = r, col[idx] = c;
            column_count[c]++, idx++;
        }
        R[idx - 1] = first, L[first] = idx - 1;
    }

    long long count(long long limit = LLONG_MAX){
        assert(limit >= 0);
        return limit ? algorithm_x(0, limit) : 0;
    }

    pair<bool, vector<int>> exact_cover(){
        if (!algorithm_x(0, 1)) return make_pair(false, vector<int>());
        return make_pair(true, vector<int>(selected_rows.begin(), selected_rows.begin() + cover_size));
    }

    /// Counts covers up to limit >= 1, the last one found stays in selected_rows[0, cover_size)
    long long algorithm_x(int depth, long long limit){
        if (R[0] == 0){
            cover_size = depth;
            return 1;
        }

        int c = R[0];
        /// Stops at a count <= 1: the choice is forced, and a 0 count column left behind still fails the branch
        for (int i = R[0]; i != 0 && column_count[c] > 1; i = R[i]){
            if (column_count[i] < column_count[c]) c = i;
        }

        remove(c);
        long long found = 0;
        for (int i = D[c]; i != c && found < limit; i = D[i]){
            selected_rows[depth] = row[i];
            for (int j = R[i]; j != i; j = R[j]) remove(col[j]);
            found += algorithm_x(depth + 1, limit - found);
            for (int j = L[i]; j != i; j = L[j]) restore(col[j]);
        }

        restore(c);
        return found;
    }

    void remove(int c){
        int l = L[c], r = R[c];

        L[r] = l, R[l] = r;

        for (int i = D[c]; i != c; i = D[i]){
            for (int j = R[i]; j != i; j = R[j]){
                int u = U[j], d = D[j];
                column_count[col[j]]--;
                U[d] = u, D[u] = d;
            }
        }
    }

    void restore(int c){
        for (int i = U[c]; i != c; i = U[i]){
            for (int j = L[i]; j != i; j = L[j]){
                int u = U[j], d = D[j];
                column_count[col[j]]++;
                U[d] = j, D[u] = j;
            }
        }

        int l = L[c], r = R[c];
        L[r] = c, R[l] = c;
    }
};

namespace sudoku{
    int encode(int n, int a, int b, int c){
        return a * n * n + b * n + c;
    }

    void decode(int n, int v, int& a, int& b, int& c){
        c = v % n, v /= n;
        b = v % n, a = (v / n) % n;
    }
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
        for (; isdigit(c); c = read_char()){
            v = v * 10 - (c - '0');
        }
        x = neg ? v : -v;

        return true;
    }

    /// Returns the length kept in tmpbuf, 0 only at the end of input
    int read_token(){
        int c = ' ', len = 0;

        while (isspace(c) && c != EOF) c = read_char();
        if (c == EOF) return 0;

        for (; !isspace(c) && c != EOF; c = read_char()){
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

int pip[7][8];
char buf[64];
vector<array<int, 3>> placements;
vector<vector<int>> maps;

int bone(int a, int b){
    if (a > b) swap(a, b);
    return a * 7 - a * (a - 1) / 2 + (b - a);
}

bool conflict(int x, int y){
    auto& p = placements[x];
    auto& q = placements[y];
    return p[0] == q[0] || p[0] == q[1] || p[1] == q[0] || p[1] == q[1] || p[2] == q[2];
}

vector<int> cover(const vector<int>& forced, const vector<bool>& excluded){
    int i;
    DancingLinks dlx(84);

    for (i = 0; i < (int)placements.size(); i++){
        if (excluded[i]) continue;
        bool ok = true;
        for (int f : forced) ok = ok && (f == i || !conflict(f, i));
        if (ok) dlx.add_row(i, {placements[i][0], placements[i][1], 56 + placements[i][2]});
    }

    return dlx.exact_cover().second;
}

void enumerate(vector<int> forced, vector<bool> excluded){
    vector<int> res = cover(forced, excluded);
    if (res.empty()) return;

    vector<int> grid(56);
    for (int v : res) grid[placements[v][0]] = grid[placements[v][1]] = placements[v][2] + 1;
    maps.push_back(grid);

    for (int v : res){
        if (find(forced.begin(), forced.end(), v) != forced.end()) continue;
        excluded[v] = true;
        enumerate(forced, excluded);
        excluded[v] = false;
        forced.push_back(v);
    }
}

void print(const vector<int>& grid){
    int i, j;

    for (i = 0; i < 7; i++){
        string line;
        for (j = 0; j < 8; j++){
            snprintf(buf, sizeof(buf), "%4d", grid[i * 8 + j]);
            line += buf;
        }
        write(line);
    }
}

int main(){
    int i, j, t = 0;

    while (read(pip[0][0])){
        for (i = 0; i < 7; i++){
            for (j = 0; j < 8; j++){
                if (i || j) read(pip[i][j]);
            }
        }

        placements.clear();
        for (i = 0; i < 7; i++){
            for (j = 0; j < 8; j++){
                if ((j + 1) < 8) placements.push_back({i * 8 + j, i * 8 + j + 1, bone(pip[i][j], pip[i][j + 1])});
                if ((i + 1) < 7) placements.push_back({i * 8 + j, (i + 1) * 8 + j, bone(pip[i][j], pip[i + 1][j])});
            }
        }

        maps.clear();
        enumerate(vector<int>(), vector<bool>(placements.size(), false));

        if (t) write("\n\n");
        snprintf(buf, sizeof(buf), "Layout #%d:", ++t);
        write(string(buf));
        write("");

        vector<int> layout(56);
        for (i = 0; i < 56; i++) layout[i] = pip[i / 8][i % 8];
        print(layout);
        write("");

        snprintf(buf, sizeof(buf), "Maps resulting from layout #%d are:", t);
        write(string(buf));
        write("");
        for (auto& grid : maps){
            print(grid);
            write("");
        }

        snprintf(buf, sizeof(buf), "There are %d solution(s) for layout #%d.", (int)maps.size(), t);
        write(string(buf));
    }

    return 0;
}
