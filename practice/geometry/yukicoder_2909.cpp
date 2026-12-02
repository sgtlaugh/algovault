/***
 *
 * KD-Tree
 * Static 2D point set: the point nearest to a query by Euclidean or Manhattan distance, and the points in a rectangle
 *
 * Complexity:
 *   - KDTree: O(n log n)
 *   - nearest: about O(log n) on random or clustered points, O(n) for a query at the centre of points on a circle
 *   - report: about O(sqrt n + k) for k reported points
 *
 * KDTree tree(points): tree over points whose nearest uses the squared Euclidean distance dx^2 + dy^2
 * KDTree tree(points, KDTree::MANHATTAN): tree over points whose nearest uses the Manhattan distance |dx| + |dy|
 * tree.nearest(q): {dist, i}, a point points[i] nearest to q and its distance, {LLONG_MAX, -1} if there is none
 * tree.nearest(q, skip): {dist, i}, a point nearest to q among all points except points[skip], i = -1 if there is none
 * tree.report(x1, y1, x2, y2): indices of the points with x1 <= x <= x2 and y1 <= y <= y2, in no particular order
 * tree.report(x1, y1, x2, y2, f): calls f(i) for each point with x1 <= x <= x2 and y1 <= y <= y2, building no vector
 * tree.nodes: every point once in tree order, as node.p = points[node.i]
 *
 * Notes:
 *   - |x|, |y| <= 1e9 for points and queries, so a squared distance (at most 8e18) fits in a long long
 *   - nearest(points[i], i) is the nearest other point, at dist 0 when points[i] has a duplicate
 *   - To query at every input point, loop over tree.nodes: tree order is about 2x faster than input order
 *   - Ties between equally near points are broken arbitrarily
 *   - Reimplemented from the idea of the KACTL KD-tree (no licence stated): bounding box pruning, nearer child first
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct Point{
    long long x, y;
};

struct KDTree{
    enum Metric{EUCLIDEAN, MANHATTAN};

    struct Neighbor{
        long long dist;
        int i;
    };

    struct Node{
        Point p;
        int i;
    };

    /// The box of nodes[l, r); left < 0 marks a leaf, else the cells left and right split nodes[l, r) in two
    struct Cell{
        long long x1, x2, y1, y2;
        int l, r, left, right;
    };

    /// Scanning a leaf of 32 points is faster than splitting it further, for nearest and report alike
    static const int LEAF = 32;

    Metric metric;
    vector<Node> nodes;
    vector<Cell> cells;

    KDTree(const vector<Point>& points, Metric metric = EUCLIDEAN) : metric(metric), nodes(points.size()){
        for (int i = 0; i < (int)points.size(); i++) nodes[i].p = points[i], nodes[i].i = i;
        if (!nodes.empty()) build(0, nodes.size());
    }

    Neighbor nearest(const Point& q, int skip = -1) const{
        Neighbor best = {LLONG_MAX, -1};
        if (!nodes.empty()) search(0, q, skip, best);
        return best;
    }

    vector<int> report(long long x1, long long y1, long long x2, long long y2) const{
        vector<int> res;
        report(x1, y1, x2, y2, [&](int i){ res.push_back(i); });
        return res;
    }

    template <typename F>
    void report(long long x1, long long y1, long long x2, long long y2, F f) const{
        if (!nodes.empty()) collect(0, x1, y1, x2, y2, f);
    }

    int build(int l, int r){
        long long x1 = LLONG_MAX, x2 = LLONG_MIN, y1 = LLONG_MAX, y2 = LLONG_MIN;
        for (int k = l; k < r; k++){
            x1 = min(x1, nodes[k].p.x), x2 = max(x2, nodes[k].p.x);
            y1 = min(y1, nodes[k].p.y), y2 = max(y2, nodes[k].p.y);
        }

        int c = cells.size();
        cells.push_back({x1, x2, y1, y2, l, r, -1, -1});
        if (r - l <= LEAF || (x1 == x2 && y1 == y2)) return c;

        int m = split(l, r, x2 - x1 >= y2 - y1);
        int left = build(l, m);
        int right = build(m, r);
        cells[c].left = left, cells[c].right = right;
        return c;
    }

    /// One partition around the median of 15 samples is cheaper than nth_element, kept only for lopsided splits
    int split(int l, int r, bool by_x){
        auto key = [by_x](const Node& node){ return by_x ? node.p.x : node.p.y; };
        int len = r - l;
        long long sample[15];
        for (int j = 0; j < 15; j++) sample[j] = key(nodes[l + (2 * j + 1) * (len / 30)]);
        nth_element(sample, sample + 7, sample + 15);

        long long pivot = sample[7];
        auto first = nodes.begin() + l, last = nodes.begin() + r;
        auto mid = partition(first, last, [&](const Node& node){ return key(node) < pivot; });
        /// Points equal to the pivot join a too small left side, so duplicates share a cell that stops splitting
        if (mid - first <= len / 8) mid = partition(mid, last, [&](const Node& node){ return key(node) == pivot; });
        if (mid - first > len / 8 && last - mid > len / 8) return mid - nodes.begin();

        mid = first + len / 2;
        nth_element(first, mid, last, [&](const Node& a, const Node& b){ return key(a) < key(b); });
        return mid - nodes.begin();
    }

    void search(int c, const Point& q, int skip, Neighbor& best) const{
        const Cell& cell = cells[c];
        /// A cell of equal points is a leaf of any size, so its nearest point is found here without a scan
        if (cell.x1 == cell.x2 && cell.y1 == cell.y2){
            int k = nodes[cell.l].i == skip ? cell.l + 1 : cell.l;
            long long d = dist(cell.x1 - q.x, cell.y1 - q.y);
            if (k < cell.r && d < best.dist) best = {d, nodes[k].i};
            return;
        }

        if (cell.left < 0){
            scan(cell, q, skip, best);
            return;
        }

        long long dl = box_dist(cells[cell.left], q), dr = box_dist(cells[cell.right], q);
        if (dl <= dr){
            if (dl < best.dist) search(cell.left, q, skip, best);
            if (dr < best.dist) search(cell.right, q, skip, best);
        }
        else{
            if (dr < best.dist) search(cell.right, q, skip, best);
            if (dl < best.dist) search(cell.left, q, skip, best);
        }
    }

    /// The minimum first and its index only on improvement: the loop then has no branch on the distances
    void scan(const Cell& cell, const Point& q, int skip, Neighbor& best) const{
        long long leaf_best = LLONG_MAX;
        for (int k = cell.l; k < cell.r; k++){
            long long d = dist(nodes[k].p.x - q.x, nodes[k].p.y - q.y);
            leaf_best = min(leaf_best, nodes[k].i == skip ? LLONG_MAX : d);
        }
        if (leaf_best >= best.dist) return;

        int k = cell.l;
        while (nodes[k].i == skip || dist(nodes[k].p.x - q.x, nodes[k].p.y - q.y) != leaf_best) k++;
        best = {leaf_best, nodes[k].i};
    }

    long long box_dist(const Cell& cell, const Point& q) const{
        long long dx = max({cell.x1 - q.x, q.x - cell.x2, 0LL});
        long long dy = max({cell.y1 - q.y, q.y - cell.y2, 0LL});
        return dist(dx, dy);
    }

    long long dist(long long dx, long long dy) const{
        return metric == EUCLIDEAN ? dx * dx + dy * dy : abs(dx) + abs(dy);
    }

    template <typename F>
    void collect(int c, long long x1, long long y1, long long x2, long long y2, F& f) const{
        const Cell& cell = cells[c];
        if (cell.x2 < x1 || x2 < cell.x1 || cell.y2 < y1 || y2 < cell.y1) return;
        if (x1 <= cell.x1 && cell.x2 <= x2 && y1 <= cell.y1 && cell.y2 <= y2){
            for (int k = cell.l; k < cell.r; k++) f(nodes[k].i);
            return;
        }

        if (cell.left < 0){
            for (int k = cell.l; k < cell.r; k++){
                const Point& p = nodes[k].p;
                if (x1 <= p.x && p.x <= x2 && y1 <= p.y && p.y <= y2) f(nodes[k].i);
            }

            return;
        }

        collect(cell.left, x1, y1, x2, y2, f);
        collect(cell.right, x1, y1, x2, y2, f);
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
    int n, m, k, i;
    long long hx, hy, x, y;

    read(n, m, k, hx, hy);
    vector<Point> stations(n);
    for (i = 0; i < n; i++) read(stations[i].x, stations[i].y);

    KDTree tree(stations);
    double hotel = sqrt((double)tree.nearest({hx, hy}).dist), res = 0;
    for (i = 0; i < k; i++){
        read(x, y);
        double direct = hypot((double)(x - hx), (double)(y - hy));
        double rail = hotel + sqrt((double)tree.nearest({x, y}).dist);
        res += 2 * min(direct, rail);
    }

    write(fixed(res, 10));
    return 0;
}
