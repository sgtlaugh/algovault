/***
 *
 * 3D Convex Hull
 * Triangulated convex hull of integer points in 3D, with its volume and surface area
 *
 * Complexity: expected O(n log n) time, memory peaks near 150 MB for 1e5 points that are all vertices
 *
 * ConvexHull3D hull(points): the hull of points, faces empty when every point lies on one plane
 * hull.area(): surface area
 * hull.volume(): volume
 * hull.faces: triangles {a, b, c} as indices into points, counter-clockwise seen from outside
 *
 * Notes:
 *   - |x|, |y|, |z| <= 1e9, every orientation test is exact in __int128 (64-bit GCC or Clang)
 *   - No input point lies strictly outside the plane of any face, and no face has zero area
 *   - Duplicate points are allowed, a vertex is any one of its copies
 *   - A flat facet comes as coplanar triangles, maybe with vertices inside it or on its edges; count facets by plane
 *   - The insertion order is random, so the triangulation of a flat facet can change between runs
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

struct Point3D{
    long long x, y, z;
};

struct ConvexHull3D{
    struct Face{
        array<int, 3> v, next;  /// next[i] is the face across the edge v[i] -> v[(i + 1) % 3]
        long long nx, ny, nz;
        vector<int> outside;  /// unadded points strictly above this face, emptied when the face dies
        bool dead = false;
    };

    vector<Point3D> points;
    vector<array<int, 3>> faces;

    ConvexHull3D(const vector<Point3D>& points) : points(points){
        int n = points.size(), a = 0, b = 1, c = 0, d = 0;
        auto same = [&](int i){
            return points[i].x == points[a].x && points[i].y == points[a].y && points[i].z == points[a].z;
        };
        auto collinear = [&](int i){
            Face f = make_face(a, b, i);
            return !f.nx && !f.ny && !f.nz;
        };
        while (b < n && same(b)) b++;
        while (b < n && c < n && collinear(c)) c++;
        if (b >= n || c >= n) return;

        Face abc = make_face(a, b, c);
        while (d < n && side(abc, d) == 0) d++;
        if (d == n) return;

        if (side(abc, d) > 0) swap(b, c);
        vector<Face> all;
        int base[4][3] = {{a, b, c}, {a, d, b}, {b, d, c}, {c, d, a}};
        int across[4][3] = {{1, 2, 3}, {3, 2, 0}, {1, 3, 0}, {2, 1, 0}};
        for (int f = 0; f < 4; f++){
            all.push_back(make_face(base[f][0], base[f][1], base[f][2]));
            all[f].next = {across[f][0], across[f][1], across[f][2]};
        }

        vector<vector<int>> sees(n);
        vector<int> order;
        for (int p = 0; p < n; p++){
            if (p == a || p == b || p == c || p == d) continue;
            order.push_back(p);
            for (int f = 0; f < 4; f++){
                if (side(all[f], p) > 0) all[f].outside.push_back(p), sees[p].push_back(f);
            }
        }
        /// Random insertion order is what makes the expected total conflict work O(n log n)
        static mt19937 rng(chrono::steady_clock::now().time_since_epoch().count());
        shuffle(order.begin(), order.end(), rng);

        vector<int> start(n), stamp(n, -1), visible, fresh;
        for (int p : order){
            visible.clear();
            for (int f : sees[p]){
                if (!all[f].dead) all[f].dead = true, visible.push_back(f);
            }
            sees[p] = vector<int>();
            if (visible.empty()) continue;

            fresh.clear();
            for (int f : visible){
                for (int i = 0; i < 3; i++){
                    int g = all[f].next[i];
                    if (all[g].dead) continue;

                    int u = all[f].v[i], w = all[f].v[(i + 1) % 3], h = all.size();
                    all.push_back(make_face(u, w, p));
                    all[h].next[0] = g;
                    for (int j = 0; j < 3; j++){
                        if (all[g].v[j] == w) all[g].next[j] = h;
                    }
                    start[u] = h;
                    fresh.push_back(h);

                    for (const vector<int>* list : {&all[f].outside, &all[g].outside}){
                        for (int q : *list){
                            if (stamp[q] == h || side(all[h], q) <= 0) continue;

                            stamp[q] = h;
                            all[h].outside.push_back(q);
                            sees[q].push_back(h);
                        }
                    }
                }
            }

            for (int h : fresh) all[h].next[1] = start[all[h].v[1]];
            for (int h : fresh) all[all[h].next[1]].next[2] = h;
            for (int f : visible) all[f].outside = vector<int>();
        }

        for (const Face& f : all){
            if (!f.dead) faces.push_back(f.v);
        }
    }

    long double area() const{
        long double res = 0;
        for (auto& f : faces){
            Face g = make_face(f[0], f[1], f[2]);
            res += sqrtl((long double)g.nx * g.nx + (long double)g.ny * g.ny + (long double)g.nz * g.nz);
        }

        return res / 2;
    }

    long double volume() const{
        __int128 res = 0;
        for (auto& f : faces) res -= side(make_face(f[0], f[1], f[2]), faces[0][0]);

        return (long double)res / 6;
    }

    Face make_face(int a, int b, int c) const{
        const Point3D &p = points[a], &q = points[b], &r = points[c];
        long long ux = q.x - p.x, uy = q.y - p.y, uz = q.z - p.z, vx = r.x - p.x, vy = r.y - p.y, vz = r.z - p.z;
        Face f;
        f.v = {a, b, c};
        f.nx = uy * vz - uz * vy, f.ny = uz * vx - ux * vz, f.nz = ux * vy - uy * vx;
        return f;
    }

    /// Six times the signed volume of the face's triangle and q, positive when q is outside
    __int128 side(const Face& f, int q) const{
        const Point3D &p = points[f.v[0]], &r = points[q];
        return (__int128)f.nx * (r.x - p.x) + (__int128)f.ny * (r.y - p.y) + (__int128)f.nz * (r.z - p.z);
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

const double EPS = 1e-9;
const double SCALE = 1e8;
const int CUBE[6][4] = {{0, 1, 3, 2}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 3, 7, 6}, {0, 2, 6, 4}, {1, 3, 7, 5}};

struct P{
    double x, y, z;
};

struct Plane{
    double a, b, c, d;
};

int n, k, m, binom[6][6];
bool flat[5];
vector<Plane> planes[5];
vector<Point3D> pts[5];

double corner(int bit){
    return bit ? 11 : -1;
}

P lerp(const P& p, const P& q, double t){
    return {p.x + (q.x - p.x) * t, p.y + (q.y - p.y) * t, p.z + (q.z - p.z) * t};
}

double side(const Plane& h, const P& p){
    return h.a * p.x + h.b * p.y + h.c * p.z - h.d;
}

double det(const P& o, const P& p, const P& q, const P& r){
    double ax = p.x - o.x, ay = p.y - o.y, az = p.z - o.z;
    double bx = q.x - o.x, by = q.y - o.y, bz = q.z - o.z;
    double cx = r.x - o.x, cy = r.y - o.y, cz = r.z - o.z;
    return ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx);
}

vector<P> make_cap(const Plane& h, vector<P>& cap){
    int i;
    P o = {0, 0, 0};

    for (i = 0; i < (int)cap.size(); i++) o.x += cap[i].x, o.y += cap[i].y, o.z += cap[i].z;
    o.x /= cap.size(), o.y /= cap.size(), o.z /= cap.size();

    P u = {cap[0].x - o.x, cap[0].y - o.y, cap[0].z - o.z};
    for (i = 1; i < (int)cap.size() && (u.x * u.x + u.y * u.y + u.z * u.z) < EPS; i++) u = {cap[i].x - o.x, cap[i].y - o.y, cap[i].z - o.z};
    P v = {h.b * u.z - h.c * u.y, h.c * u.x - h.a * u.z, h.a * u.y - h.b * u.x};

    vector<pair<double, int>> order;
    for (i = 0; i < (int)cap.size(); i++){
        double dx = cap[i].x - o.x, dy = cap[i].y - o.y, dz = cap[i].z - o.z;
        order.push_back(make_pair(atan2(dx * v.x + dy * v.y + dz * v.z, dx * u.x + dy * u.y + dz * u.z), i));
    }
    sort(order.begin(), order.end());

    vector<P> res;
    for (i = 0; i < (int)order.size(); i++) res.push_back(cap[order[i].second]);
    return res;
}

void clip(vector<vector<P>>& poly, const Plane& h){
    int i, j;
    bool on_plane = false;
    vector<P> cap;
    vector<vector<P>> res;

    for (i = 0; i < (int)poly.size(); i++){
        vector<P> cur, &f = poly[i];
        int cnt = 0, sz = f.size();

        for (j = 0; j < sz; j++){
            const P &p = f[j], &q = f[(j + 1) % sz];
            double sp = side(h, p), sq = side(h, q);

            if (fabs(sp) <= EPS) cap.push_back(p), cnt++;
            if (sp <= EPS) cur.push_back(p);
            if ((sp < -EPS && sq > EPS) || (sp > EPS && sq < -EPS)){
                P r = lerp(p, q, sp / (sp - sq));
                cur.push_back(r), cap.push_back(r);
            }
        }

        if (cnt == sz) on_plane = true;
        if (cur.size() >= 3) res.push_back(cur);
    }

    if (!on_plane && cap.size() >= 3) res.push_back(make_cap(h, cap));
    poly = res;
}

double volume(int mask){
    int i, j;
    vector<vector<P>> poly;

    for (i = 0; i < 6; i++){
        vector<P> f;
        for (j = 0; j < 4; j++){
            int c = CUBE[i][j];
            f.push_back({corner(c & 1), corner(c >> 1 & 1), corner(c >> 2 & 1)});
        }
        poly.push_back(f);
    }

    for (i = 0; i < n; i++){
        if (!(mask >> i & 1)) continue;
        if (flat[i]) return 0;
        for (j = 0; j < (int)planes[i].size() && !poly.empty(); j++) clip(poly, planes[i][j]);
    }
    if (poly.empty()) return 0;

    P o = {0, 0, 0};
    int cnt = 0;
    for (i = 0; i < (int)poly.size(); i++){
        for (j = 0; j < (int)poly[i].size(); j++) o.x += poly[i][j].x, o.y += poly[i][j].y, o.z += poly[i][j].z, cnt++;
    }
    o.x /= cnt, o.y /= cnt, o.z /= cnt;

    double res = 0;
    for (i = 0; i < (int)poly.size(); i++){
        for (j = 1; (j + 1) < (int)poly[i].size(); j++) res += fabs(det(o, poly[i][0], poly[i][j], poly[i][j + 1]));
    }

    return res / 6;
}

void build(int i){
    planes[i].clear();
    ConvexHull3D hull(pts[i]);
    flat[i] = hull.faces.empty();

    for (int j = 0; j < (int)hull.faces.size(); j++){
        const Point3D& p = pts[i][hull.faces[j][0]];
        ConvexHull3D::Face f = hull.make_face(hull.faces[j][0], hull.faces[j][1], hull.faces[j][2]);
        double len = sqrt((double)f.nx * f.nx + (double)f.ny * f.ny + (double)f.nz * f.nz);
        Plane h = {f.nx / len, f.ny / len, f.nz / len, 0};
        h.d = (h.a * p.x + h.b * p.y + h.c * p.z) / SCALE;
        planes[i].push_back(h);
    }
}

void gen(){
    for (int i = 0; i < 6; i++){
        binom[i][0] = 1;
        for (int j = 1; j <= i; j++) binom[i][j] = binom[i - 1][j - 1] + binom[i - 1][j];
    }
}

int main(){
    int t, i, j, mask, bits;
    double x, y, z, res;
    char buf[64];

    gen();
    while (read(t)){
        while (t--){
            read(n, k, m);
            for (i = 0; i < n; i++) pts[i].clear();
            for (i = 0; i < m; i++){
                read(j, x, y, z);
                pts[j - 1].push_back({llround(x * SCALE), llround(y * SCALE), llround(z * SCALE)});
            }
            for (i = 0; i < n; i++) build(i);

            res = 0;
            for (mask = 1; mask < (1 << n); mask++){
                bits = __builtin_popcount(mask);
                if (bits < k) continue;
                double sign = ((bits - k) & 1) ? -1 : 1;
                res += sign * binom[bits - 1][k - 1] * volume(mask);
            }

            snprintf(buf, sizeof(buf), "%.5f", res + 1e-12);
            write(string(buf));
        }
    }

    return 0;
}
