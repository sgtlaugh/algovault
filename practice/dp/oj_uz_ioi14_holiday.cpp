/***
 *
 * Monotone Minima and SMAWK
 * Row minima of an implicit n x m matrix f(i, j) whose minimum columns move right as the row index grows
 *
 * Complexity:
 *   - monotone_minima: O((n + m) log n) evaluations of f
 *   - smawk: O(n + m) evaluations of f
 *
 * monotone_minima(n, m, f): res[i] = the leftmost j minimizing f(i, j), for rows 0..n-1 and columns 0..m-1
 * smawk(n, m, f): the same res for a totally monotone f
 *
 * Notes:
 *   - Both require m >= 1, and the row minimum is f(i, res[i])
 *   - monotone_minima requires the leftmost minimum column to be non-decreasing in i
 *   - smawk requires f(i, k) < f(i, j) to imply f(i2, k) < f(i2, j) for all i < i2 and j < k (totally monotone)
 *   - Both hold for Monge f: f(i, j) + f(i2, k) <= f(i, k) + f(i2, j) for all i < i2 and j < k
 *   - Monge examples: g(b[j] - a[i]) for convex g and sorted a, b, plus terms in only i or only j, and sums
 *   - f may return any type with < and copy, and is called only with 0 <= i < n and 0 <= j < m
 *   - smawk calls f 4 to 5.5 (n + m) times, monotone_minima about (n + m) log2 n times
 *   - O(1) f at -O2: monotone_minima 1.3x faster at n = m = 10^6, smawk 1.3x faster at n = 10^3, m = 10^6
 *   - f costing a sqrt and a log: smawk 1.2x faster at n = m = 10^6 and 1.9x at n = 10^3, m = 10^6
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template <typename F>
vector<int> monotone_minima(int n, int m, F f){
    assert(m >= 1);

    vector<int> res(n);
    auto solve = [&](auto&& self, int lo, int hi, int jlo, int jhi) -> void{
        if (lo > hi) return;

        int mid = (lo + hi) / 2, best = jlo;
        auto best_val = f(mid, jlo);
        for (int j = jlo + 1; j <= jhi; j++){
            auto val = f(mid, j);
            if (val < best_val) best = j, best_val = val;
        }
        res[mid] = best;

        self(self, lo, mid - 1, jlo, best);
        self(self, mid + 1, hi, best, jhi);
    };

    solve(solve, 0, n - 1, 0, m - 1);
    return res;
}

template <typename F>
vector<int> smawk(int n, int m, F f){
    assert(m >= 1);

    vector<int> res(n), rows(n), cols(m);
    iota(rows.begin(), rows.end(), 0);
    iota(cols.begin(), cols.end(), 0);
    auto solve = [&](auto&& self, const vector<int>& rows, const vector<int>& cols) -> void{
        if (rows.empty()) return;

        /// kept[s] loses or ties to kept[s - 1] in every row above rows[s], so at most rows.size() columns matter
        vector<int> kept;
        for (int c : cols){
            while (!kept.empty()){
                int r = rows[kept.size() - 1];
                if (!(f(r, c) < f(r, kept.back()))) break;
                kept.pop_back();
            }
            if (kept.size() < rows.size()) kept.push_back(c);
        }

        vector<int> odd;
        for (int i = 1; i < (int)rows.size(); i += 2) odd.push_back(rows[i]);
        self(self, odd, kept);

        /// Each even row's minimum lies between the minima of its odd neighbours, so k only moves right
        for (int i = 0, k = 0; i < (int)rows.size(); i += 2){
            int r = rows[i], last = i + 1 < (int)rows.size() ? res[rows[i + 1]] : kept.back();
            auto best_val = f(r, kept[k]);
            res[r] = kept[k];
            while (kept[k] != last){
                k++;
                auto val = f(r, kept[k]);
                if (val < best_val) res[r] = kept[k], best_val = val;
            }
        }
    };

    solve(solve, rows, cols);
    return res;
}

/***
 *
 * Persistent Segment Tree
 * Updates that each create a new version, point or range with lazy propagation, with range queries on any version
 *
 * Complexity:
 *   - build: O(n)
 *   - add, set: O(log n) time and O(log n) new nodes
 *   - get, query, kth: O(log n)
 *   - RangeKth: O(n log n) build time and memory, O(log n) per kth
 *   - PersistentLazySegmentTree: O(log n) per call, update and copy add at most 4 ceil(log2 n) + 4 nodes, query none
 *
 * PersistentSegmentTree<T> tree(values): version 0 holds values, ranges fold with +
 * PersistentSegmentTree<T, Combine> tree(values, combine): ranges fold with combine, associative, const operator()
 * tree.add(v, i, x): id of a new version equal to version v with x added at position i
 * tree.set(v, i, x): id of a new version equal to version v with position i replaced by x
 * tree.get(v, i): the value at position i in version v
 * tree.kth(lo, hi, k): smallest p whose prefix sum [0, p] of version hi minus version lo exceeds k, Combine = plus only
 * tree.query(v, l, r): combine over positions l..r in version v, 0 <= l <= r < n
 * tree.versions(): number of versions, the ids are 0..versions() - 1
 * RangeKth<T> rk(values): k-th smallest queries over values
 * rk.kth(l, r, k): the k-th smallest of values[l..r], 0-based, 0 <= k <= r - l
 * PersistentLazySegmentTree<T, Ops = PersistentAddSum<T>, L = T> seg(values): version 0 holds values, n >= 1
 * seg.copy(v, src, l, r): id of a new version equal to version v with positions l..r taken from version src
 * seg.update(v, l, r, lz): id of a new version equal to version v with lz applied to positions l..r
 * seg.query(v, l, r): combine over positions l..r in version v, 0 <= l <= r < n
 * seg.versions(): number of versions, the ids are 0..versions() - 1
 *
 * Notes:
 *   - kth needs 0 <= k < the total difference and no negative position difference, as with counts on prefix versions
 *   - A persistent array uses only set and get, with a combine that cannot overflow T, like FirstCombine in main()
 *   - PersistentLazySegmentTree takes the Ops of segment_tree.cpp, range add and range sum by default:
 *       - combine(a, b): fold of two adjacent ranges, a on the left
 *       - apply(val, lz, len): value of a range of len elements after lz
 *       - compose(old, new): one lazy meaning old then new
 *   - L must be default constructible, and a version may update or copy from any older one, so history can branch
 *   - A node takes 9 + sizeof(T) + sizeof(L) bytes, about 240 MB after 1e5 range affine updates at n = 1e5
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

template<typename T>
struct PersistentAddSum{
    static T combine(T a, T b){ return a + b; }
    static T apply(T val, T lz, int len){ return val + lz * len; }
    static T compose(T old_lz, T new_lz){ return old_lz + new_lz; }
};

template<typename T, typename Ops = PersistentAddSum<T>, typename L = T>
struct PersistentLazySegmentTree{
    int n;
    vector<int> roots, lc, rc;
    vector<T> val;
    vector<L> lazy;
    vector<char> has_lazy;

    PersistentLazySegmentTree(const vector<T>& values) : n(values.size()){
        assert(n >= 1);
        roots.push_back(build(values, 0, n - 1));
    }

    int copy(int version, int source, int l, int r){
        assert(0 <= version && version < versions() && 0 <= source && source < versions());
        assert(0 <= l && l <= r && r < n);
        roots.push_back(copy(roots[version], nullptr, roots[source], nullptr, 0, n - 1, l, r));
        return roots.size() - 1;
    }

    int update(int version, int l, int r, const L& lz){
        assert(0 <= version && version < versions() && 0 <= l && l <= r && r < n);
        roots.push_back(update(roots[version], nullptr, 0, n - 1, l, r, lz));
        return roots.size() - 1;
    }

    T query(int version, int l, int r) const{
        assert(0 <= version && version < versions() && 0 <= l && l <= r && r < n);
        return query(roots[version], nullptr, 0, n - 1, l, r);
    }

    int versions() const{
        return roots.size();
    }

    int build(const vector<T>& values, int a, int b){
        if (a == b) return new_node(-1, -1, values[a]);

        int m = (a + b) / 2;
        int l = build(values, a, m), r = build(values, m + 1, b);
        return new_node(l, r, Ops::combine(val[l], val[r]));
    }

    /// Nodes are never written after creation, a lazy owed from above travels down as pending instead of copying
    int copy(int node, const L* pending, int src, const L* src_pending, int a, int b, int l, int r){
        if (b < l || r < a) return with_lazy(node, a, b, pending);
        if (l <= a && b <= r) return with_lazy(src, a, b, src_pending);

        L below, src_below;
        const L* down = pending_below(node, pending, below);
        const L* src_down = pending_below(src, src_pending, src_below);
        int m = (a + b) / 2;
        int left = copy(lc[node], down, lc[src], src_down, a, m, l, r);
        int right = copy(rc[node], down, rc[src], src_down, m + 1, b, l, r);
        return new_node(left, right, Ops::combine(val[left], val[right]));
    }

    int update(int node, const L* pending, int a, int b, int l, int r, const L& lz){
        if (b < l || r < a) return with_lazy(node, a, b, pending);
        if (l <= a && b <= r){
            int fresh = with_lazy(node, a, b, pending);
            if (fresh == node) fresh = clone(node);
            apply_lazy(fresh, a, b, lz);
            return fresh;
        }

        L below;
        const L* down = pending_below(node, pending, below);
        int m = (a + b) / 2;
        int left = update(lc[node], down, a, m, l, r, lz);
        int right = update(rc[node], down, m + 1, b, l, r, lz);
        return new_node(left, right, Ops::combine(val[left], val[right]));
    }

    T query(int node, const L* pending, int a, int b, int l, int r) const{
        if (l <= a && b <= r) return pending ? Ops::apply(val[node], *pending, b - a + 1) : val[node];

        L below;
        const L* down = pending_below(node, pending, below);
        int m = (a + b) / 2;
        if (r <= m) return query(lc[node], down, a, m, l, r);
        if (l > m) return query(rc[node], down, m + 1, b, l, r);
        return Ops::combine(query(lc[node], down, a, m, l, r), query(rc[node], down, m + 1, b, l, r));
    }

    /// val[node] already includes lazy[node] but its children still owe it, then whatever is pending from above
    const L* pending_below(int node, const L* pending, L& below) const{
        if (!has_lazy[node]) return pending;
        below = pending ? Ops::compose(lazy[node], *pending) : lazy[node];
        return &below;
    }

    int with_lazy(int node, int a, int b, const L* pending){
        if (!pending) return node;
        int fresh = clone(node);
        apply_lazy(fresh, a, b, *pending);
        return fresh;
    }

    /// Only on a node made by the current call, so no older version sees the write
    void apply_lazy(int node, int a, int b, const L& lz){
        val[node] = Ops::apply(val[node], lz, b - a + 1);
        if (a == b) return;
        lazy[node] = has_lazy[node] ? Ops::compose(lazy[node], lz) : lz;
        has_lazy[node] = 1;
    }

    int clone(int node){
        int fresh = new_node(lc[node], rc[node], val[node]);
        lazy[fresh] = lazy[node], has_lazy[fresh] = has_lazy[node];
        return fresh;
    }

    int new_node(int l, int r, const T& x){
        lc.push_back(l), rc.push_back(r), val.push_back(x), lazy.emplace_back(), has_lazy.push_back(0);
        return val.size() - 1;
    }
};

template<typename T, typename Combine = plus<T>>
struct PersistentSegmentTree{
    int n;
    Combine combine;
    vector<int> roots, lc, rc;
    vector<T> val;

    PersistentSegmentTree(const vector<T>& values, Combine combine = Combine()) : n(values.size()), combine(combine){
        lc.reserve(2 * n), rc.reserve(2 * n), val.reserve(2 * n);
        roots.push_back(n ? build(values, 0, n - 1) : -1);
    }

    int add(int version, int i, T x){
        assert(0 <= version && version < versions() && 0 <= i && i < n);
        roots.push_back(update(roots[version], 0, n - 1, i, x, true));
        return roots.size() - 1;
    }

    int set(int version, int i, T x){
        assert(0 <= version && version < versions() && 0 <= i && i < n);
        roots.push_back(update(roots[version], 0, n - 1, i, x, false));
        return roots.size() - 1;
    }

    T get(int version, int i) const{
        assert(0 <= version && version < versions() && 0 <= i && i < n);
        int node = roots[version], a = 0, b = n - 1;
        while (a != b){
            int m = (a + b) / 2;
            if (i <= m) node = lc[node], b = m;
            else node = rc[node], a = m + 1;
        }

        return val[node];
    }

    int kth(int lo_version, int hi_version, T k) const{
        static_assert(is_same_v<Combine, plus<T>>, "kth descends by subtracting subtree sums, only valid for Combine = plus");
        assert(0 <= lo_version && lo_version < versions() && 0 <= hi_version && hi_version < versions());
        int lo = roots[lo_version], hi = roots[hi_version], a = 0, b = n - 1;
        assert(n > 0 && 0 <= k && k < val[hi] - val[lo]);

        while (a != b){
            T inside = val[lc[hi]] - val[lc[lo]];
            int m = (a + b) / 2;
            if (k < inside) lo = lc[lo], hi = lc[hi], b = m;
            else k -= inside, lo = rc[lo], hi = rc[hi], a = m + 1;
        }

        return a;
    }

    T query(int version, int l, int r) const{
        assert(0 <= version && version < versions() && 0 <= l && l <= r && r < n);
        return query(roots[version], 0, n - 1, l, r);
    }

    T query(int node, int a, int b, int l, int r) const{
        if (l <= a && b <= r) return val[node];

        int m = (a + b) / 2;
        if (r <= m) return query(lc[node], a, m, l, r);
        if (l > m) return query(rc[node], m + 1, b, l, r);
        return combine(query(lc[node], a, m, l, r), query(rc[node], m + 1, b, l, r));
    }

    int versions() const{
        return roots.size();
    }

    int build(const vector<T>& values, int a, int b){
        if (a == b) return new_node(-1, -1, values[a]);

        int m = (a + b) / 2;
        int l = build(values, a, m), r = build(values, m + 1, b);
        return new_node(l, r, combine(val[l], val[r]));
    }

    /// every node of the old path is copied, never written, so older versions stay intact
    int update(int node, int a, int b, int i, T x, bool add){
        if (a == b) return new_node(-1, -1, add ? val[node] + x : x);

        int m = (a + b) / 2, l = lc[node], r = rc[node];
        if (i <= m) l = update(l, a, m, i, x, add);
        else r = update(r, m + 1, b, i, x, add);
        return new_node(l, r, combine(val[l], val[r]));
    }

    int new_node(int l, int r, T x){
        lc.push_back(l), rc.push_back(r), val.push_back(x);
        return val.size() - 1;
    }
};

template<typename T>
struct RangeKth{
    vector<T> sorted_values;
    PersistentSegmentTree<int> counts;

    /// Version i counts the ranks of values[0..i - 1], so [l, r] is version r + 1 minus version l
    RangeKth(const vector<T>& values) : sorted_values(distinct(values)), counts(vector<int>(sorted_values.size(), 0)){
        for (int i = 0; i < (int)values.size(); i++){
            int rank = lower_bound(sorted_values.begin(), sorted_values.end(), values[i]) - sorted_values.begin();
            counts.add(i, rank, 1);
        }
    }

    T kth(int l, int r, int k) const{
        assert(0 <= l && l <= r && r + 1 < counts.versions() && 0 <= k && k <= r - l);
        return sorted_values[counts.kth(l, r + 1, k)];
    }

    static vector<T> distinct(vector<T> values){
        sort(values.begin(), values.end());
        values.erase(unique(values.begin(), values.end()), values.end());
        return values;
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

template <typename Tree>
void reserve(Tree& tree, int size){
    tree.lc.reserve(size), tree.rc.reserve(size), tree.val.reserve(size);
}

long long findMaxAttraction(int n, int start, int d, int attraction[]){
    int i, dir, size = 2 * n + n * (__lg(n) + 2);
    long long res = 0;

    vector<int> order(n), rank(n);
    for (i = 0; i < n; i++) order[i] = i;
    sort(order.begin(), order.end(), [&](int x, int y){ return attraction[x] > attraction[y]; });
    for (i = 0; i < n; i++) rank[order[i]] = i;

    PersistentSegmentTree<int> cnt(vector<int>(n, 0));
    PersistentSegmentTree<long long> sum(vector<long long>(n, 0));
    reserve(cnt, size), reserve(sum, size);
    for (i = 0; i < n; i++){
        cnt.add(i, rank[i], 1);
        sum.add(i, rank[i], attraction[i]);
    }

    for (dir = 0; dir < 2; dir++){
        auto f = [&](int l, int j){
            int r = start + j, k = min(r - l + 1, d - (r - l) - (dir ? (r - start) : (start - l)));
            if (k <= 0) return 0LL;

            int p = cnt.kth(l, r + 1, k - 1);
            return sum.query(l, 0, p) - sum.query(r + 1, 0, p);
        };

        vector<int> opt = monotone_minima(start + 1, n - start, f);
        for (i = 0; i <= start; i++) res = max(res, -f(i, opt[i]));
    }

    return res;
}

#ifndef EVAL
int main(){
    int n, start, d;

    read(n, start, d);
    vector<int> attraction(n);
    read(attraction);

    write(findMaxAttraction(n, start, d, attraction.data()));
    return 0;
}
#endif
