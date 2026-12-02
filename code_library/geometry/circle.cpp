/***
 *
 * Circle Geometry
 * Intersections, tangents, enclosing circles, covering and areas of circles in long double
 *
 * Complexity:
 *   - intersections, tangents, circumcircle, circle_circle_area: O(1)
 *   - circle_polygon_area: O(n)
 *   - minimum_enclosing_circle: expected O(n)
 *   - circle_union_area, max_circle_cover: O(n^2 log n)
 *
 * Circle{center, r}: a circle with r >= 0
 * circle_circle_area(a, b): area of the intersection of two circles
 * circle_circle_intersection(a, b): 0, 1 (tangent) or 2 points, none for concentric circles (identical ones included)
 * circle_line_intersection(c, a, b): where the line through a != b meets c, 0, 1 or 2 points in the a -> b direction
 * circle_polygon_area(c, poly): area of c intersected with a simple polygon in either orientation
 * circle_union_area(circles): area of the union
 * circumcircle(a, b, c): the circle through three non-collinear points
 * common_tangents(a, b): every common tangent as its tangency points {on a, on b}, r > 0 for both, outer ones first
 * max_circle_cover(points, r): {most points a radius r circle covers, a center achieving it}, boundary points count
 * minimum_enclosing_circle(points): smallest circle containing every point, points non-empty
 * tangents_from_point(c, p): tangency points of the lines through p touching c (r > 0), none if p is inside, p if on c
 *
 * Notes:
 *   - A crossing counts as 1 tangent point when its half chord is under sqrt(EPS) r, the smaller r for two circles
 *   - An r = 0 circle meets a line only through its center, and a circle of radius R only within EPS R of its boundary
 *   - Of 2 intersection or tangency points, the first lies left of the line from the first center to the second or p
 *   - common_tangents gives 0 lines nested, 1 internally tangent, 2 overlapping, 3 externally tangent, 4 apart
 *   - common_tangents gives none for identical circles, a line whose points coincide is perpendicular to the centers
 *   - Verified with |coordinates|, radii <= 1e4
 *
***/

#include <cassert>
#include <bits/stdtr1c++.h>

using namespace std;

using Float = long double;

const Float EPS = 1e-12L;
const Float PI = acosl(-1.0L);

struct Point{
    Float x, y;

    Point operator+(const Point& p) const{
        return {x + p.x, y + p.y};
    }

    Point operator-(const Point& p) const{
        return {x - p.x, y - p.y};
    }

    Point operator*(Float k) const{
        return {x * k, y * k};
    }

    Point operator/(Float k) const{
        return {x / k, y / k};
    }

    Float dot(const Point& p) const{
        return x * p.x + y * p.y;
    }

    Float cross(const Point& p) const{
        return x * p.y - y * p.x;
    }

    Float norm2() const{
        return x * x + y * y;
    }

    Float norm() const{
        return sqrtl(norm2());
    }

    Point perp() const{
        return {-y, x};
    }
};

struct Circle{
    Point center;
    Float r;
};

Float circle_circle_area(const Circle& a, const Circle& b){
    Float d = (a.center - b.center).norm(), r = min(a.r, b.r);
    if (d >= a.r + b.r) return 0;
    if (d <= fabsl(a.r - b.r)) return PI * r * r;

    Float alpha = acosl(clamp((d * d + a.r * a.r - b.r * b.r) / (2 * d * a.r), (Float)-1, (Float)1));
    Float beta = acosl(clamp((d * d + b.r * b.r - a.r * a.r) / (2 * d * b.r), (Float)-1, (Float)1));
    return a.r * a.r * (alpha - sinl(2 * alpha) / 2) + b.r * b.r * (beta - sinl(2 * beta) / 2);
}

vector<Point> circle_circle_intersection(const Circle& a, const Circle& b){
    Point d = b.center - a.center;
    Float d2 = d.norm2(), sum = a.r + b.r, dif = a.r - b.r, lo = min(a.r, b.r), hi = max(a.r, b.r);
    if (d2 == 0) return {};

    /// Tangent when the half chord is under sqrt(EPS) lo; the EPS^2 term keeps r = 0 at an EPS relative distance
    Float h2 = (sum * sum - d2) * (d2 - dif * dif) / (4 * d2), tol = EPS * (lo * lo + EPS * hi * hi);
    if (h2 < -tol) return {};

    /// dif * sum, not a.r^2 - b.r^2, which cancels when the centers are much closer than the radii
    Point mid = a.center + d * ((d2 + dif * sum) / (2 * d2));
    if (h2 <= tol) return {mid};

    Point h = d.perp() * sqrtl(h2 / d2);
    return {mid + h, mid - h};
}

vector<Point> circle_line_intersection(const Circle& c, const Point& a, const Point& b){
    Point ab = b - a;
    Float len2 = ab.norm2(), s = ab.cross(c.center - a);
    Float h2 = c.r * c.r * len2 - s * s, tol = EPS * c.r * c.r * len2;

    if (h2 < -tol) return {};

    Point foot = a + ab * (ab.dot(c.center - a) / len2);
    if (h2 <= tol) return {foot};

    Point h = ab * (sqrtl(h2) / len2);
    return {foot - h, foot + h};
}

Float circle_polygon_area(const Circle& c, const vector<Point>& poly){
    Float half_r2 = c.r * c.r / 2, res = 0;
    auto angle = [](const Point& p, const Point& q){ return atan2l(p.cross(q), p.dot(q)); };

    /// Signed area of the circle intersected with the triangle (center, p, q), center at the origin
    auto sector = [&](const Point& p, const Point& q) -> Float{
        Point d = q - p;
        Float len2 = d.norm2();
        if (len2 == 0) return 0;

        Float a = d.dot(p) / len2, b = (p.norm2() - c.r * c.r) / len2, det = a * a - b;
        if (det <= 0) return angle(p, q) * half_r2;

        Float s = -a - sqrtl(det), t = -a + sqrtl(det);
        if (t < 0 || s >= 1) return angle(p, q) * half_r2;
        if (s <= 0 && t >= 1) return p.cross(q) / 2;

        Point u = p + d * max(s, (Float)0), v = p + d * min(t, (Float)1);
        return angle(p, u) * half_r2 + u.cross(v) / 2 + angle(v, q) * half_r2;
    };

    for (int i = 0, n = poly.size(); i < n; i++) res += sector(poly[i] - c.center, poly[(i + 1) % n] - c.center);
    return fabsl(res);
}

Float circle_union_area(const vector<Circle>& circles){
    /// A point of the unit circle with a key that grows with its angle in [0, 2 pi) and spans [0, 4)
    struct End{
        Point dir;
        Float key;

        End(const Point& p) : dir(p){
            Float t = p.y / (fabsl(p.x) + fabsl(p.y));
            key = p.x >= 0 ? (p.y >= 0 ? t : 4 + t) : 2 - t;
        }
    };

    int n = circles.size();
    Float res = 0;
    End zero(Point{1, 0}), full = zero;
    full.key = 4;

    for (int i = 0; i < n; i++){
        const Circle& c = circles[i];
        bool hidden = c.r <= 0;
        vector<pair<End, End>> covered;
        for (int j = 0; j < n && !hidden; j++){
            const Circle& o = circles[j];
            Point v = o.center - c.center;
            Float d2 = v.norm2(), outer = (c.r + o.r) * (c.r + o.r), inner = (c.r - o.r) * (c.r - o.r);
            if (j == i || d2 >= outer) continue;
            if (d2 <= inner){
                /// Of identical circles only the first one counts, otherwise each would hide the other
                if (o.r > c.r || (o.r == c.r && j < i)) hidden = true;
                continue;
            }

            /// Cosine and sine of the arc's half angle times 2 r d, in product forms that do not cancel near tangency
            Float cosine = d2 + (c.r - o.r) * (c.r + o.r), sine = sqrtl((outer - d2) * (d2 - inner)), scale = 1 / (2 * c.r * d2);
            End lo((v * cosine - v.perp() * sine) * scale), hi((v * cosine + v.perp() * sine) * scale);

            /// The arc passes angle 0 exactly when its end sorts before its start
            if (lo.key <= hi.key) covered.push_back({lo, hi});
            else covered.push_back({lo, full}), covered.push_back({zero, hi});
        }
        if (hidden) continue;

        /// Green's theorem: the arc from s to t adds half the integral of x dy - y dx along it
        auto angle = [](const End& e){
            Float a = atan2l(e.dir.y, e.dir.x);
            /// Branch on the key, not the sign of y, so 0, 2 pi and -0.0 land where the sort put them
            return e.key >= 2 && a <= 0 ? a + 2 * PI : a;
        };
        auto arc = [&](const End& s, const End& t){
            Point delta = t.dir - s.dir;
            return (c.r * c.r * (angle(t) - angle(s)) + c.center.x * c.r * delta.y - c.center.y * c.r * delta.x) / 2;
        };

        sort(covered.begin(), covered.end(), [](const auto& a, const auto& b){ return a.first.key < b.first.key; });
        End from = zero;
        for (auto& [lo, hi] : covered){
            if (lo.key > from.key) res += arc(from, lo);
            if (hi.key > from.key) from = hi;
        }
        if (from.key < 4) res += arc(from, full);
    }

    return res;
}

Circle circumcircle(const Point& a, const Point& b, const Point& c){
    Point u = b - a, v = c - a;
    Point center = a + (v * u.norm2() - u * v.norm2()).perp() / (v.cross(u) * 2);
    return {center, max({(center - a).norm(), (center - b).norm(), (center - c).norm()})};
}

vector<pair<Point, Point>> common_tangents(const Circle& a, const Circle& b){
    vector<pair<Point, Point>> res;
    Point d = b.center - a.center;
    Float d2 = d.norm2();

    if (d2 == 0) return res;

    /// A negated radius puts the tangency point on the far side of b, turning outer tangents into inner ones
    for (Float rb : {b.r, -b.r}){
        Float dr = a.r - rb, h2 = d2 - dr * dr;
        if (h2 < -EPS * d2) continue;

        Float h = h2 <= EPS * d2 ? 0 : sqrtl(h2);
        for (int sign : {1, -1}){
            Point v = (d * dr + d.perp() * (h * sign)) / d2;
            res.push_back({a.center + v * a.r, b.center + v * rb});
            if (h == 0) break;
        }
    }

    return res;
}

pair<int, Point> max_circle_cover(const vector<Point>& points, Float r){
    int n = points.size(), best = 0;
    Point center{0, 0};

    for (int i = 0; i < n; i++){
        int count = 0;
        vector<pair<Float, int>> events;
        for (int j = 0; j < n; j++){
            Point v = points[j] - points[i];
            Float d2 = v.norm2();
            if (d2 == 0){
                count++;
                continue;
            }
            if (d2 > 4 * r * r * (1 + EPS)) continue;

            /// Centers at distance r from points[i] that also cover points[j], widened by EPS for boundary ties
            Float mid = atan2l(v.y, v.x), half = atan2l(sqrtl(max((Float)0, 4 * r * r - d2)), sqrtl(d2));
            Float lo = mid - half - EPS, hi = mid + half + EPS;
            if (lo < 0) lo += 2 * PI, hi += 2 * PI;
            events.push_back({lo, -1});
            events.push_back({min(hi, 2 * PI), 1});
            if (hi > 2 * PI) events.push_back({0, -1}), events.push_back({hi - 2 * PI, 1});
        }

        /// -1 opens an interval, so at equal angles it sorts before the closing +1
        sort(events.begin(), events.end());
        Float at = 0;
        int most = count;
        for (auto [angle, type] : events){
            count -= type;
            if (count > most) most = count, at = angle;
        }
        if (most > best) best = most, center = points[i] + Point{cosl(at), sinl(at)} * r;
    }

    return {best, center};
}

Circle minimum_enclosing_circle(vector<Point> points){
    assert(!points.empty());
    shuffle(points.begin(), points.end(), mt19937(chrono::steady_clock::now().time_since_epoch().count()));

    int n = points.size();
    Circle c{points[0], 0};
    auto outside = [&](const Point& p){ return (p - c.center).norm() > c.r * (1 + EPS); };
    for (int i = 1; i < n; i++){
        if (!outside(points[i])) continue;
        c = {points[i], 0};
        for (int j = 0; j < i; j++){
            if (!outside(points[j])) continue;
            /// A rounded midpoint radius could leave pi outside and pass a degenerate triple to circumcircle (NaN)
            Point mid = (points[i] + points[j]) / 2;
            c = {mid, max((mid - points[i]).norm(), (mid - points[j]).norm())};
            for (int k = 0; k < j; k++){
                if (outside(points[k])) c = circumcircle(points[i], points[j], points[k]);
            }
        }
    }

    return c;
}

vector<Point> tangents_from_point(const Circle& c, const Point& p){
    Point d = p - c.center;
    Float d2 = d.norm2(), r2 = c.r * c.r;
    if (d2 < r2 * (1 - EPS)) return {};
    if (d2 <= r2 * (1 + EPS)) return {p};

    Point foot = c.center + d * (r2 / d2), h = d.perp() * (c.r * sqrtl(d2 - r2) / d2);
    return {foot + h, foot - h};
}

int main(){
    auto near = [](const Point& p, Float x, Float y){ return fabsl(p.x - x) < 1e-9 && fabsl(p.y - y) < 1e-9; };

    /// Where a line or a second circle crosses a circle
    vector<Point> pts = circle_line_intersection({{0, 0}, 5}, {-10, 3}, {10, 3});
    assert(near(pts[0], -4, 3));                               /// ordered from a towards b
    assert(near(pts[1], 4, 3));
    assert(circle_line_intersection({{0, 0}, 5}, {10, 5}, {-10, 5}).size() == 1);  /// tangent at (0, 5)

    pts = circle_circle_intersection({{0, 0}, 5}, {{8, 0}, 5});
    assert(near(pts[0], 4, 3));                                /// left of the line from the first center
    assert(near(pts[1], 4, -3));

    /// Tangents from a point and common tangents of two circles
    pts = tangents_from_point({{0, 0}, 3}, {5, 0});
    assert(near(pts[0], 1.8, 2.4));
    assert(near(pts[1], 1.8, -2.4));
    assert(tangents_from_point({{0, 0}, 3}, {1, 1}).empty());  /// p is inside

    auto tangents = common_tangents({{0, 0}, 1}, {{4, 0}, 1});
    assert(tangents.size() == 4);                              /// apart: 2 outer and 2 inner
    assert(near(tangents[0].first, 0, 1));                     /// outer ones first
    assert(near(tangents[0].second, 4, 1));

    /// Circumcircle and smallest enclosing circle
    Circle c = circumcircle({0, 0}, {4, 0}, {0, 3});
    assert(near(c.center, 2, 1.5));                            /// the hypotenuse is a diameter
    assert(fabsl(c.r - 2.5) < 1e-9);

    c = minimum_enclosing_circle({{0, 0}, {2, 0}, {0, 2}, {2, 2}, {1, 1}});
    assert(near(c.center, 1, 1));
    assert(fabsl(c.r - sqrtl(2)) < 1e-9);

    /// Areas: circle and polygon, two circles, union
    vector<Point> square = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    assert(fabsl(circle_polygon_area({{0, 0}, 1}, square) - PI) < 1e-9);  /// the circle fits inside

    Float lens = 2 * PI / 3 - sqrtl(3) / 2;                    /// unit circles one radius apart
    assert(fabsl(circle_circle_area({{0, 0}, 1}, {{1, 0}, 1}) - lens) < 1e-9);
    assert(fabsl(circle_union_area({{{0, 0}, 1}, {{1, 0}, 1}}) - (2 * PI - lens)) < 1e-9);

    /// Best placement of a radius 2 circle over points
    auto [covered, at] = max_circle_cover({{0, 0}, {2, 0}, {4, 0}, {10, 10}}, 2);
    assert(covered == 3);
    assert(near(at, 2, 0));

    return 0;
}
