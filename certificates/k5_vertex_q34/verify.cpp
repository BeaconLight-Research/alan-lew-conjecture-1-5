// Exact integer twin of verify.py: rank-5 vertex-omission test for q = 3, 4 exterior facets.
// C++17, integer arithmetic only (no floating point anywhere).  Charges are in units of 1/256.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

using i128 = __int128;
using ll = long long;
using std::map;
using std::pair;
using std::set;
using std::string;
using std::vector;

static const ll NG = 256;

static string S(ll v) { return std::to_string(v); }

static ll tri(ll n) { return n * (n - 1) / 2; }
static ll fdiv2(ll x) { return x >= 0 ? x / 2 : -((-x + 1) / 2); }
static ll ipow_m1(ll e) { return (e & 1) ? -1 : 1; }

using Mat = vector<vector<i128>>;

// ---------------------------------------------------------------- exact inertia (order <= 4)
static i128 det3(i128 a, i128 b, i128 c, i128 d, i128 e, i128 f, i128 g, i128 h, i128 i) {
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
}
static i128 det4(const Mat& m) {
    i128 s = 0;
    for (int c = 0; c < 4; c++) {
        if (m[0][c] == 0) continue;
        i128 r[3][3];
        for (int i = 1; i < 4; i++) {
            int cc = 0;
            for (int j = 0; j < 4; j++) {
                if (j == c) continue;
                r[i - 1][cc++] = m[i][j];
            }
        }
        i128 t = det3(r[0][0], r[0][1], r[0][2], r[1][0], r[1][1], r[1][2], r[2][0], r[2][1], r[2][2]);
        s += (c & 1 ? -1 : 1) * m[0][c] * t;
    }
    return s;
}
static vector<i128> esyms(const Mat& m, int q) {
    if (q == 1) return {m[0][0]};
    if (q == 2) return {m[0][0] + m[1][1], m[0][0] * m[1][1] - m[0][1] * m[0][1]};
    if (q == 3) {
        i128 e1 = m[0][0] + m[1][1] + m[2][2];
        i128 e2 = m[0][0] * m[1][1] - m[0][1] * m[0][1] + m[0][0] * m[2][2] - m[0][2] * m[0][2] +
                  m[1][1] * m[2][2] - m[1][2] * m[1][2];
        i128 e3 = det3(m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2]);
        return {e1, e2, e3};
    }
    i128 e1 = m[0][0] + m[1][1] + m[2][2] + m[3][3];
    i128 e2 = 0, e3 = 0;
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++) e2 += m[i][i] * m[j][j] - m[i][j] * m[i][j];
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
            for (int k = j + 1; k < 4; k++)
                e3 += det3(m[i][i], m[i][j], m[i][k], m[j][i], m[j][j], m[j][k], m[k][i], m[k][j], m[k][k]);
    return {e1, e2, e3, det4(m)};
}
static int pos_count(const Mat& m) {
    int q = (int)m.size();
    if (q == 0) return 0;
    vector<i128> es = esyms(m, q);
    vector<i128> co;
    co.push_back(1);
    for (int k = 0; k < q; k++) co.push_back(((k + 1) % 2 == 0) ? es[k] : -es[k]);
    vector<i128> nz;
    for (auto c : co)
        if (c != 0) nz.push_back(c);
    int v = 0;
    for (size_t i = 0; i + 1 < nz.size(); i++)
        if ((nz[i] > 0) != (nz[i + 1] > 0)) v++;
    return v;
}
static i128 igcd(i128 a, i128 b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b != 0) { i128 t = a % b; a = b; b = t; }
    return a;
}
static i128 iabs(i128 a) { return a < 0 ? -a : a; }

static vector<vector<i128>> nullspace(const Mat& m) {
    int n = (int)m.size();
    Mat rows = m;
    vector<int> piv;
    int r = 0;
    for (int c = 0; c < n; c++) {
        int pr = -1;
        for (int i = r; i < n; i++)
            if (rows[i][c] != 0) { pr = i; break; }
        if (pr < 0) continue;
        std::swap(rows[r], rows[pr]);
        for (int i = 0; i < n; i++) {
            if (i != r && rows[i][c] != 0) {
                i128 f1 = rows[r][c], f2 = rows[i][c];
                for (int x = 0; x < n; x++) rows[i][x] = f1 * rows[i][x] - f2 * rows[r][x];
            }
        }
        piv.push_back(c);
        r++;
    }
    vector<int> freec;
    for (int c = 0; c < n; c++)
        if (std::find(piv.begin(), piv.end(), c) == piv.end()) freec.push_back(c);
    vector<vector<i128>> basis;
    for (int f : freec) {
        i128 lcm = 1;
        for (size_t i = 0; i < piv.size(); i++) {
            i128 ap = iabs(rows[i][piv[i]]);
            lcm = lcm * ap / igcd(lcm, ap);
        }
        vector<i128> v(n, 0);
        v[f] = lcm;
        for (size_t i = 0; i < piv.size(); i++) v[piv[i]] = -rows[i][f] * (lcm / rows[i][piv[i]]);
        basis.push_back(v);
    }
    return basis;
}
static pair<int, int> rank_and_posker(const Mat& W, const Mat& VP) {
    int q = (int)W.size();
    auto ns = nullspace(W);
    int rank = q - (int)ns.size();
    if (ns.empty()) return {rank, 0};
    int kd = (int)ns.size();
    Mat K(kd, vector<i128>(kd, 0));
    for (int a = 0; a < kd; a++)
        for (int b = 0; b < kd; b++) {
            i128 s = 0;
            for (int i = 0; i < q; i++)
                for (int j = 0; j < q; j++) s += ns[a][i] * VP[i][j] * ns[b][j];
            K[a][b] = s;
        }
    return {rank, pos_count(K)};
}

// ---------------------------------------------------------------- charge of one component
static void vp_matrix(ll k, ll d, ll j, ll e, const vector<vector<ll>>& E, const vector<vector<ll>>& H, ll& p, Mat& VP) {
    int q = (int)E.size();
    ll x0 = d + k - 1, w = d + 2, a = d + j;
    p = w + x0 - e;
    VP.assign(q, vector<i128>(q, 0));
    for (int i = 0; i < q; i++)
        for (int jj = 0; jj < q; jj++)
            VP[i][jj] = (i == jj ? p * (x0 - a) - w * x0 : 0) + w * E[i][jj] + H[i][jj];
}
static int level_neg(int q, ll p, ll n, const Mat& VP, const vector<vector<ll>>& W) {
    Mat G(q, vector<i128>(q, 0));
    for (int i = 0; i < q; i++)
        for (int jj = 0; jj < q; jj++) {
            i128 v = (i == jj ? (i128)p * n * n : 0) - (i128)n * NG * VP[i][jj] - (i128)NG * NG * W[i][jj];
            G[i][jj] = -v;
        }
    return pos_count(G);
}
static ll charge(ll k, ll d, ll j, ll e, const vector<vector<ll>>& E, const vector<vector<ll>>& H,
                 const vector<vector<ll>>& W) {
    int q = (int)E.size();
    ll p;
    Mat VP;
    vp_matrix(k, d, j, e, E, H, p, VP);
    Mat Wm(q, vector<i128>(q, 0));
    for (int i = 0; i < q; i++)
        for (int jj = 0; jj < q; jj++) Wm[i][jj] = W[i][jj];
    auto rp = rank_and_posker(Wm, VP);
    int n0 = rp.first + rp.second;
    if (n0 == 0) return 0;
    map<ll, int> cache;
    auto N = [&](ll n) -> int {
        if (n == 0) return n0;
        auto it = cache.find(n);
        if (it == cache.end()) it = cache.emplace(n, level_neg(q, p, n, VP, W)).first;
        return it->second;
    };
    ll hi = 1;
    while (N(hi) > 0) hi *= 2;
    ll total = 0, top = hi;
    for (int kk = 1; kk <= n0; kk++) {
        ll lo = 0, up = top;
        while (up - lo > 1) {
            ll mid = (lo + up) / 2;
            if (N(mid) >= kk) lo = mid; else up = mid;
        }
        total += 1 + lo;
        top = up;
    }
    return total;
}

// ---------------------------------------------------------------- singleton / adjacent pair (closed forms)
static int neg2(ll m00, ll m01, ll m11) {
    ll det = m00 * m11 - m01 * m01, tr = m00 + m11;
    if (det > 0) return tr < 0 ? 2 : 0;
    if (det < 0) return 1;
    return tr < 0 ? 1 : 0;
}
static int pos2(ll m00, ll m01, ll m11) { return neg2(-m00, -m01, -m11); }

static ll charge_single(ll k, ll d, ll j, ll h) {
    ll x0 = d + k - 1, e = d + 1, w = d + 2, p = w + x0 - e, a = d + j;
    ll uu = h * (d + 1 - h);
    ll vp = p * (x0 - a) + w * (e - x0) + h;
    ll tot = (uu != 0) ? 1 : (vp > 0 ? 1 : 0);
    ll n = 1;
    while (true) {
        ll c = p * (n + NG * (a - x0));
        ll g = n * (c + NG * (w * (x0 - e) - h)) - NG * NG * uu;
        if (g >= 0) break;
        tot++;
        n++;
    }
    return tot;
}
static ll charge_pair(ll k, ll d, ll j, ll b0, ll i, ll jj, ll l, ll e_pair) {
    ll x0 = d + k - 1, w = d + 2, p = w + x0 - e_pair, a = d + j, ed = d + 1;
    ll h1 = b0 + i, h2 = b0 + jj;
    ll off = (b0 == 0) ? l : d - i - jj + l;
    ll u00 = h1 * (d + 1 - h1), u01 = off, u11 = h2 * (d + 1 - h2);
    ll vp0 = p * (x0 - a) + w * (ed - x0) + h1, vp1 = w * 1 + b0, vp2 = p * (x0 - a) + w * (ed - x0) + h2;
    ll det = u00 * u11 - u01 * u01, tot;
    if (det > 0) tot = 2;
    else if (u00 == 0 && u01 == 0 && u11 == 0) tot = pos2(vp0, vp1, vp2);
    else {
        ll v0, v1;
        if (u00 != 0 || u01 != 0) { v0 = u01; v1 = -u00; } else { v0 = u11; v1 = -u01; }
        ll qf = vp0 * v0 * v0 + 2 * vp1 * v0 * v1 + vp2 * v1 * v1;
        tot = 1 + (qf > 0 ? 1 : 0);
    }
    ll n = 1;
    while (true) {
        ll c = p * (n + NG * (a - x0));
        ll g0 = n * (c + NG * (w * (x0 - ed) - h1)) - NG * NG * u00;
        ll g1 = n * NG * (-w * 1 - b0) - NG * NG * u01;
        ll g2 = n * (c + NG * (w * (x0 - ed) - h2)) - NG * NG * u11;
        int cnt = neg2(g0, g1, g2);
        if (cnt == 0) break;
        tot += cnt;
        n++;
    }
    return tot;
}
static ll single_max(ll k, ll d, ll j) {
    ll best = 0;
    for (ll h = 0; h < d + 2; h++) best = std::max(best, charge_single(k, d, j, h));
    return best;
}
static ll pair_max(ll k, ll d, ll j, ll e_pair) {
    ll best = 0;
    for (ll b0 = 0; b0 < 2; b0++)
        for (ll i = 0; i <= d; i++)
            for (ll jj = i; jj <= d; jj++) {
                ll lo = std::max<ll>(0, i + jj - d), hi = std::min(i, jj);
                for (ll l = lo; l <= hi; l++) best = std::max(best, charge_pair(k, d, j, b0, i, jj, l, e_pair));
            }
    return best;
}

// ---------------------------------------------------------------- facet-set geometries
static int perm_mask(const vector<int>& perm, int mask, int q) {
    int r = 0;
    for (int a = 0; a < q; a++)
        if ((mask >> a) & 1) r |= 1 << perm[a];
    return r;
}
static vector<vector<int>> all_perms(int q) {
    vector<int> p(q);
    for (int i = 0; i < q; i++) p[i] = i;
    vector<vector<int>> res;
    do { res.push_back(p); } while (std::next_permutation(p.begin(), p.end()));
    return res;
}
using Key = vector<pair<int, int>>;
static Key canon_key(int q, const Key& pats) {
    Key best;
    bool have = false;
    for (auto& perm : all_perms(q)) {
        Key items;
        for (auto& mc : pats) items.push_back({perm_mask(perm, mc.first, q), mc.second});
        std::sort(items.begin(), items.end());
        if (!have || items < best) { best = items; have = true; }
    }
    return best;
}
static vector<Key> enum_geoms(int q) {
    vector<int> masks;
    for (int m = 1; m < (1 << q) - 1; m++) masks.push_back(m);
    set<Key> found;
    for (int t = 1; t < q; t++) {
        vector<Key> out;
        vector<int> counts, tcount(q, 0);
        // recursion
        struct R {
            int q, t;
            const vector<int>& masks;
            vector<Key>& out;
            void rec(size_t i, vector<int>& counts, vector<int>& tcount) {
                if (i == masks.size()) {
                    for (int x : tcount)
                        if (x != t) return;
                    Key k;
                    for (size_t z = 0; z < masks.size(); z++)
                        if (counts[z]) k.push_back({masks[z], counts[z]});
                    out.push_back(k);
                    return;
                }
                int mk = masks[i], maxc = t;
                for (int a = 0; a < q; a++)
                    if ((mk >> a) & 1) maxc = std::min(maxc, t - tcount[a]);
                for (int c = 0; c <= maxc; c++) {
                    vector<int> nt = tcount;
                    for (int a = 0; a < q; a++)
                        if ((mk >> a) & 1) nt[a] += c;
                    counts.push_back(c);
                    rec(i + 1, counts, nt);
                    counts.pop_back();
                }
            }
        } r{q, t, masks, out};
        r.rec(0, counts, tcount);
        for (auto& pats : out) {
            vector<int> labmask;
            for (auto& mc : pats)
                for (int c = 0; c < mc.second; c++) labmask.push_back(mc.first);
            vector<set<int>> Ts(q);
            for (int a = 0; a < q; a++)
                for (size_t i = 0; i < labmask.size(); i++)
                    if ((labmask[i] >> a) & 1) Ts[a].insert((int)i);
            set<set<int>> distinct(Ts.begin(), Ts.end());
            if ((int)distinct.size() < q) continue;
            vector<int> seen = {0}, stack = {0};
            while (!stack.empty()) {
                int x = stack.back();
                stack.pop_back();
                for (int y = 0; y < q; y++) {
                    if (y == x || std::find(seen.begin(), seen.end(), y) != seen.end()) continue;
                    int inter = 0;
                    for (int v : Ts[x]) inter += Ts[y].count(v);
                    if (inter == t - 1) { seen.push_back(y); stack.push_back(y); }
                }
            }
            if ((int)seen.size() < q) continue;
            found.insert(canon_key(q, pats));
        }
    }
    return vector<Key>(found.begin(), found.end());
}

using IMat = vector<vector<ll>>;
struct Adj { int a, b, al, be; };
struct D2 { int a, b; vector<int> Da, Db; };

struct Geo {
    int q = 0;
    ll d = 0;
    Key key;
    vector<int> lm;
    int n0 = 0;
    bool valid = false;
    vector<vector<int>> facets;
    vector<vector<int>> member;   // member[a][label]
    vector<vector<int>> rho;      // rho[a][label]
    vector<Adj> adj;
    vector<D2> d2;
    vector<int> eps;
    vector<pair<int, int>> vars;
    map<pair<int, int>, pair<int, int>> par;
    vector<pair<int, int>> classes;
    map<pair<int, int>, int> cidx;
    IMat E;
    int nlab = 0;

    pair<int, int> find(pair<int, int> x) const {
        while (par.at(x) != x) x = par.at(x);
        return x;
    }
    Geo(int q_, const Key& key_, ll d_) : q(q_), d(d_), key(key_) {
        for (auto& mc : key)
            for (int c = 0; c < mc.second; c++) lm.push_back(mc.first);
        int t = 0;
        for (int mk : lm)
            if (mk & 1) t++;
        n0 = (int)(d + 1 - (ll)lm.size() + t);
        valid = n0 >= 0;
        if (!valid) return;
        nlab = n0 + (int)lm.size();
        facets.assign(q, {});
        member.assign(q, vector<int>(nlab, 0));
        rho.assign(q, vector<int>(nlab, -1));
        for (int a = 0; a < q; a++) {
            for (int y = 0; y < n0; y++) facets[a].push_back(y);
            for (size_t i = 0; i < lm.size(); i++)
                if (!((lm[i] >> a) & 1)) facets[a].push_back(n0 + (int)i);
            for (size_t i = 0; i < facets[a].size(); i++) {
                member[a][facets[a][i]] = 1;
                rho[a][facets[a][i]] = (int)i;
            }
        }
        for (int a = 0; a < q; a++)
            for (int b = a + 1; b < q; b++) {
                vector<int> Da, Db;
                for (int l = 0; l < nlab; l++) {
                    if (member[a][l] && !member[b][l]) Da.push_back(l);
                    if (member[b][l] && !member[a][l]) Db.push_back(l);
                }
                if (Da.size() == 1) adj.push_back({a, b, Da[0], Db[0]});
                else if (Da.size() == 2) d2.push_back({a, b, Da, Db});
            }
        for (auto& x : adj) eps.push_back((int)ipow_m1(rho[x.a][x.al] + rho[x.b][x.be]));
        for (int a = 0; a < q; a++)
            for (int z : facets[a])
                if (z >= n0) vars.push_back({a, z});
        for (auto& v : vars) par[v] = v;
        for (auto& x : adj) {
            auto ra = find({x.a, x.al}), rb = find({x.b, x.be});
            if (ra != rb) {
                if (ra < rb) par[rb] = ra; else par[ra] = rb;
            }
        }
        set<pair<int, int>> cs;
        for (auto& v : vars) cs.insert(find(v));
        classes.assign(cs.begin(), cs.end());
        for (size_t i = 0; i < classes.size(); i++) cidx[classes[i]] = (int)i;
        E.assign(q, vector<ll>(q, 0));
        for (int a = 0; a < q; a++) E[a][a] = d + 1;
        for (size_t i = 0; i < adj.size(); i++) E[adj[i].a][adj[i].b] = E[adj[i].b][adj[i].a] = eps[i];
    }
    int bitof(const vector<int>& bits, int a, int z) const { return bits[cidx.at(find({a, z}))]; }
    int nc_bits(const vector<int>& bits, int a) const {
        int s = 0;
        for (int z : facets[a])
            if (z >= n0) s += bitof(bits, a, z);
        return s;
    }
    ll noncore_term(const vector<int>& bits, const Adj& x) const {
        ll tot = 0;
        for (int y = 0; y < nlab; y++) {
            if (!(member[x.a][y] && member[x.b][y]) || y < n0) continue;
            int lo = std::min(x.al, y), hi = std::max(x.al, y);
            ll ua = ipow_m1(rho[x.a][lo] + rho[x.a][hi]) * (bitof(bits, x.a, hi) - bitof(bits, x.a, lo));
            lo = std::min(x.be, y);
            hi = std::max(x.be, y);
            ll ub = ipow_m1(rho[x.b][lo] + rho[x.b][hi]) * (bitof(bits, x.b, hi) - bitof(bits, x.b, lo));
            tot += ua * ub;
        }
        return tot;
    }
    ll d2_term(const vector<int>& bits, const D2& x) const {
        int lo = x.Da[0], hi = x.Da[1];
        ll ua = ipow_m1(rho[x.a][lo] + rho[x.a][hi]) * (bitof(bits, x.a, hi) - bitof(bits, x.a, lo));
        lo = x.Db[0];
        hi = x.Db[1];
        ll ub = ipow_m1(rho[x.b][lo] + rho[x.b][hi]) * (bitof(bits, x.b, hi) - bitof(bits, x.b, lo));
        return ua * ub;
    }
    void evaluate(const vector<int>& bits, const vector<ll>& m, const vector<ll>& m2, IMat& Eo, IMat& H, IMat& W) const {
        H.assign(q, vector<ll>(q, 0));
        W.assign(q, vector<ll>(q, 0));
        vector<ll> h(q);
        for (int a = 0; a < q; a++) {
            h[a] = m[a] + nc_bits(bits, a);
            H[a][a] = h[a];
            W[a][a] = h[a] * (d + 1 - h[a]);
        }
        for (size_t i = 0; i < adj.size(); i++) {
            const Adj& x = adj[i];
            ll bb = bitof(bits, x.a, x.al);
            H[x.a][x.b] = H[x.b][x.a] = eps[i] * bb;
            ll C = n0 * bb - bb * (m[x.a] + m[x.b]) + m2[i];
            ll tot = eps[i] * C + noncore_term(bits, x);
            W[x.a][x.b] = W[x.b][x.a] = tot;
        }
        for (auto& x : d2) W[x.a][x.b] = W[x.b][x.a] = d2_term(bits, x);
        Eo = E;
    }
};

static ll tight_e(const Geo& g) {
    ll e = g.d;
    int q = g.q;
    while (true) {
        Mat M(q, vector<i128>(q, 0));
        for (int i = 0; i < q; i++)
            for (int j = 0; j < q; j++) M[i][j] = g.E[i][j] - (i == j ? e : 0);
        if (pos_count(M) == 0) break;
        e++;
    }
    return e;
}

// ---------------------------------------------------------------- explicit chain complex (independent check)
using Chain = map<vector<int>, ll>;
static void explicit_gram(const vector<vector<int>>& facets, const set<vector<int>>& selected, IMat& E, IMat& H, IMat& W) {
    int q = (int)facets.size();
    vector<Chain> dF(q), cC(q), U(q);
    for (int a = 0; a < q; a++) {
        const vector<int>& F = facets[a];
        for (size_t i = 0; i < F.size(); i++) {
            vector<int> r;
            for (size_t x = 0; x < F.size(); x++)
                if (x != i) r.push_back(F[x]);
            ll sg = (i & 1) ? -1 : 1;
            dF[a][r] = sg;
            if (selected.count(r)) cC[a][r] = sg;
        }
        for (auto& kv : cC[a]) {
            const vector<int>& L = kv.first;
            for (size_t i = 0; i < L.size(); i++) {
                vector<int> r;
                for (size_t x = 0; x < L.size(); x++)
                    if (x != i) r.push_back(L[x]);
                U[a][r] += kv.second * ((i & 1) ? -1 : 1);
            }
        }
    }
    auto gram_of = [&](const vector<Chain>& cols) {
        IMat G(q, vector<ll>(q, 0));
        for (int a = 0; a < q; a++)
            for (int b = 0; b < q; b++) {
                ll s = 0;
                for (auto& kv : cols[b]) {
                    auto it = cols[a].find(kv.first);
                    if (it != cols[a].end()) s += it->second * kv.second;
                }
                G[a][b] = s;
            }
        return G;
    };
    E = gram_of(dF);
    H = gram_of(cC);
    W = gram_of(U);
}
static set<vector<int>> explicit_selection(const Geo& g, const vector<int>& bits, const vector<vector<int>>& coresel) {
    set<vector<int>> sel;
    for (int a = 0; a < g.q; a++) {
        const vector<int>& F = g.facets[a];
        for (int z : F) {
            int on = (z < g.n0) ? coresel[a][z] : g.bitof(bits, a, z);
            if (on) {
                vector<int> r;
                for (int x : F)
                    if (x != z) r.push_back(x);
                sel.insert(r);
            }
        }
    }
    return sel;
}

// ---------------------------------------------------------------- realizability of core overlap data
struct Realizer {
    int q;
    vector<int> classes, masks, res;
    bool rec(size_t i, const vector<ll>& rem) {
        if (i == classes.size()) {
            for (ll r : rem)
                if (r != 0) return false;
            return true;
        }
        int c = classes[i];
        vector<int> idx;
        for (size_t t = 0; t < masks.size(); t++)
            if ((c & masks[t]) == masks[t]) idx.push_back((int)t);
        ll mx = rem[idx[0]];
        for (int t : idx) mx = std::min(mx, rem[t]);
        for (ll v = mx; v >= 0; v--) {
            vector<ll> nr = rem;
            for (int t : idx) nr[t] -= v;
            bool ok = true;
            for (size_t t = 0; t < masks.size(); t++) {
                if (nr[t] < 0) { ok = false; break; }
                if (nr[t] > 0) {
                    bool any_ = false;
                    for (size_t x = i + 1; x < classes.size(); x++)
                        if ((classes[x] & masks[t]) == masks[t]) { any_ = true; break; }
                    if (!any_) { ok = false; break; }
                }
            }
            if (ok) {
                res[c] = (int)v;
                if (rec(i + 1, nr)) return true;
            }
        }
        res[c] = 0;
        return false;
    }
};
static bool realize(int q, int n0, const vector<ll>& m, const vector<pair<int, int>>& adjpairs, const vector<ll>& m2,
                    vector<int>& N) {
    Realizer R;
    R.q = q;
    vector<ll> rem;
    for (int a = 0; a < q; a++) { R.masks.push_back(1 << a); rem.push_back(m[a]); }
    for (size_t i = 0; i < adjpairs.size(); i++) {
        R.masks.push_back((1 << adjpairs[i].first) | (1 << adjpairs[i].second));
        rem.push_back(m2[i]);
    }
    R.masks.push_back(0);
    rem.push_back(n0);
    for (int c = 0; c < (1 << q); c++) R.classes.push_back(c);
    std::stable_sort(R.classes.begin(), R.classes.end(),
                     [](int x, int y) { return __builtin_popcount(x) > __builtin_popcount(y); });
    R.res.assign(1 << q, 0);
    if (R.rec(0, rem)) { N = R.res; return true; }
    return false;
}
static vector<vector<int>> core_selection_from_classes(int q, int n0, const vector<int>& N) {
    vector<vector<int>> cs(q, vector<int>(n0, 0));
    int y = 0;
    for (int c = 0; c < (1 << q); c++)
        for (int t = 0; t < N[c]; t++) {
            for (int a = 0; a < q; a++) cs[a][y] = (c >> a) & 1;
            y++;
        }
    return cs;
}

// ---------------------------------------------------------------- branch and bound over core overlap data
using PermMp = pair<vector<int>, vector<int>>;
static vector<PermMp> aut_class_perms(const Geo& g) {
    int q = g.q, n0 = g.n0;
    for (auto& mc : g.key)
        if (mc.second != 1) { std::fprintf(stderr, "pattern multiplicity\n"); std::exit(2); }
    map<int, int> mask2lab;
    for (size_t i = 0; i < g.lm.size(); i++) mask2lab[g.lm[i]] = n0 + (int)i;
    vector<PermMp> out;
    for (auto& perm : all_perms(q)) {
        bool ok = true;
        for (auto& mc : g.key)
            if (!mask2lab.count(perm_mask(perm, mc.first, q))) { ok = false; break; }
        if (!ok) continue;
        vector<int> mp;
        for (auto& c : g.classes) {
            int a = c.first, z = c.second;
            int p2 = perm_mask(perm, g.lm[z - n0], q);
            mp.push_back(g.cidx.at(g.find({perm[a], mask2lab[p2]})));
        }
        out.push_back({perm, mp});
    }
    return out;
}
static vector<vector<int>> sort_blocks(const Geo& g, const vector<int>& bv) {
    int q = g.q;
    set<vector<int>> stab;
    for (auto& pm : aut_class_perms(g)) {
        vector<int> img(bv.size(), 0);
        for (size_t i = 0; i < bv.size(); i++) img[pm.second[i]] = bv[i];
        if (img == bv) stab.insert(pm.first);
    }
    vector<int> par(q);
    for (int a = 0; a < q; a++) par[a] = a;
    auto find = [&](int x) { while (par[x] != x) x = par[x]; return x; };
    for (int a = 0; a < q; a++)
        for (int b = a + 1; b < q; b++) {
            vector<int> t(q);
            for (int i = 0; i < q; i++) t[i] = i;
            std::swap(t[a], t[b]);
            if (stab.count(t)) {
                int ra = find(a), rb = find(b);
                if (ra != rb) par[std::max(ra, rb)] = std::min(ra, rb);
            }
        }
    map<int, vector<int>> blocks;
    for (int a = 0; a < q; a++) blocks[find(a)].push_back(a);
    vector<vector<int>> res;
    for (auto& kv : blocks)
        if (kv.second.size() > 1) res.push_back(kv.second);
    return res;
}
static vector<vector<int>> bit_orbit_reps(const Geo& g) {
    auto pms = aut_class_perms(g);
    vector<vector<int>> cps;
    for (auto& pm : pms) cps.push_back(pm.second);
    int nb = (int)g.classes.size();
    vector<vector<int>> reps;
    for (int x = 0; x < (1 << nb); x++) {
        vector<int> bv(nb);
        for (int i = 0; i < nb; i++) bv[i] = (x >> (nb - 1 - i)) & 1;
        bool keep = true;
        for (auto& mp : cps) {
            vector<int> img(nb, 0);
            for (int i = 0; i < nb; i++) img[mp[i]] = bv[i];
            if (img < bv) { keep = false; break; }
        }
        if (keep) reps.push_back(bv);
    }
    return reps;
}
struct Tri { int ix, iy, iz, a, b, c; };
static vector<Tri> triangles(const Geo& g) {
    vector<pair<int, int>> pairs;
    for (auto& x : g.adj) pairs.push_back({x.a, x.b});
    auto idx = [&](int a, int b) {
        for (size_t i = 0; i < pairs.size(); i++)
            if (pairs[i].first == a && pairs[i].second == b) return (int)i;
        return -1;
    };
    vector<Tri> res;
    for (int a = 0; a < g.q; a++)
        for (int b = a + 1; b < g.q; b++)
            for (int c = b + 1; c < g.q; c++)
                if (idx(a, b) >= 0 && idx(a, c) >= 0 && idx(b, c) >= 0)
                    res.push_back({idx(a, b), idx(a, c), idx(b, c), a, b, c});
    return res;
}
using Box = vector<pair<ll, ll>>;
static bool tighten(const Geo& g, Box& m, Box& m2, const vector<Tri>& tris, const vector<pair<int, int>>& sp) {
    ll n0 = g.n0;
    for (int pass = 0; pass < 3; pass++) {
        bool ch = false;
        for (auto& ab : sp) {
            int a = ab.first, b = ab.second;
            if (m[a].first < m[b].first) { m[a].first = m[b].first; ch = true; }
            if (m[b].second > m[a].second) { m[b].second = m[a].second; ch = true; }
            if (m[a].first > m[a].second || m[b].first > m[b].second) return false;
        }
        for (size_t idx = 0; idx < g.adj.size(); idx++) {
            int a = g.adj[idx].a, b = g.adj[idx].b;
            ll lo = std::max<ll>(std::max<ll>(m2[idx].first, 0), m[a].first + m[b].first - n0);
            ll hi = std::min(std::min(m2[idx].second, m[a].second), m[b].second);
            if (lo > hi) return false;
            if (lo != m2[idx].first || hi != m2[idx].second) ch = true;
            m2[idx] = {lo, hi};
        }
        for (auto& t : tris) {
            pair<ll, ll>*X = &m2[t.ix], *Y = &m2[t.iy], *Z = &m2[t.iz];
            pair<ll, ll>* trip[3][3] = {{X, Y, Z}, {X, Z, Y}, {Y, Z, X}};
            pair<ll, ll>* ma[3] = {&m[t.a], &m[t.b], &m[t.c]};
            for (int s = 0; s < 3; s++) {
                pair<ll, ll>*P = trip[s][0], *Q = trip[s][1], *R = trip[s][2];
                ll nl = P->first + Q->first - ma[s]->second;
                if (nl > R->first) { R->first = nl; ch = true; }
                ll nh = R->second + ma[s]->second - Q->first;
                if (nh < P->second) { P->second = nh; ch = true; }
                nh = R->second + ma[s]->second - P->first;
                if (nh < Q->second) { Q->second = nh; ch = true; }
                if (P->first > P->second || Q->first > Q->second || R->first > R->second) return false;
            }
        }
        if (!ch) break;
    }
    return true;
}
static void box_matrices(const Geo& g, const vector<int>& bits, const Box& m, const Box& m2, bool slack, IMat& H, IMat& W) {
    int q = g.q;
    ll d = g.d, n0 = g.n0;
    H.assign(q, vector<ll>(q, 0));
    W.assign(q, vector<ll>(q, 0));
    ll half = (d + 1) / 2;
    for (int a = 0; a < q; a++) {
        ll nc = g.nc_bits(bits, a);
        ll hlo = m[a].first + nc, hhi = m[a].second + nc;
        H[a][a] = hhi;
        vector<ll> cands = {hlo, hhi};
        for (ll x : {half, d + 1 - half})
            if (hlo <= x && x <= hhi) cands.push_back(x);
        ll best = cands[0] * (d + 1 - cands[0]);
        for (ll h : cands) best = std::max(best, h * (d + 1 - h));
        W[a][a] = best;
    }
    vector<ll> rad(q, 0);
    for (size_t idx = 0; idx < g.adj.size(); idx++) {
        const Adj& x = g.adj[idx];
        int ee = g.eps[idx];
        ll bb = g.bitof(bits, x.a, x.al);
        H[x.a][x.b] = H[x.b][x.a] = ee * bb;
        ll lo2 = m2[idx].first, hi2 = m2[idx].second, clo, chi;
        if (bb) {
            clo = lo2 - (m[x.a].second + m[x.b].second) + n0;
            chi = hi2 - (m[x.a].first + m[x.b].first) + n0;
        } else { clo = lo2; chi = hi2; }
        ll nonc = g.noncore_term(bits, x), wlo, whi;
        if (ee > 0) { wlo = clo + nonc; whi = chi + nonc; }
        else { wlo = -chi + nonc; whi = -clo + nonc; }
        ll c = fdiv2(wlo + whi);
        ll r = std::max(whi - c, c - wlo);
        W[x.a][x.b] = W[x.b][x.a] = c;
        rad[x.a] += r;
        rad[x.b] += r;
    }
    for (auto& x : g.d2) W[x.a][x.b] = W[x.b][x.a] = g.d2_term(bits, x);
    if (slack)
        for (int a = 0; a < q; a++) W[a][a] += rad[a];
}

static ll g_nodes = 0;
static const ll MW = 100;
struct Witness {
    bool found = false;
    vector<int> bits;
    vector<ll> mm, mm2;
    vector<int> N;
    vector<pair<int, ll>> over;
};
struct BB {
    const Geo& g;
    const vector<int>& bits;
    ll e;
    const vector<ll>& budgets;
    const vector<Tri>& tris;
    ll k;
    bool slack;
    vector<pair<int, int>> adjpairs;
    vector<pair<int, int>> sp;
    bool rec(Box m, Box m2, const vector<int>& active, Witness& w) {
        g_nodes++;
        if (!tighten(g, m, m2, tris, sp)) return false;
        IMat Hb, Wb;
        box_matrices(g, bits, m, m2, slack, Hb, Wb);
        vector<pair<int, ll>> over;
        for (int j : active) {
            ll c = charge(k, g.d, j, e, g.E, Hb, Wb);
            if (c > budgets[j]) over.push_back({j, c});
        }
        if (over.empty()) return false;
        vector<int> act;
        for (auto& o : over) act.push_back(o.first);
        int q = g.q, na = (int)g.adj.size();
        bool have = false;
        std::tuple<ll, int, int> best;
        for (int a = 0; a < q; a++) {
            auto key = std::make_tuple(MW * (m[a].second - m[a].first), 0, a);
            if (!have || key > best) { best = key; have = true; }
        }
        for (int idx = 0; idx < na; idx++) {
            auto key = std::make_tuple(m2[idx].second - m2[idx].first, 1, idx);
            if (!have || key > best) { best = key; have = true; }
        }
        if (std::get<0>(best) == 0) {
            vector<ll> mm, mm2;
            for (int a = 0; a < q; a++) mm.push_back(m[a].first);
            for (int i = 0; i < na; i++) mm2.push_back(m2[i].first);
            vector<int> N;
            if (realize(q, g.n0, mm, adjpairs, mm2, N)) {
                w.found = true; w.bits = bits; w.mm = mm; w.mm2 = mm2; w.N = N; w.over = over;
                return true;
            }
            return false;
        }
        int typ = std::get<1>(best), idx = std::get<2>(best);
        ll lo = typ == 0 ? m[idx].first : m2[idx].first;
        ll hi = typ == 0 ? m[idx].second : m2[idx].second;
        ll mid = (lo + hi) / 2;
        ll halves[2][2] = {{mid + 1, hi}, {lo, mid}};
        for (int hsel = 0; hsel < 2; hsel++) {
            Box cm = m, cm2 = m2;
            if (typ == 0) cm[idx] = {halves[hsel][0], halves[hsel][1]};
            else cm2[idx] = {halves[hsel][0], halves[hsel][1]};
            if (rec(cm, cm2, act, w)) return true;
        }
        return false;
    }
};
static bool core_bb(const Geo& g, const vector<int>& bits, ll e, const vector<ll>& budgets, const vector<Tri>& tris,
                    ll k, bool slack, Witness& w) {
    BB bb{g, bits, e, budgets, tris, k, slack, {}, {}};
    for (auto& x : g.adj) bb.adjpairs.push_back({x.a, x.b});
    for (auto& blk : sort_blocks(g, bits))
        for (size_t i = 0; i + 1 < blk.size(); i++) bb.sp.push_back({blk[i], blk[i + 1]});
    Box m(g.q, {0, g.n0}), m2(g.adj.size(), {0, g.n0});
    return bb.rec(m, m2, {4, 3, 2, 1, 0}, w);
}

struct CompResult {
    bool valid = false;
    ll e = 0;
    size_t nreps = 0;
    Witness wit;
    ll nodes = 0;
};
static CompResult run_component(const Geo& g, int eMode, const vector<ll>& budgets, ll k, bool slack) {
    CompResult r;
    if (!g.valid) return r;
    r.valid = true;
    r.e = eMode == 0 ? tight_e(g) : g.d + g.q;
    auto tris = triangles(g);
    auto reps = bit_orbit_reps(g);
    r.nreps = reps.size();
    ll before = g_nodes;
    for (auto& bv : reps) {
        Witness w;
        if (core_bb(g, bv, r.e, budgets, tris, k, slack, w)) { r.wit = w; break; }
    }
    r.nodes = g_nodes - before;
    return r;
}

// ---------------------------------------------------------------- deterministic generator
struct Lcg {
    unsigned long long x;
    explicit Lcg(unsigned long long s) : x(s) {}
    int next(int n) {
        x = (x * 1103515245ULL + 12345ULL) % 2147483648ULL;
        return (int)((x / 65536ULL) % (unsigned long long)n);
    }
};

static string fmt_ll(const vector<ll>& xs) {
    string s;
    for (size_t i = 0; i < xs.size(); i++) { if (i) s += " "; s += S(xs[i]); }
    return s;
}
static string fmt_int(const vector<int>& xs) {
    string s;
    for (size_t i = 0; i < xs.size(); i++) { if (i) s += " "; s += S(xs[i]); }
    return s;
}

static void single_selection(int d, int h, vector<vector<int>>& fac, set<vector<int>>& sel) {
    vector<int> F;
    for (int i = 0; i <= d; i++) F.push_back(i);
    fac = {F};
    sel.clear();
    for (int z = 0; z < h; z++) {
        vector<int> r;
        for (int x : F)
            if (x != z) r.push_back(x);
        sel.insert(r);
    }
}
static void pair_selection(int d, int b0, int i, int jj, int l, vector<vector<int>>& fac, set<vector<int>>& sel) {
    vector<int> R, F1, F2;
    for (int x = 0; x < d; x++) R.push_back(x);
    F1 = R; F1.push_back(d);
    F2 = R; F2.push_back(d + 1);
    fac = {F1, F2};
    sel.clear();
    if (b0) sel.insert(R);
    for (int x = 0; x < d; x++) {
        int s1 = x < i ? 1 : 0;
        int s2 = (x < l || (i <= x && x < i + jj - l)) ? 1 : 0;
        if (s1) { vector<int> r; for (int y : F1) if (y != x) r.push_back(y); sel.insert(r); }
        if (s2) { vector<int> r; for (int y : F2) if (y != x) r.push_back(y); sel.insert(r); }
    }
}
static bool check_engine_vs_closed_forms(vector<string>& out, int k, const vector<int>& dlist) {
    bool ok = true;
    for (int d : dlist) {
        int nbad = 0, ncase = 0;
        for (int j = 0; j < 5; j++)
            for (int h = 0; h < d + 2; h++) {
                vector<vector<int>> fac; set<vector<int>> sel;
                single_selection(d, h, fac, sel);
                IMat E, H, W;
                explicit_gram(fac, sel, E, H, W);
                ncase++;
                if (charge(k, d, j, d + 1, E, H, W) != charge_single(k, d, j, h)) nbad++;
            }
        for (int j = 0; j < 5; j++)
            for (int b0 = 0; b0 < 2; b0++)
                for (int i = 0; i <= d; i++)
                    for (int jj = i; jj <= d; jj++) {
                        int lo = std::max(0, i + jj - d), hi = std::min(i, jj);
                        for (int l = lo; l <= hi; l++) {
                            if ((i + jj + l + b0 + j + d) % 7 != 0) continue;
                            vector<vector<int>> fac; set<vector<int>> sel;
                            pair_selection(d, b0, i, jj, l, fac, sel);
                            IMat E, H, W;
                            explicit_gram(fac, sel, E, H, W);
                            ncase++;
                            if (charge(k, d, j, d + 2, E, H, W) != charge_pair(k, d, j, b0, i, jj, l, d + 2)) nbad++;
                        }
                    }
        out.push_back("engine vs closed forms k=" + S(k) + " d=" + S(d) + " cases " + S(ncase) + " mismatches " + S(nbad));
        ok = ok && nbad == 0;
    }
    return ok;
}
static bool check_compact_vs_explicit(vector<string>& out, bool mutate) {
    bool ok = true;
    for (int q = 2; q <= 4; q++) {
        auto keys = enum_geoms(q);
        for (int d : {6, 7}) {
            int nbad = 0, ncase = 0;
            for (size_t gi = 0; gi < keys.size(); gi++) {
                Geo g(q, keys[gi], d);
                if (!g.valid) continue;
                Lcg rng(1000ULL * q + 10ULL * d + gi);
                for (int trial = 0; trial < 6; trial++) {
                    vector<int> bits;
                    for (size_t c = 0; c < g.classes.size(); c++) bits.push_back(rng.next(2));
                    vector<vector<int>> cs(q, vector<int>(g.n0));
                    for (int a = 0; a < q; a++)
                        for (int y = 0; y < g.n0; y++) cs[a][y] = rng.next(2);
                    vector<ll> m(q, 0), m2;
                    for (int a = 0; a < q; a++)
                        for (int y = 0; y < g.n0; y++) m[a] += cs[a][y];
                    for (auto& x : g.adj) {
                        ll s = 0;
                        for (int y = 0; y < g.n0; y++) s += cs[x.a][y] * cs[x.b][y];
                        m2.push_back(s);
                    }
                    IMat E1, H1, W1;
                    g.evaluate(bits, m, m2, E1, H1, W1);
                    if (mutate && !g.adj.empty()) H1[g.adj[0].a][g.adj[0].b] = -H1[g.adj[0].a][g.adj[0].b] - 1;
                    auto sel = explicit_selection(g, bits, cs);
                    IMat E0, H0, W0;
                    explicit_gram(g.facets, sel, E0, H0, W0);
                    ncase++;
                    if (!(E0 == E1 && H0 == H1 && W0 == W1)) nbad++;
                }
            }
            out.push_back("compact vs explicit chain q=" + S(q) + " d=" + S(d) + " geometries " + S((ll)keys.size()) +
                          " cases " + S(ncase) + " mismatches " + S(nbad));
            ok = ok && nbad == 0;
        }
    }
    return ok;
}

static void component_block(vector<string>& out, int q, int d, const vector<ll>& budgets, const string& tag, int eMode,
                            bool stopOnFail, bool& allpass, bool& okInternal) {
    auto keys = enum_geoms(q);
    allpass = true;
    okInternal = true;
    for (int gi = (int)keys.size() - 1; gi >= 0; gi--) {
        Geo g(q, keys[gi], d);
        if (!g.valid) {
            out.push_back(tag + " d=" + S(d) + " geom " + S((ll)gi) + " skipped (n0<0)");
            continue;
        }
        CompResult r = run_component(g, eMode, budgets, 5, true);
        string head = tag + " d=" + S(d) + " geom " + S((ll)gi) + " n0=" + S(g.n0) + " adj=" + S((ll)g.adj.size()) +
                      " e=d+" + S(r.e - d) + " bitreps=" + S((ll)r.nreps) + " nodes=" + S(r.nodes);
        if (!r.wit.found) { out.push_back(head + " PASS"); continue; }
        allpass = false;
        auto cs = core_selection_from_classes(q, g.n0, r.wit.N);
        auto sel = explicit_selection(g, r.wit.bits, cs);
        IMat E0, H0, W0;
        explicit_gram(g.facets, sel, E0, H0, W0);
        bool conf = true;
        for (auto& jc : r.wit.over)
            if (charge(5, d, jc.first, r.e, E0, H0, W0) != jc.second) conf = false;
        okInternal = okInternal && conf;
        out.push_back(head + " FAIL");
        out.push_back("  witness bits " + fmt_int(r.wit.bits) + " m " + fmt_ll(r.wit.mm) + " overlaps " + fmt_ll(r.wit.mm2));
        string sl;
        for (size_t i = 0; i < r.wit.over.size(); i++) {
            if (i) sl += " ";
            sl += "j" + S(r.wit.over[i].first) + ":" + S(r.wit.over[i].second) + ">" + S(budgets[r.wit.over[i].first]);
        }
        out.push_back("  witness slopes " + sl + " explicit-chain " + (conf ? "CONFIRMED" : "MISMATCH"));
        if (stopOnFail) break;
    }
}

static void compositions(int total, int parts, vector<int>& cur, vector<vector<int>>& res) {
    if (parts == 1) { cur.push_back(total); res.push_back(cur); cur.pop_back(); return; }
    for (int i = 0; i <= total; i++) {
        cur.push_back(i);
        compositions(total - i, parts - 1, cur, res);
        cur.pop_back();
    }
}
static vector<ll> brute_max(const Geo& g, ll e, ll k) {
    int q = g.q;
    vector<ll> best(5, 0);
    set<vector<ll>> seen;
    int nb = (int)g.classes.size();
    vector<vector<int>> comps;
    vector<int> cur;
    compositions(g.n0, 1 << q, cur, comps);
    for (int x = 0; x < (1 << nb); x++) {
        vector<int> bits(nb);
        for (int i = 0; i < nb; i++) bits[i] = (x >> (nb - 1 - i)) & 1;
        for (auto& comp : comps) {
            vector<ll> m(q, 0), m2;
            for (int a = 0; a < q; a++)
                for (int c = 0; c < (1 << q); c++)
                    if ((c >> a) & 1) m[a] += comp[c];
            for (auto& ad : g.adj) {
                ll s = 0;
                for (int c = 0; c < (1 << q); c++)
                    if (((c >> ad.a) & 1) && ((c >> ad.b) & 1)) s += comp[c];
                m2.push_back(s);
            }
            vector<ll> key;
            for (int b : bits) key.push_back(b);
            for (ll v : m) key.push_back(v);
            for (ll v : m2) key.push_back(v);
            if (!seen.insert(key).second) continue;
            IMat E, H, W;
            g.evaluate(bits, m, m2, E, H, W);
            for (int j = 0; j < 5; j++) best[j] = std::max(best[j], charge(k, g.d, j, e, E, H, W));
        }
    }
    return best;
}
static bool check_bb_vs_brute(vector<string>& out) {
    bool ok = true;
    const ll big = 1000000000LL;
    for (auto qd : vector<pair<int, int>>{{3, 5}, {3, 6}, {4, 4}}) {
        int q = qd.first, d = qd.second;
        auto keys = enum_geoms(q);
        for (size_t gi = 0; gi < keys.size(); gi++) {
            Geo g(q, keys[gi], d);
            if (!g.valid || g.classes.size() > 6 || g.n0 > 6) continue;
            ll e = tight_e(g);
            auto mx = brute_max(g, e, 5);
            auto tris = triangles(g);
            auto reps = bit_orbit_reps(g);
            bool good = true;
            for (int j = 0; j < 5; j++) {
                vector<ll> bud(5, big);
                bud[j] = mx[j];
                for (auto& bv : reps) {
                    Witness w;
                    if (core_bb(g, bv, e, bud, tris, 5, true, w)) good = false;
                }
                bud[j] = mx[j] - 1;
                Witness w;
                bool found = false;
                for (auto& bv : reps) {
                    Witness w2;
                    if (core_bb(g, bv, e, bud, tris, 5, true, w2)) { w = w2; found = true; break; }
                }
                if (!found) good = false;
                else {
                    ll cj = -1;
                    for (auto& o : w.over)
                        if (o.first == j) cj = o.second;
                    if (cj != mx[j]) good = false;
                }
            }
            ok = ok && good;
            out.push_back("brute force vs branch and bound q=" + S(q) + " d=" + S(d) + " geom " + S((ll)gi) + " n0=" + S(g.n0) +
                          " max " + fmt_ll(mx) + (good ? " AGREE" : " DISAGREE"));
        }
    }
    return ok;
}

static void family(vector<string>& out, int eMode, const string& pre, map<int, vector<ll>>& Sg, map<int, vector<ll>>& Ag,
                   map<int, vector<ll>>& B, int dmax4, bool& okInternal, map<int, bool>& ex3, map<int, bool>& ex4) {
    okInternal = true;
    string elabel = eMode == 0 ? "e = tight integer bound on E" : "e = d+q uniform";
    out.push_back("q=3 components: connected triples, budget q=3, " + elabel);
    for (int d = 6; d <= 13; d++) {
        bool allp, oki;
        component_block(out, 3, d, B[3], pre + "q3", eMode, true, allp, oki);
        okInternal = okInternal && oki;
        bool prod = true;
        for (int j = 0; j < 5; j++) prod = prod && Ag[d][j] + Sg[d][j] <= B[3][j] && 3 * Sg[d][j] <= B[3][j];
        ex3[d] = allp && prod;
        out.push_back(pre + "q3 d=" + S(d) + " triples " + (allp ? "PASS" : "FAIL") + " products " + (prod ? "PASS" : "FAIL") +
                      " => q=3 " + (ex3[d] ? "EXCLUDED" : "NOT EXCLUDED"));
    }
    out.push_back("q=4 components: connected quadruples (budget q=4) and triples with a singleton (budget q=4 minus singleton), " + elabel);
    for (int d = 6; d <= dmax4; d++) {
        if (d > 6 && !(ex4.count(d - 1) && ex4[d - 1])) break;
        bool allq, oki1, allt, oki2;
        component_block(out, 4, d, B[4], pre + "q4", eMode, true, allq, oki1);
        vector<ll> th;
        for (int j = 0; j < 5; j++) th.push_back(B[4][j] - Sg[d][j]);
        out.push_back(pre + "q4 d=" + S(d) + " triple+singleton budgets " + fmt_ll(th));
        component_block(out, 3, d, th, pre + "q4t", eMode, true, allt, oki2);
        okInternal = okInternal && oki1 && oki2;
        bool prod = true;
        for (int j = 0; j < 5; j++)
            prod = prod && 2 * Ag[d][j] <= B[4][j] && Ag[d][j] + 2 * Sg[d][j] <= B[4][j] && 4 * Sg[d][j] <= B[4][j];
        ex4[d] = allq && allt && prod;
        out.push_back(pre + "q4 d=" + S(d) + " quadruples " + (allq ? "PASS" : "FAIL") + " triple+single " + (allt ? "PASS" : "FAIL") +
                      " products " + (prod ? "PASS" : "FAIL") + " => q=4 " + (ex4[d] ? "EXCLUDED" : "NOT EXCLUDED"));
    }
}
static ll last_ok(map<int, bool>& ex) {
    ll r = 5;
    while (ex.count((int)r + 1) && ex[(int)r + 1]) r++;
    return r;
}

static const ll EXPECT_R3 = 12;
static const ll EXPECT_R4 = 10;
static const ll EXPECT_U3 = 12;
static const ll EXPECT_U4 = 10;

int main(int argc, char** argv) {
    bool mutate = false;
    for (int i = 1; i < argc; i++)
        if (std::strcmp(argv[i], "--mutate") == 0) mutate = true;
    auto e_pair = [&](ll d) { return mutate ? d + 1 : d + 2; };
    vector<string> out;
    bool ok = true;
    out.push_back("rank-5 vertex omission verifier for q = 3, 4 exterior facets, charges in 1/256 units");
    out.push_back("control k=4 (receipt comparison, singleton and adjacent pair)");
    static const ll RS[5][8] = {
        {584, 381, 230, 144, 1158, 791, 513, 343}, {597, 401, 256, 167, 1190, 834, 565, 386},
        {612, 422, 277, 187, 1229, 878, 606, 424}, {627, 441, 301, 208, 1262, 916, 650, 465},
        {642, 460, 320, 226, 1297, 956, 688, 499}};
    for (int d = 5; d <= 9; d++) {
        vector<ll> s, a;
        for (int j = 0; j < 4; j++) s.push_back(single_max(4, d, j));
        for (int j = 0; j < 4; j++) a.push_back(pair_max(4, d, j, e_pair(d)));
        bool good = true;
        for (int j = 0; j < 4; j++) good = good && s[j] == RS[d - 5][j] && a[j] == RS[d - 5][4 + j];
        ok = ok && good;
        out.push_back("k4 d=" + S(d) + " single " + fmt_ll(s) + " adjacent " + fmt_ll(a) + (good ? " MATCH" : " MISMATCH"));
    }
    out.push_back("geometry census (ridge-connected facet systems up to relabelling)");
    for (int q = 2; q <= 4; q++) out.push_back("q=" + S(q) + " connected geometries " + S((ll)enum_geoms(q).size()));
    out.push_back("engine cross-checks");
    ok = check_engine_vs_closed_forms(out, 5, {6, 7}) && ok;
    ok = check_compact_vs_explicit(out, mutate) && ok;
    if (mutate) {
        out.push_back("mutation run: component search skipped");
        for (auto& l : out) std::printf("%s\n", l.c_str());
        return ok ? 0 : 1;
    }
    ok = check_bb_vs_brute(out) && ok;
    map<int, vector<ll>> Sg, Ag;
    for (int d = 6; d <= 13; d++) {
        for (int j = 0; j < 5; j++) Sg[d].push_back(single_max(5, d, j));
        for (int j = 0; j < 5; j++) Ag[d].push_back(pair_max(5, d, j, e_pair(d)));
        out.push_back("k5 d=" + S(d) + " single " + fmt_ll(Sg[d]) + " adjacent " + fmt_ll(Ag[d]));
    }
    map<int, vector<ll>> B;
    for (int q = 1; q <= 4; q++) {
        for (int j = 0; j < 5; j++) B[q].push_back((q + tri(5 - j)) * NG);
        out.push_back("budget q=" + S(q) + " " + fmt_ll(B[q]));
    }
    map<int, map<int, bool>> ex;
    for (int d = 6; d <= 13; d++) {
        bool e1 = true, e2 = true;
        for (int j = 0; j < 5; j++) {
            e1 = e1 && Sg[d][j] <= B[1][j];
            e2 = e2 && Ag[d][j] <= B[2][j] && 2 * Sg[d][j] <= B[2][j];
        }
        ex[1][d] = e1;
        ex[2][d] = e2;
    }
    bool oki;
    family(out, 0, "", Sg, Ag, B, 13, oki, ex[3], ex[4]);
    ok = ok && oki;
    map<int, ll> rng_;
    for (int q = 1; q <= 4; q++) {
        rng_[q] = last_ok(ex[q]);
        out.push_back("q" + S(q) + " excluded for 6<=d<=" + S(rng_[q]) + (q <= 2 ? " (scan stops at 13)" : ""));
    }
    ll r4 = std::min(rng_[1], std::min(rng_[2], rng_[3]));
    ll r5 = std::min(r4, rng_[4]);
    out.push_back("every vertex misses >=4 facets (q<=3 excluded) for 6<=d<=" + S(r4));
    out.push_back("every vertex misses >=5 facets (q<=4 excluded) for 6<=d<=" + S(r5));
    out.push_back("sensitivity: cruder uniform bound e = d+q on every component");
    map<int, bool> ux3, ux4;
    bool oku;
    family(out, 1, "u", Sg, Ag, B, (int)rng_[4] + 1, oku, ux3, ux4);
    ok = ok && oku;
    ll ru3 = last_ok(ux3), ru4 = last_ok(ux4);
    out.push_back("uniform e: q3 excluded for 6<=d<=" + S(ru3) + ", q4 excluded for 6<=d<=" + S(ru4));
    bool claim = rng_[1] == 13 && rng_[2] == 13 && rng_[3] == EXPECT_R3 && rng_[4] == EXPECT_R4 && ru3 == EXPECT_U3 &&
                 ru4 == EXPECT_U4;
    ok = ok && claim;
    out.push_back("claim q3:6.." + S(EXPECT_R3) + " q4:6.." + S(EXPECT_R4) + " uniform-e q3:6.." + S(EXPECT_U3) + " q4:6.." +
                  S(EXPECT_U4) + (claim ? " HOLDS" : " BROKEN"));
    for (auto& l : out) std::printf("%s\n", l.c_str());
    return ok ? 0 : 1;
}
