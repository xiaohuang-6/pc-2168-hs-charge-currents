// Independent zero-dependency ISO C++17 cross-check for PC-2168
// (Exact conservation of charge currents in the Haldane-Shastry chain).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror src/crosscheck_hs.cpp -o /tmp/crosscheck_hs
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

using Perm = std::vector<int>;
using CMat = std::vector<std::complex<double>>;

Perm perm_mul(const Perm& p, const Perm& q) {
    const int n = static_cast<int>(p.size());
    Perm r(n);
    for (int i = 0; i < n; ++i) r[i] = p[q[i]];
    return r;
}

Perm perm_id(int n) {
    Perm p(n);
    std::iota(p.begin(), p.end(), 0);
    return p;
}

Perm perm_swap(int n, int a, int b) {
    Perm p = perm_id(n);
    std::swap(p[a], p[b]);
    return p;
}

CMat mat_mul(const CMat& A, const CMat& B, int d) {
    CMat C(static_cast<std::size_t>(d) * d, {0.0, 0.0});
    for (int i = 0; i < d; ++i) {
        const std::size_t row_i = static_cast<std::size_t>(i) * d;
        for (int k = 0; k < d; ++k) {
            const auto aik = A[row_i + k];
            if (aik.real() == 0.0 && aik.imag() == 0.0) continue;
            const std::size_t row_k = static_cast<std::size_t>(k) * d;
            for (int j = 0; j < d; ++j) {
                C[row_i + j] += aik * B[row_k + j];
            }
        }
    }
    return C;
}

double mat_frob(const CMat& A) {
    double s = 0.0;
    for (const auto& z : A) s += std::norm(z);
    return std::sqrt(s);
}

double rel_comm(const CMat& A, const CMat& B, int d) {
    const CMat AB = mat_mul(A, B, d);
    const CMat BA = mat_mul(B, A, d);
    double s = 0.0;
    for (std::size_t i = 0; i < AB.size(); ++i) s += std::norm(AB[i] - BA[i]);
    return std::sqrt(s) / (mat_frob(A) * mat_frob(B) + 1e-300);
}

double chord_s(double u, int L) {
    const double th = kPi / static_cast<double>(L);
    return std::sin(th * u) / th;
}

// T1: Rational Dunkl principal symbol sum_j pi_j^n = Tr((diag(p)+Theta)^n) * 1
double check_t1_symbol() {
    double max_rel = 0.0;
    const std::vector<std::pair<std::vector<double>, std::vector<double>>> cases = {
        {{0.1, 1.4, 2.9, 5.1}, {0.7, -1.3, 2.2, 0.4}},
        {{0.1, 1.4, 2.9, 4.7, 6.2}, {0.7, -1.3, 2.2, 0.4, -0.9}},
    };
    for (std::size_t ci = 0; ci < cases.size(); ++ci) {
        const auto& pos = cases[ci].first;
        const auto& ps = cases[ci].second;
        const int N = static_cast<int>(pos.size());
        const int max_n = (N == 4) ? 5 : 4;
        const Perm id = perm_id(N);
        std::vector<double> Lax(static_cast<std::size_t>(N) * N, 0.0);
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                Lax[static_cast<std::size_t>(i) * N + j] = (i == j) ? ps[i] : 1.0 / (pos[i] - pos[j]);
            }
        }
        std::vector<double> Ln(static_cast<std::size_t>(N) * N, 0.0);
        for (int i = 0; i < N; ++i) Ln[static_cast<std::size_t>(i) * N + i] = 1.0;

        for (int n = 1; n <= max_n; ++n) {
            std::vector<double> nxt_L(static_cast<std::size_t>(N) * N, 0.0);
            for (int i = 0; i < N; ++i)
                for (int k = 0; k < N; ++k)
                    for (int j = 0; j < N; ++j)
                        nxt_L[static_cast<std::size_t>(i) * N + j] +=
                            Ln[static_cast<std::size_t>(i) * N + k] * Lax[static_cast<std::size_t>(k) * N + j];
            Ln.swap(nxt_L);

            double tr = 0.0, allsum = 0.0;
            for (int i = 0; i < N; ++i) {
                tr += Ln[static_cast<std::size_t>(i) * N + i];
                for (int j = 0; j < N; ++j) allsum += Ln[static_cast<std::size_t>(i) * N + j];
            }
            std::map<Perm, double> tot;
            for (int j = 0; j < N; ++j) {
                std::map<Perm, double> cur;
                cur[id] = 1.0;
                for (int s = 0; s < n; ++s) {
                    std::map<Perm, double> nxt;
                    for (const auto& kv : cur) {
                        const Perm& p = kv.first;
                        const double v = kv.second;
                        const int pj = p[j];
                        nxt[p] += v * ps[pj];
                        for (int k = 0; k < N; ++k) {
                            if (k == j) continue;
                            nxt[perm_mul(p, perm_swap(N, j, k))] += v / (pos[pj] - pos[p[k]]);
                        }
                    }
                    cur.swap(nxt);
                }
                for (const auto& kv : cur) tot[kv.first] += kv.second;
            }
            const double scale = std::abs(tr) + 1.0;
            max_rel = std::max(max_rel, std::abs(tot[id] - tr) / scale);
            max_rel = std::max(max_rel, std::abs(allsum - tr) / scale);
            for (const auto& kv : tot) {
                if (kv.first != id) max_rel = std::max(max_rel, std::abs(kv.second) / scale);
            }
        }
    }
    return max_rel;
}

// T2: Abel summation for n=2..8 + exact J2 flux identity + J3 2-cycle closed form
double check_t2_abel_and_flux() {
    double max_err = 0.0;
    for (int n = 2; n <= 8; ++n) {
        const int m = n + 1;
        std::vector<double> a(m);
        double S = 0.0;
        for (int k = 0; k < m; ++k) {
            a[k] = 0.37 * k * k + 1.13 * k + 0.5;
            S += a[k];
        }
        double tot = 0.0;
        for (int k = 0; k < m; ++k) {
            const double u = a[k] - a[(k + 1) % m];
            const double v = a[(k - 1 + m) % m] - a[k];
            tot += 0.5 * (1.0 / (u * u) - 1.0 / (v * v)) * (u * v / (u + v)) * ((S - a[k]) / static_cast<double>(n));
        }
        const double expected = -static_cast<double>(n + 1) / static_cast<double>(2 * n);
        max_err = std::max(max_err, std::abs(tot - expected));
    }
    for (int x = 1; x <= 20; ++x) {
        for (int y = 1; y <= 20; ++y) {
            const double A = 0.5 / (static_cast<double>(x) * x);
            const double B = 0.5 / (static_cast<double>(y) * y);
            const double C = 0.5 / (static_cast<double>(x + y) * (x + y));
            const double lhs = x * B * (A - C) / 2.0 + y * A * (B - C) / 2.0;
            const double rhs = 3.0 / (8.0 * x * y * (x + y));
            max_err = std::max(max_err, std::abs(lhs - rhs));
        }
    }
    // Check exact J3 2-cycle closed form at r=1,2,3 via partial-sum + exact O(M^{-3}) tail!
    for (int r = 1; r <= 3; ++r) {
        const int M = 20000;
        double s = 0.0;
        for (int c = -M; c <= M; ++c) {
            if (c == 0 || c == r) continue;
            const double h0 = 0.5 / (static_cast<double>(c) * c);
            const double hr = 0.5 / (static_cast<double>(c - r) * (c - r));
            const double t = 1.0 / (static_cast<double>(-r) * (r - c) * c);
            s += 2.0 * (h0 - hr) * ((r + c) / 3.0) * t;
        }
        const double ex = 2.0 / (3.0 * std::pow(r, 4)) - (kPi * kPi) / (9.0 * r * r);
        max_err = std::max(max_err, std::abs(s - ex));
    }
    return max_err;
}

// T3: Verify discrete continuity & weighted sum for j_{3,0}^{(4)} across shells r<=16
double check_t3_continuity() {
    double max_err = 0.0;
    for (int r = 3; r <= 16; ++r) {
        for (int x = 1; x < r - 1; ++x) {
            for (int y = 1; y < r - x; ++y) {
                const int z = r - x - y;
                const std::array<int, 4> pos = {0, x, x + y, r};
                const Perm target = {1, 2, 3, 0};  // (0 1 2 3)
                std::array<double, 4> dotq = {0.0, 0.0, 0.0, 0.0};
                for (int u = 0; u < 4; ++u) {
                    for (int v = u + 1; v < 4; ++v) {
                        const double h = 0.5 / std::pow(pos[u] - pos[v], 2);
                        const Perm pu = perm_swap(4, u, v);
                        for (int i = 0; i < 4; ++i) {
                            for (int j = i + 1; j < 4; ++j) {
                                for (int k = j + 1; k < 4; ++k) {
                                    const double t = 1.0 / ((pos[i] - pos[j]) * (pos[j] - pos[k]) * (pos[k] - pos[i]));
                                    Perm c1 = perm_id(4);
                                    c1[i] = j; c1[j] = k; c1[k] = i;
                                    Perm c2 = perm_id(4);
                                    c2[i] = k; c2[k] = j; c2[j] = i;
                                    double val = 0.0;
                                    if (perm_mul(pu, c1) == target) val += h * t;
                                    if (perm_mul(c1, pu) == target) val -= h * t;
                                    if (perm_mul(pu, c2) == target) val -= h * t;
                                    if (perm_mul(c2, pu) == target) val += h * t;
                                    if (val != 0.0) {
                                        dotq[i] += val / 3.0;
                                        dotq[j] += val / 3.0;
                                        dotq[k] += val / 3.0;
                                    }
                                }
                            }
                        }
                    }
                }
                max_err = std::max(max_err, std::abs(dotq[0] + dotq[1] + dotq[2] + dotq[3]));
                const double jab = -dotq[0];
                const double jbc = dotq[2] + dotq[3];
                const double jcd = dotq[3];
                const double wsum = x * jab + y * jbc + z * jcd;
                const double th4 = 1.0 / ((pos[0] - pos[1]) * (pos[1] - pos[2]) * (pos[2] - pos[3]) * (pos[3] - pos[0]));
                max_err = std::max(max_err, std::abs(wsum - (-2.0 / 3.0) * th4));
            }
        }
    }
    return max_err;
}

// T4: Full Hilbert-space ring commutators [H_j, H_k]=0 and [H_k, Lambda^z]=0 for L=4,5,6 + 1-magnon L=20
std::pair<double, double> check_t4_ring_and_magnon() {
    double max_comm = 0.0;
    for (int L : {4, 5, 6}) {
        const int d = 1 << L;
        const double th = kPi / static_cast<double>(L);
        std::vector<std::vector<CMat>> P(L, std::vector<CMat>(L));
        for (int i = 0; i < L; ++i) {
            for (int j = i + 1; j < L; ++j) {
                CMat m(static_cast<std::size_t>(d) * d, {0.0, 0.0});
                for (int st = 0; st < d; ++st) {
                    const int diff = ((st >> i) & 1) ^ ((st >> j) & 1);
                    const int nst = st ^ (diff << i) ^ (diff << j);
                    m[static_cast<std::size_t>(nst) * d + st] = {1.0, 0.0};
                }
                P[i][j] = m;
                P[j][i] = m;
            }
        }
        auto add_scaled = [&](CMat& dst, const CMat& src, std::complex<double> alpha) {
            for (std::size_t idx = 0; idx < dst.size(); ++idx) dst[idx] += alpha * src[idx];
        };

        std::vector<CMat> H;
        // H2
        CMat H2(static_cast<std::size_t>(d) * d, {0.0, 0.0});
        for (int a = 0; a < L; ++a)
            for (int b = a + 1; b < L; ++b)
                add_scaled(H2, P[a][b], {0.5 / std::pow(chord_s(a - b, L), 2), 0.0});
        H.push_back(H2);
        // H3
        CMat H3(static_cast<std::size_t>(d) * d, {0.0, 0.0});
        for (int a = 0; a < L; ++a)
            for (int b = a + 1; b < L; ++b)
                for (int c = b + 1; c < L; ++c) {
                    const CMat ab = mat_mul(P[a][b], P[b][c], d);
                    const CMat ba = mat_mul(P[b][c], P[a][b], d);
                    const double w = 1.0 / (chord_s(b - a, L) * chord_s(c - b, L) * chord_s(c - a, L));
                    for (std::size_t idx = 0; idx < H3.size(); ++idx)
                        H3[idx] += std::complex<double>(0.0, w) * (ab[idx] - ba[idx]);
                }
        H.push_back(H3);
        // H4
        CMat H4(static_cast<std::size_t>(d) * d, {0.0, 0.0});
        for (int a = 0; a < L; ++a) {
            for (int b = a + 1; b < L; ++b) {
                for (int c = a + 1; c < L; ++c) {
                    if (c == b) continue;
                    for (int e = a + 1; e < L; ++e) {
                        if (e == b || e == c) continue;
                        const double w = 1.0 / (chord_s(a - b, L) * chord_s(b - c, L) * chord_s(c - e, L) * chord_s(e - a, L));
                        add_scaled(H4, mat_mul(mat_mul(P[a][b], P[b][c], d), P[c][e], d), {w, 0.0});
                    }
                }
            }
        }
        for (int a = 0; a < L; ++a)
            for (int b = a + 1; b < L; ++b)
                add_scaled(H4, P[a][b], {-1.0 / std::pow(chord_s(a - b, L), 4), 0.0});
        H.push_back(H4);
        // H5 (for L >= 5)
        if (L >= 5) {
            CMat H5(static_cast<std::size_t>(d) * d, {0.0, 0.0});
            for (int a = 0; a < L; ++a) {
                for (int b = a + 1; b < L; ++b) {
                    for (int c = a + 1; c < L; ++c) {
                        if (c == b) continue;
                        for (int e = a + 1; e < L; ++e) {
                            if (e == b || e == c) continue;
                            for (int f = a + 1; f < L; ++f) {
                                if (f == b || f == c || f == e) continue;
                                const double w = 1.0 / (chord_s(a - b, L) * chord_s(b - c, L) * chord_s(c - e, L) * chord_s(e - f, L) * chord_s(f - a, L));
                                const CMat p1234 = mat_mul(mat_mul(P[a][b], P[b][c], d), mat_mul(P[c][e], P[e][f], d), d);
                                add_scaled(H5, p1234, {0.0, w});
                            }
                        }
                    }
                }
            }
            for (int a = 0; a < L; ++a) {
                for (int b = a + 1; b < L; ++b) {
                    for (int c = a + 1; c < L; ++c) {
                        if (c == b) continue;
                        const double sab = chord_s(a - b, L), sbc = chord_s(b - c, L), sca = chord_s(c - a, L);
                        const double w = (1.0 / (sab * sab) + 1.0 / (sbc * sbc) + 1.0 / (sca * sca)) / (sab * sbc * sca);
                        add_scaled(H5, mat_mul(P[a][b], P[b][c], d), {0.0, w});
                    }
                }
            }
            H.push_back(H5);
        }
        // Yangian Lambda^z = sum_{x!=y} theta*cot(theta*(x-y)) * (-i/2) P_{xy} (Sz_y - Sz_x)
        CMat Lam(static_cast<std::size_t>(d) * d, {0.0, 0.0});
        for (int x = 0; x < L; ++x) {
            for (int y = 0; y < L; ++y) {
                if (x == y) continue;
                const double c = th / std::tan(th * (x - y));
                for (int st = 0; st < d; ++st) {
                    const double szx = ((st >> x) & 1) ? 0.5 : -0.5;
                    const double szy = ((st >> y) & 1) ? 0.5 : -0.5;
                    if (szx == szy) continue;
                    const int nst = st ^ (1 << x) ^ (1 << y);
                    Lam[static_cast<std::size_t>(nst) * d + st] += std::complex<double>(0.0, -0.5 * c * (szy - szx));
                }
            }
        }
        for (std::size_t i = 0; i < H.size(); ++i) {
            max_comm = std::max(max_comm, rel_comm(H[i], Lam, d));
            for (std::size_t j = i + 1; j < H.size(); ++j) {
                max_comm = std::max(max_comm, rel_comm(H[i], H[j], d));
            }
        }
    }

    // 1-magnon exact identity at L = 20
    const int L = 20;
    const double th = kPi / static_cast<double>(L);
    double max_mag = 0.0;
    for (int m = 0; m < L; ++m) {
        const double k = 2.0 * kPi * m / static_cast<double>(L);
        const double p = k - kPi;
        double e2 = 0.0, e3 = 0.0, e4 = 0.0;
        for (int d1 = 1; d1 < L; ++d1) {
            const double sd1 = chord_s(d1, L);
            e2 += 0.5 * (std::cos(k * d1) - 1.0) / (sd1 * sd1);
            e4 -= (std::cos(k * d1) - 1.0) / std::pow(sd1, 4);
            for (int d2 = 1; d2 < L; ++d2) {
                if (d2 == d1) continue;
                const double w3 = 1.0 / (chord_s(-d1, L) * chord_s(d1 - d2, L) * chord_s(d2, L));
                e3 += -w3 * std::sin(k * d1);
                for (int d3 = 1; d3 < L; ++d3) {
                    if (d3 == d1 || d3 == d2) continue;
                    const double w4 = 1.0 / (chord_s(-d1, L) * chord_s(d1 - d2, L) * chord_s(d2 - d3, L) * chord_s(d3, L));
                    e4 += w4 * (std::cos(k * d1) - 1.0);
                }
            }
        }
        const double e2_ex = 0.25 * (p * p - kPi * kPi);
        const double e3_ex = -(1.0 / 3.0) * p * (p * p - kPi * kPi);
        const double e4_ex = 0.25 * (p * p - kPi * kPi) * (p * p - kPi * kPi / 3.0 - 2.0 * th * th / 3.0);
        const double v = 0.5 * p;
        max_mag = std::max(max_mag, std::abs(e2 - e2_ex));
        max_mag = std::max(max_mag, std::abs(e3 - e3_ex));
        max_mag = std::max(max_mag, std::abs(e4 - e4_ex));
        max_mag = std::max(max_mag, std::abs(v * e3 - (-(2.0 / 3.0) * e4 - (2.0 / 3.0) * (kPi * kPi / 3.0 + 2.0 * th * th / 3.0) * e2)));
    }
    return {max_comm, max_mag};
}

// T5: XXX L=7 (n_down=3, dim=35) and SU(3) HS L=4 (dim=81)
struct T5Out {
    double xxx_q3_err;
    double xxx_q4_err;
    double xxx_j3_rel;
    double su3_max_comm;
};

T5Out check_t5() {
    // XXX L=7, n_down=3
    const int L = 7;
    std::vector<int> states;
    for (int st = 0; st < (1 << L); ++st) {
        if (__builtin_popcount(static_cast<unsigned>(st)) == 3) states.push_back(st);
    }
    const int m = static_cast<int>(states.size());
    std::map<int, int> pmap;
    for (int i = 0; i < m; ++i) pmap[states[i]] = i;
    std::vector<std::vector<CMat>> P(L, std::vector<CMat>(L));
    for (int i = 0; i < L; ++i) {
        for (int j = i + 1; j < L; ++j) {
            CMat mat(static_cast<std::size_t>(m) * m, {0.0, 0.0});
            for (int col = 0; col < m; ++col) {
                const int st = states[col];
                if (((st >> i) & 1) == ((st >> j) & 1)) {
                    mat[static_cast<std::size_t>(col) * m + col] = {1.0, 0.0};
                } else {
                    const int nst = st ^ (1 << i) ^ (1 << j);
                    mat[static_cast<std::size_t>(pmap[nst]) * m + col] = {1.0, 0.0};
                }
            }
            P[i][j] = mat;
            P[j][i] = mat;
        }
    }
    CMat H(static_cast<std::size_t>(m) * m, {0.0, 0.0});
    CMat Q3(static_cast<std::size_t>(m) * m, {0.0, 0.0});
    CMat T1(static_cast<std::size_t>(m) * m, {0.0, 0.0});
    CMat T2(static_cast<std::size_t>(m) * m, {0.0, 0.0});
    CMat J3(static_cast<std::size_t>(m) * m, {0.0, 0.0});
    auto q3_at = [&](int x) {
        const int a = (x - 1 + L) % L, b = x, c = (x + 1) % L;
        const CMat ab = mat_mul(P[a][b], P[b][c], m);
        const CMat ba = mat_mul(P[b][c], P[a][b], m);
        CMat res(static_cast<std::size_t>(m) * m, {0.0, 0.0});
        for (std::size_t idx = 0; idx < res.size(); ++idx) res[idx] = std::complex<double>(0.0, 1.0) * (ab[idx] - ba[idx]);
        return res;
    };
    for (int x = 0; x < L; ++x) {
        const CMat qx = q3_at(x);
        const int a = (x - 2 + L) % L, b = (x - 1 + L) % L;
        const CMat pq = mat_mul(P[a][b], qx, m);
        const CMat qp = mat_mul(qx, P[a][b], m);
        for (std::size_t idx = 0; idx < H.size(); ++idx) {
            H[idx] += P[x][(x + 1) % L][idx];
            Q3[idx] += qx[idx];
            const auto t1x = std::complex<double>(0.0, 1.0) * (pq[idx] - qp[idx]);
            T1[idx] += t1x;
            T2[idx] += P[x][(x + 2) % L][idx];
            J3[idx] += 2.0 * P[b][x][idx] + t1x;
        }
    }
    CMat Q4(static_cast<std::size_t>(m) * m, {0.0, 0.0});
    for (std::size_t idx = 0; idx < Q4.size(); ++idx) Q4[idx] = T1[idx] + T2[idx];

    // SU(3) HS L=4 (dim=81), [H2, H3], [H2, H4], [H3, H4]
    const int L3 = 4, d3 = 81;
    std::array<int, 4> pow3 = {1, 3, 9, 27};
    std::vector<std::vector<CMat>> P3(L3, std::vector<CMat>(L3));
    for (int i = 0; i < L3; ++i) {
        for (int j = i + 1; j < L3; ++j) {
            CMat mat(static_cast<std::size_t>(d3) * d3, {0.0, 0.0});
            for (int st = 0; st < d3; ++st) {
                const int di = (st / pow3[i]) % 3;
                const int dj = (st / pow3[j]) % 3;
                const int nst = st + (dj - di) * pow3[i] + (di - dj) * pow3[j];
                mat[static_cast<std::size_t>(nst) * d3 + st] = {1.0, 0.0};
            }
            P3[i][j] = mat;
            P3[j][i] = mat;
        }
    }
    CMat sH2(static_cast<std::size_t>(d3) * d3, {0.0, 0.0});
    CMat sH3(static_cast<std::size_t>(d3) * d3, {0.0, 0.0});
    CMat sH4(static_cast<std::size_t>(d3) * d3, {0.0, 0.0});
    for (int a = 0; a < L3; ++a)
        for (int b = a + 1; b < L3; ++b)
            for (std::size_t idx = 0; idx < sH2.size(); ++idx) {
                sH2[idx] += (0.5 / std::pow(chord_s(a - b, L3), 2)) * P3[a][b][idx];
                sH4[idx] -= (1.0 / std::pow(chord_s(a - b, L3), 4)) * P3[a][b][idx];
            }
    for (int a = 0; a < L3; ++a)
        for (int b = a + 1; b < L3; ++b)
            for (int c = b + 1; c < L3; ++c) {
                const CMat ab = mat_mul(P3[a][b], P3[b][c], d3);
                const CMat ba = mat_mul(P3[b][c], P3[a][b], d3);
                const double w = 1.0 / (chord_s(b - a, L3) * chord_s(c - b, L3) * chord_s(c - a, L3));
                for (std::size_t idx = 0; idx < sH3.size(); ++idx)
                    sH3[idx] += std::complex<double>(0.0, w) * (ab[idx] - ba[idx]);
            }
    for (int a = 0; a < L3; ++a)
        for (int b = a + 1; b < L3; ++b)
            for (int c = a + 1; c < L3; ++c) {
                if (c == b) continue;
                for (int e = a + 1; e < L3; ++e) {
                    if (e == b || e == c) continue;
                    const double w = 1.0 / (chord_s(a - b, L3) * chord_s(b - c, L3) * chord_s(c - e, L3) * chord_s(e - a, L3));
                    const CMat p4 = mat_mul(mat_mul(P3[a][b], P3[b][c], d3), P3[c][e], d3);
                    for (std::size_t idx = 0; idx < sH4.size(); ++idx) sH4[idx] += w * p4[idx];
                }
            }
    const double su3_err = std::max({rel_comm(sH2, sH3, d3), rel_comm(sH2, sH4, d3), rel_comm(sH3, sH4, d3)});
    return {rel_comm(H, Q3, m), rel_comm(H, Q4, m), rel_comm(H, J3, m), su3_err};
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: crosscheck_hs <output_json_path>\n";
        return 2;
    }
    const double t1 = check_t1_symbol();
    const double t2 = check_t2_abel_and_flux();
    const double t3 = check_t3_continuity();
    const auto [t4_comm, t4_mag] = check_t4_ring_and_magnon();
    const auto t5 = check_t5();

    if (t1 > 1e-13 || t2 > 1e-10 || t3 > 1e-13 || t4_comm > 1e-12 || t4_mag > 1e-12 ||
        t5.xxx_q3_err > 1e-12 || t5.xxx_q4_err > 1e-12 || t5.xxx_j3_rel < 0.01 || t5.su3_max_comm > 1e-12) {
        std::cerr << "CROSSCHECK FAIL: t1=" << t1 << " t2=" << t2 << " t3=" << t3
                  << " t4_comm=" << t4_comm << " t4_mag=" << t4_mag
                  << " xxx_q3=" << t5.xxx_q3_err << " xxx_q4=" << t5.xxx_q4_err
                  << " xxx_j3=" << t5.xxx_j3_rel << " su3=" << t5.su3_max_comm << "\n";
        return 1;
    }

    std::ofstream out(argv[1]);
    if (!out) {
        std::cerr << "Failed to open output file: " << argv[1] << "\n";
        return 2;
    }
    out << std::setprecision(16) << std::scientific;
    out << "{\n"
        << "  \"standard\": \"ISO C++17 (-O2 -Wall -Wextra -Werror)\",\n"
        << "  \"t1_symbol_max_rel\": " << t1 << ",\n"
        << "  \"t2_abel_flux_j3_2cyc_max_err\": " << t2 << ",\n"
        << "  \"t3_j30_4cyc_continuity_max_err\": " << t3 << ",\n"
        << "  \"t4_ring_L4_L6_max_rel_comm\": " << t4_comm << ",\n"
        << "  \"t4_1magnon_L20_max_err\": " << t4_mag << ",\n"
        << "  \"t5_su3_L4_max_rel_comm\": " << t5.su3_max_comm << ",\n"
        << "  \"t5_xxx_L7_j3_rel_comm\": " << t5.xxx_j3_rel << ",\n"
        << "  \"t5_xxx_L7_q3_rel_comm\": " << t5.xxx_q3_err << ",\n"
        << "  \"t5_xxx_L7_q4_rel_comm\": " << t5.xxx_q4_err << "\n"
        << "}\n";
    std::cout << "CPP_CROSSCHECK PASS: T1=" << t1 << " T2=" << t2 << " T3=" << t3
              << " T4_comm=" << t4_comm << " T4_mag=" << t4_mag
              << " T5_su3=" << t5.su3_max_comm << " XXX_j3=" << t5.xxx_j3_rel << "\n";
    return 0;
}
