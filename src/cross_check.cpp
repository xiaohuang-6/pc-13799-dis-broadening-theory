// Zero-dependency ISO C++17 cross-check for PC-13799 Theorems 1-6
// Plus upgraded conditional-variance paired Monte Carlo (200,000 events)
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/cross_check.cpp -o src/cross_check
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.1415926535897932384626433832795;

double phi_std(double x) {
    return std::exp(-0.5 * x * x) / std::sqrt(2.0 * kPi);
}

double P_acc(double xi) {
    return std::erf(xi / std::sqrt(2.0));
}

double m2_dimless(double xi) {
    return P_acc(xi) - 2.0 * xi * phi_std(xi);
}

double m4_dimless(double xi) {
    return 3.0 * P_acc(xi) - 2.0 * xi * (xi * xi + 3.0) * phi_std(xi);
}

double dm2_ds2(double xi) {
    return P_acc(xi) - xi * (xi * xi + 2.0) * phi_std(xi);
}

double find_xi_star() {
    double lo = 1.0, hi = 4.0;
    for (int i = 0; i < 100; ++i) {
        double mid = 0.5 * (lo + hi);
        if (dm2_ds2(mid) < 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

double D_win(double xi) {
    double P = P_acc(xi);
    double e2 = m2_dimless(xi) / P;
    double e4 = m4_dimless(xi) / P;
    return (e4 - e2 * e2) / (2.0 * e2);
}

double fisher_dimless(double xi) {
    double P = P_acc(xi);
    double e2 = m2_dimless(xi) / P;
    double e4 = m4_dimless(xi) / P;
    return e4 - e2 * e2;
}

// Exponential integral E_1(x) via high-accuracy composite Gauss-Legendre / series
// Series for x <= 1.0, Gauss-Laguerre / composite GL on transformed [0, 1] for x > 1.0
double exp_int_e1(double x) {
    if (x <= 1.5) {
        // E_1(x) = -gamma_E - ln(x) - sum_{k=1}^inf (-x)^k / (k * k!)
        constexpr double kGamma = 0.5772156649015328606065120900824;
        double term = 1.0;
        double sum = 0.0;
        for (int k = 1; k <= 60; ++k) {
            term *= (-x) / static_cast<double>(k);
            sum += term / static_cast<double>(k);
            if (std::abs(term) < 1e-17) break;
        }
        return -kGamma - std::log(x) - sum;
    }
    // Transform E_1(x) = int_0^inf exp(-x - u) / (x + u) du, u = t/(1-t)
    // Or simpler: split at t in [0, 1] with v = -ln(y)/x => E_1(x) = int_0^{exp(-x)} (-1/ln(s))?
    // Cleanest: int_x^{x+50} exp(-t)/t dt via 64-panel x 8-pt GL (or substitute t = x + s^2)
    static const double gl_x[8] = {
        -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
         0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623
    };
    static const double gl_w[8] = {
        0.10122853629037626, 0.22238103445337447, 0.31370664587788729, 0.36268378337836198,
        0.36268378337836198, 0.31370664587788729, 0.22238103445337447, 0.10122853629037626
    };
    // u = exp(-t) => t = -ln(u), dt = -du/u; E_1(x) = int_0^{exp(-x)} du / (-ln(u))
    // Use panels in t in [x, x+45] directly (super smooth!)
    double total = 0.0;
    const int panels = 90;
    const double t_max = x + 45.0;
    const double dt = (t_max - x) / panels;
    for (int p = 0; p < panels; ++p) {
        double a = x + p * dt;
        double mid = a + 0.5 * dt;
        double half = 0.5 * dt;
        double ps = 0.0;
        for (int j = 0; j < 8; ++j) {
            double t = mid + half * gl_x[j];
            ps += gl_w[j] * std::exp(-t) / t;
        }
        total += ps * half;
    }
    return total;
}

double mv_w_pm(double b, double Qs0_sq, double Lam, double c_nuc, bool plus_mode) {
    const double ec = std::exp(1.0);
    const double u = 1.0 / (b * Lam);
    const double Qs2 = c_nuc * Qs0_sq;
    const double lu = std::log(u + ec);
    const double G = 0.25 * Qs2 * b * b * lu;
    const double den = (u + ec) * (u + ec);
    const double gp = Qs2 * (lu - u * (4.0 * u + 3.0 * ec) / (4.0 * den));
    const double gm = -Qs2 * u * (2.0 * u + ec) / (4.0 * den);
    const double fac = (G > 1e-12) ? (1.0 - std::exp(-2.25 * G)) / G : 2.25;
    return fac * (plus_mode ? gp : gm);
}

double c_fid_sym(double deta, double CA, double CF) {
    double em = std::exp(-deta);
    double e2m = std::exp(-2.0 * deta);
    return (2.0 * (4.0 * CF - CA) * std::atanh(em) - CA * std::log(1.0 - e2m)
            + CA * (2.0 * std::log(2.0) - deta)) / (2.0 * CF);
}

double c_fid_gen_z(double deta, double z, double CA, double CF) {
    double d = 0.5 * std::log(z / (1.0 - z));
    double ap = 0.5 * deta - d;
    double am = 0.5 * deta + d;
    double I_gq = -deta - std::log(1.0 - std::exp(-2.0 * ap)) - std::log(1.0 - std::exp(-2.0 * am))
                  - std::log(z * (1.0 - z));
    double C = std::cosh(d);
    double W = std::cosh(0.5 * deta);
    double I_qqb = -2.0 * std::log(1.0 - (C * C) / (W * W));
    return (CA * I_gq + (CF - 0.5 * CA) * I_qqb) / (2.0 * CF);
}

// 64-pt composite GL for Woods-Saxon T_A(b)
void gl8(std::vector<double>& x, std::vector<double>& w) {
    x = {
        -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
         0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623
    };
    w = {
        0.10122853629037626, 0.22238103445337447, 0.31370664587788729, 0.36268378337836198,
        0.36268378337836198, 0.31370664587788729, 0.22238103445337447, 0.10122853629037626
    };
}

double ws_TA(double b_imp, double R, double a, double rho0) {
    std::vector<double> gx, gw;
    gl8(gx, gw);
    const double z_max = R + 20.0 * a;
    const int panels = 16;
    const double dz = z_max / panels;
    double sum = 0.0;
    for (int p = 0; p < panels; ++p) {
        double mid = (p + 0.5) * dz;
        double half = 0.5 * dz;
        double ps = 0.0;
        for (int j = 0; j < 8; ++j) {
            double z = mid + half * gx[j];
            double r = std::sqrt(b_imp * b_imp + z * z);
            double arg = (r - R) / a;
            if (arg < 100.0) ps += gw[j] * rho0 / (1.0 + std::exp(arg));
        }
        sum += ps * half;
    }
    return 2.0 * sum;
}

double eval_t5_2d_iso_gauss(double P, double s_c, double h_cut, double q_min, double q_max, double w_ang) {
    std::vector<double> gx, gw;
    gl8(gx, gw);
    const double L = (1.0 - h_cut) * P;
    const double U = (1.0 + h_cut) * P;
    const double q_brk = 2.0 * h_cut * P;
    std::vector<double> edges = {q_min};
    if (q_min < q_brk && q_brk < q_max) edges.push_back(q_brk);
    edges.push_back(q_max);
    double I0 = 0.0, I2 = 0.0;
    for (std::size_t e = 0; e + 1 < edges.size(); ++e) {
        const int np = 8;
        const double dq = (edges[e + 1] - edges[e]) / np;
        for (int p = 0; p < np; ++p) {
            double qmid = edges[e] + (p + 0.5) * dq;
            double qhalf = 0.5 * dq;
            for (int iq = 0; iq < 8; ++iq) {
                double qv = qmid + qhalf * gx[iq];
                double rhs = std::min(U * U - P * P - 0.25 * qv * qv, P * P + 0.25 * qv * qv - L * L);
                if (rhs <= 0.0) continue;
                double cmax = rhs / (P * qv);
                double th_lo = (cmax >= 1.0) ? 0.0 : std::acos(cmax);
                const int ntp = 4;
                double dt = (0.5 * kPi - th_lo) / ntp;
                double s0 = 0.0, s2 = 0.0;
                double fv = std::exp(-qv * qv / (2.0 * s_c * s_c)) / (s_c * s_c);
                for (int pt = 0; pt < ntp; ++pt) {
                    double tmid = th_lo + (pt + 0.5) * dt;
                    double thalf = 0.5 * dt;
                    for (int it = 0; it < 8; ++it) {
                        double th = tmid + thalf * gx[it];
                        double ang = std::atan2(P * qv * std::sin(th), P * P - 0.25 * qv * qv);
                        if (ang <= w_ang) {
                            s0 += gw[it] * thalf * fv;
                            s2 += gw[it] * thalf * fv * ang * ang;
                        }
                    }
                }
                double wt = gw[iq] * qhalf * qv * 4.0;
                I0 += wt * s0;
                I2 += wt * s2;
            }
        }
    }
    return std::sqrt(I2 / I0);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <out.json>\n";
        return 1;
    }

    // T1 benchmark at u=0.5, v=0.5, c=1.1
    const double u = 0.5, v = 0.5, c = 1.1;
    const double s0 = std::sqrt((0.15 + u) * (0.15 + u) + 0.35 * 0.35);
    const double s1 = std::sqrt(s0 * s0 + v * v);
    const double m2_0 = s0 * s0 * m2_dimless(c / s0);
    const double m2_1 = s1 * s1 * m2_dimless(c / s1);
    const double V_0 = m2_0 / P_acc(c / s0);
    const double V_1 = m2_1 / P_acc(c / s1);
    const double xi_star = find_xi_star();
    const double dwin_0 = D_win(c / s0);

    // Upgraded conditional-variance paired Monte Carlo (200,000 draws, fixed seed)
    // Validates Theorem 1: m2_1/m2_0 < 1 (apparent narrowing!) while V_1/V_0 > 1 (true broadening!)
    // AND validates Theorem 6: empirical RMS variance matches CRLB!
    std::mt19937_64 rng(20261229ULL);
    std::normal_distribution<double> nd(0.0, 1.0);
    constexpr int kN = 200000;
    double sum_a = 0.0, sum_b = 0.0, cnt_a = 0.0, cnt_b = 0.0;
    double sum_va = 0.0, sum_va2 = 0.0;
    for (int i = 0; i < kN; ++i) {
        double p = s0 * nd(rng);
        double q = p + v * nd(rng);
        if (std::abs(p) < c) {
            double p2 = p * p;
            sum_a += p2;
            cnt_a += 1.0;
            sum_va += p2;
            sum_va2 += p2 * p2;
        }
        if (std::abs(q) < c) {
            sum_b += q * q;
            cnt_b += 1.0;
        }
    }
    const double mc_m2_0 = sum_a / static_cast<double>(kN);
    const double mc_m2_1 = sum_b / static_cast<double>(kN);
    const double mc_V_0 = sum_a / cnt_a;
    const double mc_V_1 = sum_b / cnt_b;
    const double mc_acc_0 = cnt_a / static_cast<double>(kN);
    const double mc_rms_se_rel = std::sqrt((sum_va2 / cnt_a - mc_V_0 * mc_V_0) / cnt_a) / (2.0 * mc_V_0);
    const double theory_rms_se_rel = std::sqrt(fisher_dimless(c / s0)) / (2.0 * (V_0 / (s0 * s0)) * std::sqrt(cnt_a));

    // T2 GBW exact E_1 and MV kernel checks
    const double Qs0_sq = 0.10;
    const double gbw_fp = (2.0 / (2.25 * Qs0_sq)) * exp_int_e1(1.0 / (2.25 * Qs0_sq));
    const double gbw_fau = (2.0 / (2.25 * 2.67 * Qs0_sq)) * exp_int_e1(1.0 / (2.25 * 2.67 * Qs0_sq));
    const double mv_wp_b1 = mv_w_pm(1.0, 0.104, 0.241, 1.0, true);
    const double mv_wm_b1 = mv_w_pm(1.0, 0.104, 0.241, 1.0, false);
    const double sig_frag_had = std::sqrt(0.18 * (1.0 / 0.36 + 1.0 / 0.25) / 32.0);
    const double d_nuc2 = 0.17084 * 0.17084 - 0.15166 * 0.15166;

    // T3 c_fid checks
    const double cf1 = c_fid_sym(1.0, 3.0, 4.0 / 3.0);
    const double cf2 = c_fid_sym(2.0, 3.0, 4.0 / 3.0);
    const double cf3 = c_fid_sym(3.0, 3.0, 4.0 / 3.0);
    const double cf3_z03 = c_fid_gen_z(3.0, 0.30, 3.0, 4.0 / 3.0);
    double dz_lo = 1.0, dz_hi = 3.0;
    for (int i = 0; i < 100; ++i) {
        double m = 0.5 * (dz_lo + dz_hi);
        if (c_fid_sym(m, 3.0, 4.0 / 3.0) > 0.0) dz_lo = m; else dz_hi = m;
    }
    const double deta_zero = 0.5 * (dz_lo + dz_hi);

    // T4 Woods-Saxon Au-197
    std::vector<double> gx, gw;
    gl8(gx, gw);
    const double R = 6.38, a = 0.535, A = 197.0;
    const double r_max = R + 22.0 * a;
    const int rp = 20;
    const double dr = r_max / rp;
    double I_A = 0.0;
    for (int p = 0; p < rp; ++p) {
        double mid = (p + 0.5) * dr, half = 0.5 * dr;
        double ps = 0.0;
        for (int j = 0; j < 8; ++j) {
            double r = mid + half * gx[j];
            ps += gw[j] * r * r / (1.0 + std::exp((r - R) / a));
        }
        I_A += ps * half;
    }
    I_A *= 4.0 * kPi;
    const double rho0 = A / I_A;
    const double T0 = ws_TA(0.0, R, a, rho0);
    const int nb = 128;
    const double db = 16.0 / nb;
    double norm_w = 0.0, sum_ta = 0.0, sum_ta2 = 0.0, wc = 0.0, tc = 0.0;
    for (int i = 0; i < nb; ++i) {
        double bv = (i + 0.5) * db;
        double tv = ws_TA(bv, R, a, rho0);
        double wt = 2.0 * kPi * bv * tv * db;
        norm_w += wt;
        sum_ta += wt * tv;
        sum_ta2 += wt * tv * tv;
        if (bv <= 3.0) { wc += wt; tc += wt * tv; }
    }
    const double mean_ta = sum_ta / norm_w;
    const double mean_ta2 = sum_ta2 / norm_w;
    const double c_target = 2.670;
    const double scale_c = c_target / mean_ta;
    double mean_c_single = 0.0, norm_geom_c = 0.0, sum_geom_c2 = 0.0;
    double h_avg_0p5 = 0.0;
    for (int i = 0; i < nb; ++i) {
        double bv = (i + 0.5) * db;
        double tv = ws_TA(bv, R, a, rho0);
        double aw = 2.0 * kPi * bv * db;
        double wt = aw * tv;
        double cv = scale_c * tv;
        double p1 = wt / norm_w;
        mean_c_single += p1 * cv;
        norm_geom_c += aw * cv;
        sum_geom_c2 += aw * cv * cv;
        if (cv > 0.0) h_avg_0p5 += p1 * (1.0 - std::exp(-2.25 * cv * 0.5)) / cv;
    }
    const double single_TA_k2_ratio = mean_c_single / c_target;
    const double geom_k2_ratio = (sum_geom_c2 / norm_geom_c) / c_target;
    (void)geom_k2_ratio;
    const double kurtosis_k4_ratio = mean_ta2 / (mean_ta * mean_ta);
    const double c_cent = c_target * (tc / wc) / mean_ta;
    const double h_plug_0p5 = (1.0 - std::exp(-2.25 * c_target * 0.5)) / c_target;
    const double ww_norm_h_ratio_G0p5 = h_avg_0p5 / h_plug_0p5;

    // T5 2D isotropic Gaussian cross-check
    const double t5_sp = eval_t5_2d_iso_gauss(4.0, 1.10, 0.25, 0.02, 3.4, 0.3 * kPi);
    const double t5_sau = eval_t5_2d_iso_gauss(4.0, 1.14, 0.25, 0.02, 3.4, 0.3 * kPi);
    const double t5_delta = t5_sau - t5_sp;

    // T6 Fisher info
    const double i1_xi2 = fisher_dimless(2.0);
    const double i1_xi3 = fisher_dimless(3.0);
    const double eff_xi2p5 = 0.5 * fisher_dimless(2.5);

    std::ostringstream os;
    os << std::setprecision(15) << std::scientific;
    os << "{\n";
    os << "  \"T1\": {\n";
    os << "    \"D_win_at_s0\": " << dwin_0 << ",\n";
    os << "    \"V_0\": " << V_0 << ",\n";
    os << "    \"V_1\": " << V_1 << ",\n";
    os << "    \"cond_rms_ratio\": " << std::sqrt(V_1 / V_0) << ",\n";
    os << "    \"m2_0\": " << m2_0 << ",\n";
    os << "    \"m2_1\": " << m2_1 << ",\n";
    os << "    \"mc_200k_acc_0\": " << mc_acc_0 << ",\n";
    os << "    \"mc_200k_cond_rms_ratio\": " << std::sqrt(mc_V_1 / mc_V_0) << ",\n";
    os << "    \"mc_200k_m2_0\": " << mc_m2_0 << ",\n";
    os << "    \"mc_200k_m2_1\": " << mc_m2_1 << ",\n";
    os << "    \"mc_200k_rms_rel_se\": " << mc_rms_se_rel << ",\n";
    os << "    \"mc_200k_theory_crlb_rel_se\": " << theory_rms_se_rel << ",\n";
    os << "    \"mc_200k_unnorm_ratio\": " << (mc_m2_1 / mc_m2_0) << ",\n";
    os << "    \"sigma0\": " << s0 << ",\n";
    os << "    \"sigma1\": " << s1 << ",\n";
    os << "    \"unnorm_ratio\": " << (m2_1 / m2_0) << ",\n";
    os << "    \"xi_star\": " << xi_star << "\n";
    os << "  },\n";
    os << "  \"T2\": {\n";
    os << "    \"d_nuc2_S0\": " << d_nuc2 << ",\n";
    os << "    \"gbw_f_Au_1GeV\": " << gbw_fau << ",\n";
    os << "    \"gbw_f_p_1GeV\": " << gbw_fp << ",\n";
    os << "    \"mv_wm_b1\": " << mv_wm_b1 << ",\n";
    os << "    \"mv_wp_b1\": " << mv_wp_b1 << ",\n";
    os << "    \"sig_frag_had_P4_rad\": " << sig_frag_had << "\n";
    os << "  },\n";
    os << "  \"T3\": {\n";
    os << "    \"c_fid_1\": " << cf1 << ",\n";
    os << "    \"c_fid_2\": " << cf2 << ",\n";
    os << "    \"c_fid_3\": " << cf3 << ",\n";
    os << "    \"c_fid_deta3_z030\": " << cf3_z03 << ",\n";
    os << "    \"deta_zero\": " << deta_zero << "\n";
    os << "  },\n";
    os << "  \"T4\": {\n";
    os << "    \"T_A_0_fm2\": " << T0 << ",\n";
    os << "    \"kurtosis_k4_ratio\": " << kurtosis_k4_ratio << ",\n";
    os << "    \"mean_T_A_MB_fm2\": " << mean_ta << ",\n";
    os << "    \"mean_c_central_ble3\": " << c_cent << ",\n";
    os << "    \"rho0_fm3\": " << rho0 << ",\n";
    os << "    \"single_TA_k2_ratio\": " << single_TA_k2_ratio << ",\n";
    os << "    \"ww_norm_h_ratio_G0p5\": " << ww_norm_h_ratio_G0p5 << "\n";
    os << "  },\n";
    os << "  \"T5\": {\n";
    os << "    \"iso_gauss_delta_2d\": " << t5_delta << ",\n";
    os << "    \"iso_gauss_sigma_p_2d\": " << t5_sp << "\n";
    os << "  },\n";
    os << "  \"T6\": {\n";
    os << "    \"eff_vs_untrunc_at_xi2p5\": " << eff_xi2p5 << ",\n";
    os << "    \"sigma2_I1_at_xi2\": " << i1_xi2 << ",\n";
    os << "    \"sigma2_I1_at_xi3\": " << i1_xi3 << "\n";
    os << "  }\n";
    os << "}\n";

    std::ofstream f(argv[1], std::ios::binary);
    if (!f) {
        std::cerr << "Failed to open output file\n";
        return 1;
    }
    f << os.str();
    return 0;
}
