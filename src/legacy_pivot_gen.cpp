// Exact standalone PC-13799 generator for the legacy exploratory MC audit (proof.md Section 1.5).
// Extracted verbatim from the id==13799 branch of the original multi-problem driver (other problems omitted).
//
// Build (zero warnings, GCC/libstdc++ 14.3.0; exact flags reproducing all 4 SHA-256 digests on x86_64/EPYC Milan):
//   g++ -std=c++17 -O3 -fopenmp -march=native -Wall -Wextra -Wpedantic -Werror src/legacy_pivot_gen.cpp -o legacy_pivot_gen
// (Portable check without -march=native also compiles cleanly with -std=c++17 -O2 -fopenmp -Wall -Wextra -Wpedantic -Werror.)
//
// Full regeneration (4 tasks, 8,192 rows x 131,072 draws = 1,073,741,824 draws per task; 4,294,967,296 total):
//   for t in 0 1 2 3; do ./legacy_pivot_gen "$t" "results_${t}.json"; done
//
// Quick smoke check (8 rows x 1,024 draws):
//   ./legacy_pivot_gen 0 smoke_0.json --test
//
// Exact per-row 64-bit Mersenne Twister seed:
//   seed(t, i) = (13799ULL << 32) + (static_cast<uint64_t>(t) << 24) + static_cast<uint64_t>(i)
//
// Note: The unused draw `x = 2.0 * U() - 1.0` per iteration is intentionally preserved from the
// original multi-problem loop so that the RNG stream matches the audited files bit-for-bit.
// Exact bit-level replay of std::uniform_real_distribution / std::normal_distribution requires the
// same C++ standard library implementation (here libstdc++ from GCC (SUSE Linux) 14.3.0); statistical
// properties agree on any conforming ISO C++17 implementation.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

inline double sq(double x) {
    return x * x;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3 || argc > 4) {
        std::cerr << "Usage: " << argv[0] << " <task:0-3> <out.json> [--test]\n";
        return 1;
    }
    constexpr int id = 13799;
    const int t = std::atoi(argv[1]);
    if (t < 0 || t > 3) {
        std::cerr << "ERROR: task must be in 0..3\n";
        return 1;
    }
    const bool test = (argc == 4 && std::string(argv[3]) == "--test");
    if (argc == 4 && !test) {
        std::cerr << "ERROR: unrecognized optional flag: " << argv[3] << "\n";
        return 1;
    }

    const int n = test ? 8 : 8192;
    const int N = test ? 1024 : 131072;
    std::vector<std::string> rows(static_cast<std::size_t>(n));

#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < n; ++i) {
        const std::uint64_t seed =
            (static_cast<std::uint64_t>(id) << 32) +
            (static_cast<std::uint64_t>(t) << 24) +
            static_cast<std::uint64_t>(i);
        std::mt19937_64 gen(seed);
        std::uniform_real_distribution<double> uni;
        std::normal_distribution<double> norm;
        auto U = [&]() { return uni(gen); };
        auto G = [&]() { return norm(gen); };

        std::ostringstream s;
        s << std::setprecision(11) << '[';
        int col = 0;
        auto put = [&](double val) {
            if (col++) {
                s << ',';
            }
            s << val;
        };

        const double u = U();
        const double v = U();
        double a = 0.0;
        double b = 0.0;
        double e = 0.0;
        const double cut = 0.6 + 0.5 * static_cast<double>(t);

        for (int k = 0; k < N; ++k) {
            const double x = 2.0 * U() - 1.0;  // preserved draw from original driver
            (void)x;
            const double p = (0.15 + u) * G() + 0.35 * G();
            const double q = p + v * G();
            const double A = (std::abs(p) < cut) ? (p * p) : 0.0;
            const double B = (std::abs(q) < cut) ? (q * q) : 0.0;
            a += A;
            b += B;
            e += sq(B - A);
        }
        a /= static_cast<double>(N);
        b /= static_cast<double>(N);
        const double ratio = (std::abs(a) > 1e-12) ? (b / a) : 0.0;
        const double se = std::sqrt(std::max(0.0, e / static_cast<double>(N) - sq(b - a)) / static_cast<double>(N));
        put(u);
        put(v);
        put(a);
        put(b);
        put(ratio);
        put(se);
        rows[static_cast<std::size_t>(i)] = s.str() + "]";
    }

    std::ofstream f(argv[2], std::ios::binary);
    if (!f) {
        std::cerr << "ERROR: cannot open output file " << argv[2] << "\n";
        return 1;
    }
    f << R"({"pc":)" << id << R"(,"task":)" << t
      << R"(,"columns":["u","v","baseline","variant","ratio","delta_se"],"rows":[)";
    for (int i = 0; i < n; ++i) {
        f << (i ? "," : "") << rows[static_cast<std::size_t>(i)];
    }
    f << "]}\n";
    return 0;
}
