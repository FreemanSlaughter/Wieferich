// Exhaustive finite survey of Wieferich primes for bases 2, 3, and 5.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// c++ -O3 -std=c++17 prime_survey.cpp -o prime_survey
// ./prime_survey 31 > prime_survey.txt
//
// W_a counts odd primes p not dividing a with a^(p-1) = 1 mod p^2.
// pi counts all primes. Each row gives dyadic and cumulative counts.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
constexpr std::array<U, 3> bases = {2, 3, 5};

// Compute a^(p-1) in base p, keeping exactly the low two digits.
// All intermediates fit in U for p < 2^31 and a <= 5.
bool wieferich(U a, U p) {
    if (a % p == 0) return false;
    U lo = 1, hi = 0;
    U bit = 1;
    while (bit <= (p - 1) / 2) bit *= 2;
    for (; bit; bit /= 2) {
        const U square = lo * lo;
        hi = (2 * hi * lo + square / p) % p;
        lo = square % p;
        if ((p - 1) & bit) {
            hi = (hi * a + (lo * a) / p) % p;
            lo = (lo * a) % p;
        }
    }
    if (lo != 1) throw std::logic_error("Fermat check failed");
    return hi == 0;
}

int main(int argc, char **argv) {
    const std::string arg = argc == 2 ? argv[1] : "";
    const int k = arg.empty() || arg.size() > 2 ||
        arg.find_first_not_of("0123456789") != std::string::npos ? 0 : std::stoi(arg);
    if (k < 1 || k > 31) {
        std::cerr << "Usage: prime_survey k  (1 <= k <= 31, limit 2^k)\n";
        return 1;
    }
    const U limit = U(1) << k;
    std::vector<U> primes;
    for (U d = 3; d * d <= limit; d += 2) {
        bool prime = true;
        for (U q : primes) {
            if (q * q > d) break;
            if (d % q == 0) { prime = false; break; }
        }
        if (prime) primes.push_back(d);
    }
    std::array<std::vector<U>, 3> hits;
    std::cout << "X primes_interval pi W2_interval W2 W3_interval W3 W5_interval W5\n";
    U pi = 1; // the prime 2
    for (int e = 1; e <= k; ++e) {
        const U x = U(1) << e;
        U count = e == 1 ? 1 : 0;
        std::array<U, 3> w{};
        // Each segment contains only odd candidates start + 2*i.
        constexpr U span = U(1) << 17;
        for (U start = x / 2 + 1; e > 1 && start < x; start += span) {
            const U stop = std::min(start + span, x + 1);
            std::vector<char> composite((stop - start) / 2);
            for (U q : primes) {
                if (q * q >= stop) break;
                U p = std::max(q * q, ((start + q - 1) / q) * q);
                if (p % 2 == 0) p += q;
                for (; p < stop; p += 2 * q) composite[(p - start) / 2] = 1;
            }
            for (U p = start; p < stop; p += 2) {
                if (composite[(p - start) / 2]) continue;
                ++count;
                ++pi;
                for (int i = 0; i < 3; ++i) {
                    if (wieferich(bases[i], p)) {
                        ++w[i];
                        hits[i].push_back(p);
                    }
                }
            }
        }
        std::cout << x << ' ' << count << ' ' << pi;
        for (int i = 0; i < 3; ++i) std::cout << ' ' << w[i] << ' ' << hits[i].size();
        std::cout << std::endl;
    }
    for (int i = 0; i < 3; ++i) {
        std::cout << "base_" << bases[i];
        for (U p : hits[i]) std::cout << ' ' << p;
        std::cout << '\n';
    }
}
