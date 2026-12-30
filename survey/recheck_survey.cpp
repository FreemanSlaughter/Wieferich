// Optional independent full-range verification with GCC or Clang and OpenMP.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// g++ -O3 -std=c++17 -fopenmp recheck_survey.cpp -o recheck_survey
// OMP_NUM_THREADS=3 ./recheck_survey
#include <cstdint>
#include <cstdio>
#include <vector>
using U = std::uint64_t;

bool check(U p, U a) {
    const U modulus = p*p;
    U result = 1;
    for (U b = p - 1; b > 0; b >>= 1) {
        if (b & 1) result = (__uint128_t(result)*a) % modulus;
        a = (__uint128_t(a)*a) % modulus;
    }
    return result == 1;
}

int main() {
    constexpr U bound = U(1) << 31;
    std::vector<bool> prime(bound, true);
    for (U d = 2; d * d < bound; ++d)
        if (prime[d])
            for (U n = d*d; n < bound; n += d)
                prime[n] = false;
    const auto &sieve = prime;
    U count = 0;
    #pragma omp parallel for schedule(dynamic, 65536) reduction(+:count)
    for (U p = 3; p < bound; p += 2) {
        if (!sieve[p]) continue;
        ++count;
        for (U a : {2,3,5}) {
            if (check(p,a)) std::printf("%d %d\n", int(a), int(p));
        }
    }
    std::printf("prime_count %d\n", int(count+1));
}
