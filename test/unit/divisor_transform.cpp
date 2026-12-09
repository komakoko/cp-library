#include "math/divisor_transform.hpp"
#include <cassert>
#include <random>

int main() {
	std::mt19937 rng(20261209);
	for (int n = 0; n <= 130; ++n) {
		std::vector<long long> a(n);
		for (auto &x : a) x = static_cast<int>(rng() % 201) - 100;
		auto divisor_sums = a, multiple_sums = a;
		for (int i = 1; i < n; ++i)
			for (int j = 1; j < n; ++j) {
				if (i != j && i % j == 0) divisor_sums[i] += a[j];
				if (i != j && j % i == 0) multiple_sums[i] += a[j];
			}

		auto divisors = a, multiples = a;
		divisor_zeta_transform(divisors);
		multiple_zeta_transform(multiples);
		assert(divisors == divisor_sums && multiples == multiple_sums);
		divisor_mobius_transform(divisors);
		multiple_mobius_transform(multiples);
		assert(divisors == a && multiples == a);

		const auto primes = prime_sieve(a.size());
		divisor_zeta_transform(divisors, primes);
		multiple_zeta_transform(multiples, primes);
		assert(divisors == divisor_sums && multiples == multiple_sums);
		divisor_mobius_transform(divisors, primes);
		multiple_mobius_transform(multiples, primes);
		assert(divisors == a && multiples == a);
	}
}
