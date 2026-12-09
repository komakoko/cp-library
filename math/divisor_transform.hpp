#ifndef DIVISOR_TRANSFORM_HPP
#define DIVISOR_TRANSFORM_HPP

#include "../components/divisor_zeta.hpp"
#include <cstddef>
#include <vector>

template <class T>
void divisor_zeta_transform(std::vector<T> &a) { divisor_zeta(a); }

template <class T>
void divisor_zeta_transform(std::vector<T> &a, const std::vector<std::size_t> &primes) { divisor_zeta(a, primes); }

template <class T>
void divisor_mobius_transform(std::vector<T> &a) { divisor_zeta<true>(a); }

template <class T>
void divisor_mobius_transform(std::vector<T> &a, const std::vector<std::size_t> &primes) { divisor_zeta<true>(a, primes); }

template <class T>
void multiple_zeta_transform(std::vector<T> &a) { divisor_zeta<false, true>(a); }

template <class T>
void multiple_zeta_transform(std::vector<T> &a, const std::vector<std::size_t> &primes) { divisor_zeta<false, true>(a, primes); }

template <class T>
void multiple_mobius_transform(std::vector<T> &a) { divisor_zeta<true, true>(a); }

template <class T>
void multiple_mobius_transform(std::vector<T> &a, const std::vector<std::size_t> &primes) { divisor_zeta<true, true>(a, primes); }

#endif
