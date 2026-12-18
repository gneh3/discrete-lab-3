#pragma once

#include <stdbool.h>
#include <stddef.h>
#include "return_code.h"

exit_code eratosthenes_sieve(size_t n, bool** primes);
exit_code calculate_sieve_mu(size_t n, const bool* primes, int** mu);
exit_code calculate_sieve_phi(size_t n, const bool* primes, int** phi);
exit_code calculate_sieve_tau(size_t n, int** tau);
