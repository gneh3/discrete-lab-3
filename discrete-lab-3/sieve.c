#include "sieve.h"
#include "return_code.h"
#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>

exit_code eratosthenes_sieve(size_t n, bool** primes)
{
	if (primes == NULL || n <= 1)
		return STATUS_WRONG_DATA;

	bool* primes_ar = malloc(sizeof(bool) * (n+1));
	
	if (primes_ar == NULL)
		return STATUS_ALLOCATION_ERROR;
	
	for (size_t i = 0; i <= n; i++)
		primes_ar[i] = true;

	primes_ar[0] = false;
	primes_ar[1] = false;

	for (size_t i = 2; i <= n/i; i++)
	{
		if (primes_ar[i] != false)  // at the machine code level it is completely equivalent to primes_ar[i]
			for (size_t j = i*i; j <= n; j+=i)
				primes_ar[j] = false;
	}

	*primes = primes_ar;

	return STATUS_SUCCESS;
}

exit_code calculate_sieve_tau(size_t n, int** tau)
{
	if (tau == NULL || n == 0 || n > 10000000)
		return STATUS_WRONG_DATA;

	int* tau_ar = calloc(n + 1, sizeof(int));

	if (tau_ar == NULL)
		return STATUS_ALLOCATION_ERROR;

	for (size_t i = 1; i <= n; i++)
		for (size_t j = i; j <= n; j += i)
			tau_ar[j]++;

	*tau = tau_ar;

	return STATUS_SUCCESS;
}

exit_code calculate_sieve_mu(size_t n, const bool* primes, int** mu)
{
	if (mu == NULL || primes == NULL || n == 0 || n > 10000000)
		return STATUS_WRONG_DATA;

	int* mu_ar = malloc(sizeof(int) * (n + 1));

	if (mu_ar == NULL)
		return STATUS_ALLOCATION_ERROR;

	mu_ar[0] = 0;
	for (size_t i = 1; i <= n; i++)
		mu_ar[i] = 1;

	for (size_t i = 2; i <= n; i++)
	{
		if (primes[i] == false)
			continue;

		// each prime divisor changes the sign once
		for (size_t j = i; j <= n; j += i)
			mu_ar[j] *= -1;

		// if i^2 divides j then mu is 0
		if (i <= n / i)
			for (size_t j = i * i; j <= n; j += i * i)
				mu_ar[j] = 0;
	}

	*mu = mu_ar;

	return STATUS_SUCCESS;
}

exit_code calculate_sieve_phi(size_t n, const bool* primes, int** phi)
{
	if (phi == NULL || primes == NULL || n == 0 || n > 10000000)
		return STATUS_WRONG_DATA;

	int* phi_ar = malloc(sizeof(int) * (n + 1));

	if (phi_ar == NULL)
		return STATUS_ALLOCATION_ERROR;

	for (size_t i = 0; i <= n; i++)
		phi_ar[i] = (int)i;

	// multiply by (1 - 1/p) for each prime that divides p
	// if we had A on prev iter, A(1-1/i)=A-A/i == A-=A/i
	for (size_t i = 2; i <= n; i++)
		if (primes[i] == true)
			for (size_t j = i; j <= n; j += i)
				phi_ar[j] -= phi_ar[j] / (int)i;

	*phi = phi_ar;

	return STATUS_SUCCESS;
}

