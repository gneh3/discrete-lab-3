#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "zeta_calculator.h"
#include "sieve.h"

int main(void)
{
	// 48
	double eps = 0.00001;
	double sum = 0;
	double product = 0;
	double pi = acos(-1.0);

	exit_code status = calculate_zeta_by_sum(2, eps, &sum);
	if (status == STATUS_SUCCESS)
		status = calculate_zeta_by_product(2, eps, &product);

	if (status != STATUS_SUCCESS)
	{
		printf("Zeta error: %d\n", status);
		return status;
	}

	printf("zeta(2), eps = %f\n", eps);
	printf("sum     = %.9f\n", sum);
	printf("product = %.9f\n", product);
	printf("pi^2/6  = %.9f\n\n", pi * pi / 6);

	// 49
	size_t n = 12;
	bool* primes = NULL;
	int* mu = NULL;
	int* phi = NULL;
	int* tau = NULL;

	status = eratosthenes_sieve(n, &primes);
	if (status == STATUS_SUCCESS)
		status = calculate_sieve_mu(n, primes, &mu);
	if (status == STATUS_SUCCESS)
		status = calculate_sieve_phi(n, primes, &phi);
	if (status == STATUS_SUCCESS)
		status = calculate_sieve_tau(n, &tau);

	if (status == STATUS_SUCCESS)
	{
		printf("n\tprime\tmu\tphi\ttau\n");
		for (size_t i = 1; i <= n; i++)
			printf("%zu\t%d\t%d\t%d\t%d\n", i, primes[i], mu[i], phi[i], tau[i]);
	}
	else
		printf("Sieve error: %d\n", status);

	free(primes);
	free(mu);
	free(phi);
	free(tau);

	return status;
}
