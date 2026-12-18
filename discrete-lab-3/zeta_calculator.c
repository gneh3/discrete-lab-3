#include "zeta_calculator.h"
#include <stddef.h>
#include "return_code.h"
#include "math.h"
#include "sieve.h"
#include <stdint.h>
#include <stdlib.h>

static exit_code calculate_zeta_limit(double s, double eps, size_t* limit)
{
	if (limit == NULL || s <= 1 || eps <= 0 || !isfinite(eps) || !isfinite(s))
		return STATUS_WRONG_DATA;

	/* ZETA, well
		Z(s)=SUM[n=1 +inf](1/n^s)
		how to predict when stop
		if we need first N elems to get eps accuracity then
		we have remainder = SUM[n=N+1](1/n^s)
		after that we can group it by 2^m terms where m is each new brand iteration of grouping
		if RemainderN=4=1/5^s+1/6^s+1/7^s+1/8^s+...+ the part from 1/5^s+...+1/8^s we can measure as
		Pt1 < 4/4^s that is N elems (N/N^s in gereral case).
		then we group by 2N, 4N and so over.
		we get formula RN < 1/N^(s-1)+1/(2N)^(s-1)+(4N)^(s-1)... that is infinitely decreasing so we can
		count a sum after setting 1/N^(s-1) aside: q=(1/2^(s-1))<1 cuz s>1
		we've got RN<1/(N^(s-1)*(1-2^(1-s))), doesn't it great?
		our RN is < 1/N^(s-1)*(1-2^(1-s)) <= eps so extract N from eq for given eps to get N so RN < eps
		N >= (1/(eps(1-2^(1-s))))^(1/(s-1)) ok?
*/

	double q = pow(2, 1 - s);
	double exponent = 1/(s - 1);
	double n = ceil(pow(1/(eps * (1 - q)), exponent));

	if (!isfinite(n) || n >= (double)SIZE_MAX)
		return STATUS_OVERFLOW;

	*limit = (size_t)n;

	return STATUS_SUCCESS;
}

exit_code calculate_zeta_by_sum(double s, double eps, double* result)
{
	if (result == NULL || s <= 1 || eps <= 0 || !isfinite(eps) || !isfinite(s))
		return STATUS_WRONG_DATA;

	double sum = 0;

	size_t elements_N = 0;
	exit_code limit_getting_status = calculate_zeta_limit(s, eps, &elements_N);
	
	if (limit_getting_status != STATUS_SUCCESS)
		return limit_getting_status;

	// when we summing from smaller to bigger we get less math error in result in double
	for (size_t i = elements_N; i > 0; i--)
	{
		sum += pow((double)i, -s);

		if (!isfinite(sum))
			return STATUS_OVERFLOW;
	}

	*result = sum;

	return STATUS_SUCCESS;
}

exit_code calculate_zeta_by_product(double s, double eps, double* result) 
{
	if (result == NULL || s <= 1 || eps <= 0 || !isfinite(eps) || !isfinite(s))
		return STATUS_WRONG_DATA;

	/*
		if S(N) zeta by sum and P(N) by product, Z(s) -- zeta origin and
		SN<=PN<=Zeta cuz multiplying first (1-1/p^s)^(-1) gives more elems then in SN by combinations
		and zeta is infinite so it's bigger (every brand new item in row is positive)
		so we can use our calculate_zeta_limit func
	*/

	size_t elements_lim = 0;
	exit_code limit_getting_status = calculate_zeta_limit(s, eps, &elements_lim);

	if (limit_getting_status != STATUS_SUCCESS)
		return limit_getting_status;

	if (elements_lim == 1)
	{
		*result = 1;
		return STATUS_SUCCESS;
	}

	bool* sieve = NULL;
	exit_code sieve_exit = eratosthenes_sieve(elements_lim, &sieve);
	if (sieve_exit != STATUS_SUCCESS)
		return sieve_exit;

	double res = 1;
	
	for (size_t i = 2; i <= elements_lim; i++)
	{
		// [ /= (1-p^(-s)) ]
		if (sieve[i] == true)
			res /= 1 - pow((double)i, -s);
	}

	free(sieve);

	*result = res;

	return STATUS_SUCCESS;
}