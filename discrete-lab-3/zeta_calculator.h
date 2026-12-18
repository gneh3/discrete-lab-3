#pragma once

#include "return_code.h"
#include <stddef.h>

exit_code calculate_zeta_by_sum(double s, double eps, double* result);
exit_code calculate_zeta_by_product(double s, double eps, double* result);