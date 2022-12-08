#include "../bit_LA.h"

#define NUMBER_IS_2_POW_K(x) ((!((x) & ((x)-1))) && ((x) > 1)) // x is pow(2, k), k=1,2, ...
#define FT_DIRECT -1                                           // Direct transform.
#define FT_INVERSE 1                                           // Inverse transform.
#define bool char
#define true 1
#define false 0
#define max_error 0.001

// BOOL FFT(float *Rdat, float *Idat, int N, int LogN, int Ft_Flag);

// void Test_FFT(char *input, int count, int ln_count);

// char *parse_str(char *str, int *num);

int check_for_bit_LA(number *value);

number multiply_furie(number *value_1, number *value_2);
