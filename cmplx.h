#include <iostream>  // std::cout
#include <algorithm> // std::swap
#include <vector>    // std::vector
#include <stdio.h>
#include <complex>
#include <string.h>

typedef struct cmplx
{
    double real;
    double imag;
} cmplx;

cmplx cmplx_init(double _real, double _imag)
{
    return cmplx{_real, _imag};
}

void print_cmplx(cmplx *value)
{
    printf("Real: %f, imaginary: %f\n", value->real, value->imag);
}

cmplx cmplx_addition(cmplx *value_1, cmplx *value_2)
{
    return cmplx{value_1->real + value_2->real, value_1->imag + value_2->imag};
}

cmplx cmplx_difference(cmplx *value_1, cmplx *value_2)
{
    return cmplx{value_1->real - value_2->real, value_1->imag - value_2->imag};
}

cmplx cmplx_multiply(cmplx *value_1, cmplx *value_2)
{
    return cmplx{value_1->real * value_2->real - value_1->imag * value_2->imag,
                 value_1->imag * value_2->real + value_1->real * value_2->imag};
}

cmplx cmplx_division(cmplx *value_1, cmplx *value_2)
{
    double frst = value_1->real * value_2->real + value_1->imag * value_2->imag;
    double scnd = value_1->imag * value_2->real - value_1->real * value_2->imag;
    double div_ = value_2->real * value_2->real + value_2->imag * value_2->imag;
    return cmplx_init(frst / div_, scnd / div_);
}