//_________________________________________________________________________________________
//_________________________________________________________________________________________
//
// NAME:          FFT.
// PURPOSE:       Быстрое преобразование Фурье: Комплексный сигнал в комплексный спектр и обратно.
//                В случае действительного сигнала в мнимую часть (Idat) записываются нули.
//                Количество отсчетов - кратно 2**К - т.е. 2, 4, 8, 16, ... (см. комментарии ниже).
//
//
// PARAMETERS:
//
//    float *Rdat    [in, out] - Real part of Input and Output Data (Signal or Spectrum)
//    float *Idat    [in, out] - Imaginary part of Input and Output Data (Signal or Spectrum)
//    int    N       [in]      - Input and Output Data length (Number of samples in arrays)
//    int    LogN    [in]      - Logarithm2(N)
//    int    Ft_Flag [in]      - Ft_Flag = FT_ERR_DIRECT  (i.e. -1) - Direct  FFT  (Signal to Spectrum)
//		                 Ft_Flag = FT_ERR_INVERSE (i.e.  1) - Inverse FFT  (Spectrum to Signal)
//
// RETURN VALUE: false on parameter error
//_________________________________________________________________________________________
//
// NOTE: In this algorithm N and LogN can be only:
//       N    = 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384;
//       LogN = 2, 3,  4,  5,  6,   7,   8,   9,   10,   11,   12,   13,    14;
//_________________________________________________________________________________________
//_________________________________________________________________________________________

#include "furie_lib/furie.h"

int main(int argc, char *argv[])
{
    int num, count, ln_count = 0;
    char *str = argv[1];
    char *mas1 = parse_str(str, &num);
    count = num;

    printf("Resize str to num = %d\n", num, ln_count);
    num = 1;
    do
    {
        num <<= 1;
        ln_count += 1;
    } while (count > num);
    mas1 = (char *)realloc(mas1, num);
    for (int i = count; i < num; i++)
        mas1[i] = 0;

    for (size_t i = 0; i < num; i++)
    {
        printf("%d", mas1[i]);
    }
    printf(" %d %d\nTEST!!!\n", num, ln_count);

    Test_FFT(mas1, num, ln_count);
}