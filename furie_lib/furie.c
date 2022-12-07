
#include "furie.h"

BOOL FFT(float *Rdat, float *Idat, int N, int LogN, int Ft_Flag)
{
    // parameters error check:
    if ((Rdat == NULL) || (Idat == NULL))
        return FALSE;
    if ((N > 16384) || (N < 1))
        return FALSE;
    if (!NUMBER_IS_2_POW_K(N))
        return FALSE;
    if ((LogN < 2) || (LogN > 14))
        return FALSE;
    if ((Ft_Flag != FT_DIRECT) && (Ft_Flag != FT_INVERSE))
        return FALSE;

    register int i, j, n, k, io, ie, in, nn;
    float ru, iu, rtp, itp, rtq, itq, rw, iw, sr;

    static const float Rcoef[14] =
        {-1.0000000000000000F, 0.0000000000000000F, 0.7071067811865475F,
         0.9238795325112867F, 0.9807852804032304F, 0.9951847266721969F,
         0.9987954562051724F, 0.9996988186962042F, 0.9999247018391445F,
         0.9999811752826011F, 0.9999952938095761F, 0.9999988234517018F,
         0.9999997058628822F, 0.9999999264657178F};
    static const float Icoef[14] =
        {0.0000000000000000F, -1.0000000000000000F, -0.7071067811865474F,
         -0.3826834323650897F, -0.1950903220161282F, -0.0980171403295606F,
         -0.0490676743274180F, -0.0245412285229122F, -0.0122715382857199F,
         -0.0061358846491544F, -0.0030679567629659F, -0.0015339801862847F,
         -0.0007669903187427F, -0.0003834951875714F};

    nn = N >> 1;
    ie = N;
    for (n = 1; n <= LogN; n++)
    {
        rw = Rcoef[LogN - n];
        iw = Icoef[LogN - n];
        if (Ft_Flag == FT_INVERSE)
            iw = -iw;
        in = ie >> 1;
        ru = 1.0F;
        iu = 0.0F;
        for (j = 0; j < in; j++)
        {
            for (i = j; i < N; i += ie)
            {
                io = i + in;
                rtp = Rdat[i] + Rdat[io];
                itp = Idat[i] + Idat[io];
                rtq = Rdat[i] - Rdat[io];
                itq = Idat[i] - Idat[io];
                Rdat[io] = rtq * ru - itq * iu;
                Idat[io] = itq * ru + rtq * iu;
                Rdat[i] = rtp;
                Idat[i] = itp;
            }

            sr = ru;
            ru = ru * rw - iu * iw;
            iu = iu * rw + sr * iw;
        }

        ie >>= 1;
    }

    for (j = i = 1; i < N; i++)
    {
        if (i < j)
        {
            io = i - 1;
            in = j - 1;
            rtp = Rdat[in];
            itp = Idat[in];
            Rdat[in] = Rdat[io];
            Idat[in] = Idat[io];
            Rdat[io] = rtp;
            Idat[io] = itp;
        }

        k = nn;

        while (k < j)
        {
            j = j - k;
            k >>= 1;
        }

        j = j + k;
    }

    if (Ft_Flag == FT_DIRECT)
        return TRUE;

    rw = 1.0F / N;

    for (i = 0; i < N; i++)
    {
        Rdat[i] *= rw;
        Idat[i] *= rw;
    }

    return TRUE;
}

void Test_FFT(char *input, int count, int ln_count)
{
    float *Re = (float *)malloc(count * sizeof(float));
    float *Im = (float *)malloc(count * sizeof(float));
    float *_Re = (float *)malloc(count * sizeof(float));
    float *_Im = (float *)malloc(count * sizeof(float));
    int i;
    // формируем сигнал
    for (i = 0; i < count; i++)
    {
        Re[i] = (float)input[i];
        Im[i] = 0.0;
        _Re[i] = (float)input[i];
        _Im[i] = 0.0;
    }
#ifdef DEBUG
    printf("Start\n");
    for (i = 0; i < count; i++)
    {
        printf("%10.6f  %10.6f\n", Re[i], Im[i]);
    }
#endif
    FFT(Re, Im, count, ln_count, FT_DIRECT); // вычисляем прямое БПФ
#ifdef DEBUG
    printf("Furie\n");
    for (i = 0; i < count; i++)
    {
        printf("%10.6f  %10.6f\n", Re[i], Im[i]);
    }
#endif
    FFT(Re, Im, count, ln_count, FT_INVERSE);
#ifdef DEBUG
    printf("Rev\n");
    for (i = 0; i < count; i++)
    {
        printf("%10.6f  %10.6f\n", Re[i], Im[i]);
    }
#endif
    for (i = 0; i < count; i++)
    {
        if (abs(_Re[i] - Re[i]) > max_error || abs(Im[i]) > max_error)
            printf("ERROR!\n");
    }
}

char *parse_str(char *str, int *num)
{
    char *res = (char *)malloc(1);
    int size = 1, count = 0;
    char *c = str;
    while (*c != '\0')
    {
        res[count++] = *(c++) - '0';
        if (!(size ^ count))
        {
            char *buff = (char *)malloc(size);
            memcpy(buff, res, count);
            free(res);
            size <<= 1;
            res = (char *)malloc(size);
            memcpy(res, buff, count);
            free(buff);
        }
    }
    *num = count;

    return res;
}

int check_for_bit_LA(number *value)
{
    int num, count, ln_count = 0;
    char *mas1 = (char *)malloc(value->current_count);
    memcpy(mas1, value->mas, value->current_count);
    count = value->current_count;

    printf("Resize str to num = %d, cur_c = %d\n", num, value->current_count);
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