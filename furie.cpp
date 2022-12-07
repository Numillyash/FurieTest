#include "cmplx.h"
#include <unistd.h>
using namespace std;

typedef complex<double> cd; // STL-ное комплексное число. Нам нужен double, ведь мы работает с sin и cos

#define alloc_cd(cap) (cd *)malloc(cap * sizeof(cd))

cd *fft(cd *as, int cap)
{
    int n = cap;
    int k = 0; // Длина n в битах
    while ((1 << k) < n)
        k++;
    // cout << " alloc " << endl;
    int *rev = (int *)malloc(n << 2);
    rev[0] = 0;
    int high1 = -1;
    for (int i = 1; i < n; i++)
    {
        if ((i & (i - 1)) == 0) // Проверка на степень двойки. Если i ей является, то i-1 будет состоять из кучи единиц.
            high1++;
        rev[i] = rev[i ^ (1 << high1)];   // Переворачиваем остаток
        rev[i] |= (1 << (k - high1 - 1)); // Добавляем старший бит
        // cout << i << " rev[i] = " << rev[i] << endl;
    }
    // cout << " alloc " << endl;
    cd *roots = alloc_cd(n);
    for (int i = 0; i < n; i++)
    {
        double alpha = 2 * M_PI * i / n;
        roots[i] = cd(cos(alpha), sin(alpha));
    }
    // cout << " alloc " << endl;
    cd *cur = alloc_cd(n);
    // for (int i = 0; i < n; i++)
    //     cur[i] = as[rev[i]];
    for (int i = 0; i < n; i++)
    {
        int ri = 0;
        for (int i2 = 0; i2 < k; i2++)          // Перебираем биты от младших к старшим
            ri = (ri << 1) | !!(i & (1 << i2)); // И приписываем в конец числа
        cur[i] = as[ri];

        // cout << i << " ri = " << ri << endl;
    }
    // cout << " alloc " << endl;
    cd *ncur = alloc_cd(n);
    for (int len = 1; len < n; len <<= 1)
    {
        memset(ncur, 0, n << 2);
        int rstep = n / (len * 2);

        for (int pdest = 0; pdest < n; pdest += len)
        {
            for (int i = 0; i < len; i++, pdest++)
            {
                cd val = roots[i * rstep] * cur[pdest + len];
                ncur[pdest] = cur[pdest] + val;
                ncur[pdest + len] = cur[pdest] - val;
            }
        }
        memcpy(cur, ncur, n << 2);
    }
    // cout << " free " << endl;
    free(rev);
    free(ncur);
    free(roots);
    return cur;
}

cd *fft_rev(cd *as, int cap)
{
    cd *res = fft(as, cap);
    for (int i = 0; i < cap; i++)
        res[i] /= cap;
    cd *rev = alloc_cd(cap);
    for (size_t i = 0; i < cap; i++)
        rev[i] = res[cap - i - 1];
    free(res);
    return res;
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

int main()
{
    cmplx a = cmplx_init(1, 1);
    print_cmplx(&a);
    int fsrt = 256;
    int scnd = 1024;
    int num, count;
    char *str = "01101";
    char *mas1 = parse_str(str, &num);
    count = num;
    if (((num != 1) && (num & (num - 1))))
    {
        num = 1;
        do
        {
            num <<= 1;
        } while (count > num);
        mas1 = (char *)realloc(mas1, num);
        for (int i = count; i < num; i++)
            mas1[i] = 0;
    }
    for (size_t i = 0; i < num; i++)
    {
        printf("%d", mas1[i]);
    }
    printf(" %d\n", num);
    cd *mas = alloc_cd(num);
    for (int i = 0; i < num; i++)
    {
        mas[i] = (complex<double>(mas1[i], 0));
    }
    cd *res = fft(mas, num);
    for (int i = 0; i < num; i++)
    {
        cout << "Size: " << num << " Real: " << res[i].real() << ", imag: " << res[i].imag() << endl;
    }
    cd *res_rev = fft_rev(res, num);
    for (int i = 0; i < num; i++)
    {
        cout << "Size: " << num << " Real: " << res_rev[i].real() << ", imag: " << res_rev[i].imag() << endl;

        cout << res_rev[i].real() << endl;
    }
    cout << endl;
    // vector<cd> a, b; // Многочлены
    // // Чтение многочленов

    // vector<cd> a_vals = fft(a);
    // vector<cd> b_vals = fft(b);
    // vector<cd> c_vals(a_vals.size());

    // for (int i = 0; i < a_vals.size(); i++)
    //     c_vals[i] = a_vals[i] * b_vals[i];

    // vector<cd> c = fft_rev(c_vals);
}