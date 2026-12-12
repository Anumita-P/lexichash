// Order-3 Markov reads for the composition null (batch 47).
// Input: a table of 256 counts (4-mers, codes A0 T1 G2 C3, index 64*a+16*b+4*c+d) and a list of read lengths.
// Output: FASTA with one read per length, the first 3 bases drawn from the 3-mer frequencies, then each base from
// P(base | previous 3). Deterministic for a given seed (xorshift64*).
//   gcc -O3 -march=native -o markov_reads markov_reads.c
//   markov_reads counts.txt lengths.txt seed > out.fasta
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

static uint64_t s;
static double urand(void)
{
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return ((s * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
}

int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: %s counts lengths seed\n", argv[0]); return 1; }
    double c4[256], c3[64] = {0}, cum3[64], cum[64][4];
    FILE *f = fopen(argv[1], "r");
    for (int i = 0; i < 256; ++i) if (fscanf(f, "%lf", &c4[i]) != 1) return 2;
    fclose(f);
    for (int i = 0; i < 256; ++i) c3[i >> 2] += c4[i];
    double tot = 0; for (int i = 0; i < 64; ++i) tot += c3[i];
    double acc = 0; for (int i = 0; i < 64; ++i) { acc += c3[i] / tot; cum3[i] = acc; }
    for (int i = 0; i < 64; ++i) { double a = 0; for (int b = 0; b < 4; ++b) { a += c4[4 * i + b] / c3[i]; cum[i][b] = a; } }
    s = 0x9E3779B97F4A7C15ULL ^ (uint64_t)atoll(argv[3]) * 0xBF58476D1CE4E5B9ULL; if (!s) s = 1;
    const char B[4] = {'A', 'T', 'G', 'C'};
    FILE *lf = fopen(argv[2], "r");
    long len; int r = 0;
    char *buf = NULL; long cap = 0;
    while (fscanf(lf, "%ld", &len) == 1)
    {
        if (len + 1 > cap) { cap = len + 1; buf = realloc(buf, cap); }
        double u = urand(); int k = 0; while (k < 63 && u > cum3[k]) ++k;
        int x = k;
        buf[0] = B[(x >> 4) & 3]; buf[1] = B[(x >> 2) & 3]; buf[2] = B[x & 3];
        for (long i = 3; i < len; ++i)
        {
            double v = urand(); int b = 0; while (b < 3 && v > cum[x][b]) ++b;
            buf[i] = B[b];
            x = ((x << 2) | b) & 63;
        }
        buf[len] = 0;
        printf(">sim_%d\n%s\n", r++, buf);
    }
    fclose(lf);
    return 0;
}
