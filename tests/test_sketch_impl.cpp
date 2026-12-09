// Test for the faster sketch implementations against the reference, on random, repetitive and read-end-adversarial sequences:
//   batch 32: get_candidate_locs_fast must return exactly what get_candidate_locs returns (candidate start positions in the same
//             order AND n_matching), and lexicographic_first_fast the same 64-bit sketch as lexicographic_first;
//   batch 38: get_candidate_locs_bitmap the same candidates and n_matching, lexicographic_first_bitmap the same sketch;
//             lexicographic_first_sa (suffix-array descent) the same sketch;
//   batch 39: sa_descend the same start as the reference, and the same start as the old minimum-start scan.
//
//   g++ -std=c++17 -fopenmp -O2 tests/test_sketch_impl.cpp -o /tmp/test_sketch_impl -lz && /tmp/test_sketch_impl
#define main lexichash_main_unused
#include "../mycode/lexic_hash.cpp"
#undef main

static long long n_checked = 0, n_tied = 0, n_empty_ret = 0;

static void fail(const string &what, const vector<int> &seq, const vector<int> &mask)
{
    cout << "FAIL: " << what << " (len " << seq.size() << ", MIN_K " << MIN_K << ", MAX_K " << MAX_K << ", perm " << perm_mode << ")\nseq:";
    for (int x : seq)
        cout << x;
    cout << "\nmask:";
    for (int x : mask)
        cout << x;
    cout << endl;
    exit(1);
}

// batch 39: the walk as it was before (minimum start found by scanning the final range), kept here only to compare
static int sa_descend_scan_min(const SAReadIndex &R, const vector<int> &mask)
{
    int lo = 0, hi = R.n;
    for (int j = 0; j < MAX_K && hi - lo > 1; ++j)
    {
        if (R.len[lo] == j)
            ++lo;
        int bnd[5];
        bnd[0] = lo;
        bnd[4] = hi;
        int t = lo;
        for (int c = 0; c < 4; ++c)
        {
            while (t < hi && code_at(R.key[t], j) == c)
                ++t;
            bnd[c + 1] = t;
        }
        int best = 4, bc = -1;
        for (int c = 0; c < 4; ++c)
            if (bnd[c + 1] > bnd[c])
            {
                int r = base_rank(c, mask[j]);
                if (r < best)
                {
                    best = r;
                    bc = c;
                }
            }
        lo = bnd[bc];
        hi = bnd[bc + 1];
    }
    int s = R.start[lo];
    for (int t = lo + 1; t < hi; ++t)
    {
        if (R.len[t] != MAX_K || R.key[t] != R.key[lo]) // the claim behind batch 39: all ties are full-length, equal keys
        {
            cout << "FAIL: tie with a short or different entry" << endl;
            exit(1);
        }
        s = min(s, R.start[t]);
    }
    return s;
}

static void compare(const vector<int> &seq, const vector<int> &mask, CandWorkspace &w)
{
    auto [ref_cands, ref_nm] = get_candidate_locs(seq, mask);
    vector<uint8_t> s8(seq.begin(), seq.end());
    int fast_nm = get_candidate_locs_fast(s8.data(), (int)seq.size(), mask, w);
    if (ref_cands != w.res)
        fail("candidate positions differ", seq, mask);
    if (ref_nm != fast_nm)
        fail("n_matching differs", seq, mask);
    BitReadIndex bi;
    BitWorkspace bw;
    build_bit_index(s8.data(), (int)seq.size(), bi);
    int bit_nm = get_candidate_locs_bitmap(bi, mask, bw);
    if (ref_cands != bw.res)
        fail("bitmap candidate positions differ", seq, mask);
    if (ref_nm != bit_nm)
        fail("bitmap n_matching differs", seq, mask);
    SAReadIndex si;
    build_sa_index(s8.data(), (int)seq.size(), si);
    ++n_checked;
    if (ref_cands.size() > 1)
        ++n_tied;
    if (ref_cands.empty())
    {
        ++n_empty_ret; // extend_candidates would read candidate_locs[0] of an empty vector: the reference itself is undefined here
        return;
    }
    uint64_t ref = lexicographic_first(seq, mask);
    if (ref != lexicographic_first_fast(seq, s8.data(), mask, w))
        fail("sketch differs", seq, mask);
    if (ref != lexicographic_first_bitmap(seq, bi, mask, bw))
        fail("bitmap sketch differs", seq, mask);
    if (ref != lexicographic_first_sa(seq, si, mask))
        fail("sa sketch differs", seq, mask);
    // batch 39: the suffix-array walk must choose the same START as the reference, not only a start with the same sketch
    // (tied starts share their MAX_K bases, so the sketch alone cannot tell which tied start was chosen)
    vector<int> rc_copy = ref_cands;
    int ref_start = extend_candidates(seq, mask, rc_copy, ref_nm);
    if (ref_start != sa_descend(si, mask))
        fail("sa start differs", seq, mask);
    if (sa_descend(si, mask) != sa_descend_scan_min(si, mask))
        fail("sa start differs from the old minimum-start scan", seq, mask);
}

static int preferred(const vector<int> &mask, int j) { return preferred_base(mask[j]); }

int main()
{
    init_perm_tables();
    mt19937 rng(12345);
    const int configs[][2] = {{14, 32}, {8, 32}, {20, 32}, {14, 24}, {5, 16}, {1, 32}, {32, 32}};
    for (int perm = 0; perm < 2; ++perm)
    {
        perm_mode = perm == 1;
        for (auto &cfg : configs)
        {
            MIN_K = cfg[0];
            MAX_K = cfg[1];
            CandWorkspace w;
            for (int trial = 0; trial < 6000; ++trial)
            {
                // a random mask (cyclic: 0..3, permutation: 0..23)
                vector<int> mask(MAX_K);
                for (int &x : mask)
                    x = perm_mode ? (int)(rng() % 24) : (int)(rng() % 4);
                int len = MAX_K + (int)(rng() % 60);
                if (trial % 7 == 0)
                    len = MAX_K + (int)(rng() % 4); // reads just above the minimum length
                if (trial % 11 == 10)
                    len = 200 + (int)(rng() % 3000); // longer reads (batch 38: bitmap words, many candidates)
                vector<int> seq(len);
                int kind = trial % 9;
                for (int i = 0; i < len; ++i)
                    seq[i] = rng() % 4;
                if (kind == 1) // homopolymer, sometimes the preferred base of the mask
                {
                    int b = (trial % 2) ? preferred(mask, 0) : (int)(rng() % 4);
                    for (int &x : seq)
                        x = b;
                }
                else if (kind == 2) // tandem repeat of period 1..6
                {
                    int per = 1 + rng() % 6;
                    for (int i = per; i < len; ++i)
                        seq[i] = seq[i - per];
                }
                else if (kind == 3) // starts with the preferred string
                {
                    int r = 1 + rng() % MAX_K;
                    for (int i = 0; i < r && i < len; ++i)
                        seq[i] = preferred(mask, i);
                }
                else if (kind == 4 || kind == 5) // ends with a prefix of the preferred string (windows that run into the read end)
                {
                    int r = 1 + rng() % MAX_K;
                    if (kind == 5)
                        r = max(1, MIN_K + 1 + (int)(rng() % 18)); // lengths where the tail window is still an eligible start
                    r = min(min(r, len), MAX_K);
                    for (int i = 0; i < r; ++i)
                        seq[len - r + i] = preferred(mask, i);
                }
                else if (kind == 6) // several copies of the preferred prefix, different lengths (ties of different match lengths)
                {
                    for (int c = 0; c < 4; ++c)
                    {
                        int r = 1 + rng() % MAX_K, pos = rng() % len;
                        for (int i = 0; i < r && pos + i < len; ++i)
                            seq[pos + i] = preferred(mask, i);
                    }
                }
                else if (kind == 7) // the preferred string repeated, truncated at the end
                {
                    for (int i = 0; i < len; ++i)
                        seq[i] = preferred(mask, i % MAX_K);
                }
                else if (kind == 8) // two- and three-letter sequences
                {
                    int a = rng() % 4, b = rng() % 4;
                    for (int &x : seq)
                        x = (rng() % 3) ? a : b;
                }
                compare(seq, mask, w);
            }
        }
    }
    cout << "checked " << n_checked << " (sequence, mask) pairs; " << n_tied << " with two or more tied candidates; " << n_empty_ret
         << " with no candidate (not passed to the sketch)" << endl;
    cout << "ALL PASS" << endl;
    return 0;
}
