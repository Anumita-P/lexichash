// Batch 39: how sketch time scales with read length, for the four implementations (ref, fast, bitmap, sa).
//
// Times only the sketch of one strand: for each read, the index build (bitmap, sa) and the search for every mask, in one thread,
// with steady_clock. Reading, masks, reverse complements and pairwise comparison are left out. Every implementation's sketch is
// checked against ref's for every (read, mask) pair before anything is timed.
//
// Read kinds:
//   random      i.i.d. uniform bases (the "random-like sequence model" of the complexity table)
//   biased      i.i.d. bases with frequencies 0.4 / 0.4 / 0.1 / 0.1 (A / T / G / C)
//   real        prefixes of real reads (a FASTA given with --fasta; reads shorter than n are skipped)
//   tandem7     an exact tandem repeat of a random 7-base unit
//   tandem7_1pc the same with 1% random substitutions
//   homopolymer one base repeated (the worst case of the table)
//
// Also writes, from ref's first phase, the mean number of survivors at each depth j (random kind is compared with n / 4^(j+1)), the
// mean depth reached (n_matching) and the mean number of candidates handed to extend_candidates.
//
//   g++ -std=c++17 -fopenmp -O3 -march=native evaluation/bench_sketch_scaling.cpp -o bench -lz
//   ./bench --out timing.csv --stats stats.csv --masks 100 --fasta reads.fasta
#define main lexichash_main_unused
#include "../mycode/lexic_hash.cpp"
#undef main
#include <chrono>

using Clock = chrono::steady_clock;
static double secs(Clock::time_point a, Clock::time_point b) { return chrono::duration<double>(b - a).count(); }

static vector<int> make_read(const string &kind, int n, mt19937 &rng, const vector<string> &real, size_t &real_next)
{
    vector<int> s(n);
    if (kind == "random")
        for (int &x : s)
            x = rng() % 4;
    else if (kind == "biased")
    {
        discrete_distribution<int> d({0.4, 0.4, 0.1, 0.1}); // codes A0 T1 G2 C3
        for (int &x : s)
            x = d(rng);
    }
    else if (kind == "tandem7" || kind == "tandem7_1pc")
    {
        int unit[7];
        for (int &u : unit)
            u = rng() % 4;
        for (int i = 0; i < n; ++i)
            s[i] = unit[i % 7];
        if (kind == "tandem7_1pc")
            for (int i = 0; i < n; ++i)
                if (rng() % 100 == 0)
                    s[i] = (s[i] + 1 + rng() % 3) % 4;
    }
    else if (kind == "homopolymer")
    {
        int b = rng() % 4;
        for (int &x : s)
            x = b;
    }
    else if (kind == "real")
    {
        for (size_t tries = 0; tries < real.size(); ++tries)
        {
            const string &r = real[real_next++ % real.size()];
            if ((int)r.size() >= n)
            {
                auto v = to_int_seq(r.substr(0, n));
                return v;
            }
        }
        return {};
    }
    return s;
}

int main(int argc, char **argv)
{
    string out = "bench_timing.csv", stats_out = "bench_stats.csv", fasta;
    int n_masks = 100;
    double min_time = 0.3; // seconds of search per (kind, n, impl), at least
    vector<int> lengths = {1000, 2000, 5000, 10000, 20000, 50000, 100000};
    vector<string> kinds = {"random", "biased", "real", "tandem7", "tandem7_1pc", "homopolymer"};
    for (int i = 1; i < argc; ++i)
    {
        string a = argv[i];
        if (a == "--out")
            out = argv[++i];
        else if (a == "--stats")
            stats_out = argv[++i];
        else if (a == "--masks")
            n_masks = atoi(argv[++i]);
        else if (a == "--fasta")
            fasta = argv[++i];
        else if (a == "--min_time")
            min_time = atof(argv[++i]);
        else if (a == "--lengths")
        {
            lengths.clear();
            stringstream ss(argv[++i]);
            string t;
            while (getline(ss, t, ','))
                lengths.push_back(stoi(t));
        }
        else if (a == "--kinds")
        {
            kinds.clear();
            stringstream ss(argv[++i]);
            string t;
            while (getline(ss, t, ','))
                kinds.push_back(t);
        }
    }
    init_perm_tables();
    MIN_K = 14;
    MAX_K = 32;
    vector<string> real;
    if (!fasta.empty())
        real = read_fasta(fasta, MAX_K);
    mt19937 rng(39);
    vector<vector<int>> masks(n_masks, vector<int>(MAX_K));
    for (auto &m : masks)
        for (int &x : m)
            x = rng() % 4; // cyclic masks, as the program's default

    ofstream T(out), S(stats_out);
    T << "kind,n,impl,reads,masks,build_s_per_read,search_s_per_mask,total_s_per_read\n";
    S << "kind,n,reads,mean_n_matching,mean_handed_to_extend,max_handed_to_extend,mean_extend_depth";
    for (int j = 0; j < MAX_K; ++j)
        S << ",surv_d" << j;
    S << "\n";
    const char *impls[] = {"ref", "fast", "bitmap", "sa"};
    for (const string &kind : kinds)
        for (int n : lengths)
        {
            // a pool of reads: enough that ref's search takes at least min_time (estimated from a first read), at most 200
            size_t real_next = 0;
            vector<vector<int>> reads;
            auto first = make_read(kind, n, rng, real, real_next);
            if (first.empty())
            {
                cerr << kind << " n=" << n << ": no real read that long, skipped\n";
                continue;
            }
            auto t0 = Clock::now();
            for (auto &m : masks)
                (void)lexicographic_first(first, m);
            double ref_one = secs(t0, Clock::now());
            int n_reads = max(3, min(200, (int)ceil(min_time / max(ref_one, 1e-6))));
            reads.push_back(first);
            while ((int)reads.size() < n_reads)
            {
                auto r = make_read(kind, n, rng, real, real_next);
                if (r.empty())
                    break;
                reads.push_back(r);
            }
            n_reads = reads.size();

            // reference sketches, and statistics of ref's first phase
            vector<vector<uint64_t>> ref_sk(n_reads);
            vector<double> surv(MAX_K, 0.0);
            double sum_nm = 0, sum_hand = 0, sum_ext = 0;
            long long max_hand = 0, cnt = 0;
            for (int r = 0; r < n_reads; ++r)
                for (auto &m : masks)
                {
                    ref_sk[r].push_back(lexicographic_first(reads[r], m));
                    // survivors per depth (the reference's own filter, counted)
                    vector<int> cur;
                    for (int i = 0; i < (int)reads[r].size() - MIN_K; ++i)
                        cur.push_back(i);
                    for (int j = 0; j < MAX_K; ++j)
                    {
                        vector<int> nx;
                        int p = preferred_base(m[j]);
                        for (int c : cur)
                            if (c + j < (int)reads[r].size() && reads[r][c + j] == p)
                                nx.push_back(c);
                        surv[j] += nx.size();
                        if (nx.size() <= 1)
                            break;
                        cur.swap(nx);
                    }
                    auto [cands, nm] = get_candidate_locs(reads[r], m);
                    sum_nm += nm;
                    sum_hand += cands.size() > 1 ? cands.size() : 0;
                    max_hand = max(max_hand, (long long)(cands.size() > 1 ? cands.size() : 0));
                    // depth reached by extend_candidates
                    int j = nm;
                    vector<int> c = cands;
                    while (c.size() > 1 && j < MAX_K)
                    {
                        int best = 4;
                        vector<int> nxt;
                        for (int loc : c)
                            if (loc + j < (int)reads[r].size())
                            {
                                int bm = base_rank(reads[r][loc + j], m[j]);
                                if (bm < best)
                                {
                                    best = bm;
                                    nxt = {loc};
                                }
                                else if (bm == best)
                                    nxt.push_back(loc);
                            }
                        if (nxt.empty())
                            break;
                        c = nxt;
                        ++j;
                    }
                    sum_ext += j;
                    ++cnt;
                }
            S << kind << "," << n << "," << n_reads << "," << sum_nm / cnt << "," << sum_hand / cnt << "," << max_hand << ","
              << sum_ext / cnt;
            for (int j = 0; j < MAX_K; ++j)
                S << "," << surv[j] / cnt;
            S << "\n";
            S.flush();

            for (const char *impl : impls)
            {
                string im = impl;
                double build = 0, search = 0;
                uint64_t sink = 0;
                CandWorkspace cw;
                BitReadIndex bi;
                BitWorkspace bw;
                SAReadIndex si;
                for (int r = 0; r < n_reads; ++r)
                {
                    const vector<int> &seq = reads[r];
                    vector<uint8_t> s8(seq.begin(), seq.end());
                    auto a = Clock::now();
                    if (im == "bitmap")
                        build_bit_index(s8.data(), (int)s8.size(), bi);
                    else if (im == "sa")
                        build_sa_index(s8.data(), (int)s8.size(), si);
                    auto b = Clock::now();
                    vector<uint64_t> sk;
                    sk.reserve(n_masks);
                    for (auto &m : masks)
                    {
                        uint64_t h;
                        if (im == "ref")
                            h = lexicographic_first(seq, m);
                        else if (im == "fast")
                            h = lexicographic_first_fast(seq, s8.data(), m, cw);
                        else if (im == "bitmap")
                            h = lexicographic_first_bitmap(seq, bi, m, bw);
                        else
                            h = lexicographic_first_sa(seq, si, m);
                        sk.push_back(h);
                    }
                    auto c = Clock::now();
                    build += secs(a, b);
                    search += secs(b, c);
                    if (sk != ref_sk[r])
                    {
                        cerr << "MISMATCH " << im << " " << kind << " n=" << n << " read " << r << "\n";
                        return 1;
                    }
                    for (auto h : sk)
                        sink ^= h;
                }
                T << kind << "," << n << "," << im << "," << n_reads << "," << n_masks << "," << build / n_reads << ","
                  << search / ((double)n_reads * n_masks) << "," << (build + search) / n_reads << "\n";
                T.flush();
                cerr << kind << " n=" << n << " " << im << " reads=" << n_reads << " build/read=" << build / n_reads
                     << " s search/mask=" << search / ((double)n_reads * n_masks) << " s (sink " << (sink & 1) << ")\n";
            }
        }
    return 0;
}
